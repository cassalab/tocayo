"""Build the per-variant evidence context: annotation + gene-model geometry + ClinVar neighbours.

Everything here is vectorised over a pandas DataFrame so that the same code serves one variant
or all of ClinVar. The output is one row per query variant with plain columns (numbers, strings)
plus a few list columns holding the ClinVar neighbours that the rules cite.
"""
import re

import numpy as np
import pandas as pd

from .aa import ONE2THREE, grantham

PLP = {"P", "LP", "PLP"}
BLB = {"B", "LB", "BLB"}
LOF_TYPES = {"nonsense", "frameshift", "canonical_splice"}

VEP2CONS = [  # first match wins, most severe first
    ("frameshift_variant", "frameshift"), ("stop_gained", "nonsense"), ("start_lost", "start_lost"),
    ("splice_donor_variant", "canonical_splice"), ("splice_acceptor_variant", "canonical_splice"),
    ("stop_lost", "stop_lost"), ("inframe_insertion", "inframe_indel"), ("inframe_deletion", "inframe_indel"),
    ("protein_altering_variant", "inframe_indel"), ("missense_variant", "missense"),
    ("synonymous_variant", "synonymous"), ("stop_retained_variant", "synonymous"),
    ("splice_region_variant", "intronic"), ("splice_donor_5th_base_variant", "intronic"),
    ("splice_donor_region_variant", "intronic"), ("splice_polypyrimidine_tract_variant", "intronic"),
    ("intron_variant", "intronic"), ("5_prime_UTR_variant", "utr"), ("3_prime_UTR_variant", "utr"),
]


def vep_consequence(terms):
    if not isinstance(terms, str) or not terms:
        return None
    t = set(terms.split(","))
    # a splice-region missense is still a missense for our purposes
    for term, c in VEP2CONS:
        if term in t:
            return c
    return "other"


def first_changed_pos(df):
    """Genomic position of the first changed base (skips the VCF anchor base of indels)."""
    anchor = (df["ref"].str.len() != df["alt"].str.len()) & (df["ref"].str[0] == df["alt"].str[0])
    return df["pos"] + anchor.astype(int)


def last_changed_pos(df):
    """Genomic position of the last changed reference base (for insertions: the first base after the anchor)."""
    first = first_changed_pos(df)
    last = df["pos"] + df["ref"].str.len() - 1
    return np.maximum(first, last)


# ------------------------------------------------------------------------------------------------
# Gene-model geometry, vectorised per gene
# ------------------------------------------------------------------------------------------------
def add_geometry(df, models, gene_col="gene"):
    """Adds g_exon, g_cds, g_residue, g_splice_exon, g_splice_type, g_isoform_frac, g_n_exons,
    g_protein_length using the canonical transcript of each gene."""
    n = len(df)
    out = {k: np.full(n, np.nan) for k in ("g_exon", "g_cds", "g_residue", "g_splice_exon", "g_isoform_frac",
                                             "g_n_exons", "g_protein_length")}
    stype = np.full(n, None, dtype=object)
    pos_all = first_changed_pos(df).to_numpy()
    hi_all = last_changed_pos(df).to_numpy()
    genes = df[gene_col].to_numpy()
    idx_by_gene = pd.Series(np.arange(n)).groupby(genes).indices if n else {}
    for g, idx in idx_by_gene.items():
        gm = models.get(g)
        if gm is None:
            continue
        pos = pos_all[idx]
        hi = hi_all[idx]
        ex = np.array(gm.exons)  # transcript order, [start, end]
        s, e = ex[:, 0], ex[:, 1]
        inside = (pos[:, None] >= s[None, :]) & (pos[:, None] <= e[None, :])
        has = inside.any(1)
        k = inside.argmax(1)
        exon = np.where(has, k + 1, np.nan)
        off = np.where(gm.strand == 1, pos - s[k], e[k] - pos)
        txc = np.where(has, np.array(gm.tx_cum)[k] + off + 1, np.nan)
        out["g_exon"][idx] = exon
        out["g_n_exons"][idx] = gm.n_exons
        if gm.coding:
            cds = txc - gm.cds_start_tx + 1
            L = gm.cds_end_tx - gm.cds_start_tx + 1
            cds = np.where((cds >= 1) & (cds <= L), cds, np.nan)
            out["g_cds"][idx] = cds
            out["g_residue"][idx] = np.floor((cds - 1) / 3) + 1
            out["g_protein_length"][idx] = gm.protein_length
        # canonical splice sites (+1/+2 donor, -1/-2 acceptor): any changed base overlapping the two intronic bases
        end3 = np.where(gm.strand == 1, e, s)
        beg5 = np.where(gm.strand == 1, s, e)
        d_lo, d_hi = (e + 1, e + 2) if gm.strand == 1 else (s - 2, s - 1)
        a_lo, a_hi = (s - 2, s - 1) if gm.strand == 1 else (e + 1, e + 2)
        dmask = (pos[:, None] <= d_hi[None, :]) & (hi[:, None] >= d_lo[None, :])
        dmask[:, -1] = False
        amask = (pos[:, None] <= a_hi[None, :]) & (hi[:, None] >= a_lo[None, :])
        amask[:, 0] = False
        sd, sa = dmask.any(1), amask.any(1)
        se = np.where(sd, dmask.argmax(1) + 1, np.where(sa, amask.argmax(1) + 1, np.nan))
        out["g_splice_exon"][idx] = se
        stype[idx] = np.where(sd, "donor", np.where(sa, "acceptor", None))
        # isoform coverage of the position (exon-relevance proxy); splice sites use the disrupted exon's boundary base
        pcs = gm.d.get("pc_cds") or []
        if pcs:
            sk = np.nan_to_num(se, nan=1).astype(int) - 1
            pos = np.where(sd, end3[sk], np.where(sa, beg5[sk], pos))
            cov = np.zeros(len(idx))
            for ivs in pcs:
                iv = np.array(ivs) if ivs else np.zeros((0, 2))
                if len(iv):
                    cov += ((pos[:, None] >= iv[None, :, 0]) & (pos[:, None] <= iv[None, :, 1])).any(1)
            out["g_isoform_frac"][idx] = cov / len(pcs)
    for k, v in out.items():
        df[k] = v
    df["g_splice_type"] = stype
    return df


# ------------------------------------------------------------------------------------------------
# Query context
# ------------------------------------------------------------------------------------------------
def _for_gene(rec, gene):
    """The VEP record for ClinVar's gene where the default transcript belongs to an overlapping gene."""
    if not rec or not isinstance(gene, str) or rec.get("gene") in (None, gene):
        return rec
    alt = (rec.get("by_gene") or {}).get(gene)
    if alt is None:
        return rec
    keep = {k: v for k, v in rec.items() if k not in ("by_gene", "spliceai_max", "spliceai_detail")}
    return {**keep, **alt}


def build_query_frame(resolved, kb, ann, models_needed=True):
    """resolved: list of (query, variant_id, note). kb: ClinVar KB frame. ann: dict variant_id -> VEP slim record."""
    q = pd.DataFrame(resolved, columns=["query", "variant_id", "input_note"])
    ok = q["variant_id"].notna()
    parts = q.loc[ok, "variant_id"].str.split("-", expand=True)
    q["chrom"], q["pos"], q["ref"], q["alt"] = None, np.nan, None, None
    if ok.any():
        q.loc[ok, "chrom"] = parts[0].values
        q.loc[ok, "pos"] = parts[1].astype(int).values
        q.loc[ok, "ref"] = parts[2].values
        q.loc[ok, "alt"] = parts[3].values
    cv_cols = ["variant_id", "variation_id", "gene", "tx", "hgvs_c", "hgvs_p", "consequence", "ref_aa",
               "protein_position", "alt_aa", "cls", "clinsig", "stars", "review_status", "phenotypes"]
    cv = kb[cv_cols].rename(columns={c: "cv_" + c for c in cv_cols if c != "variant_id"})
    for c in cv.columns:
        if isinstance(cv[c].dtype, pd.CategoricalDtype):
            cv[c] = cv[c].astype(object)
    q = q.merge(cv, on="variant_id", how="left")
    a = pd.DataFrame([_for_gene(ann.get(v, {}) if isinstance(v, str) else {}, g) for v, g in zip(q["variant_id"], q["cv_gene"])])
    a = a.drop(columns=[c for c in ("variant_id", "by_gene") if c in a.columns])
    a.columns = ["vep_" + c for c in a.columns]
    q = pd.concat([q.reset_index(drop=True), a.reset_index(drop=True)], axis=1)
    for c in ["vep_gene", "vep_consequence_terms", "vep_protein_start", "vep_amino_acids", "vep_revel", "vep_spliceai_max",
              "vep_gnomad_grpmax_af", "vep_gnomad_exomes_af", "vep_gnomad_genomes_af", "vep_in_gnomad", "vep_fs_ter_offset",
              "vep_hgvsc", "vep_hgvsp", "vep_transcript", "vep_mane_select", "vep_loftee", "vep_loftee_filter",
              "vep_loftee_flags", "vep_alphamissense", "vep_cadd_phred", "vep_rsid", "vep__error", "vep_fs_start"]:
        if c not in q.columns:
            q[c] = None
    q["annotated"] = q["vep_consequence_terms"].notna()
    # unify: VEP first (MANE Select transcript), ClinVar HGVS as fallback
    q["gene"] = q["vep_gene"].where(q["vep_gene"].notna(), q["cv_gene"])
    q["consequence"] = q["vep_consequence_terms"].map(vep_consequence)
    q["consequence"] = q["consequence"].where(q["consequence"].notna(), q["cv_consequence"])
    aa = q["vep_amino_acids"].fillna("").str.split("/")
    q["ref_aa"] = aa.str.get(0).map(lambda x: ONE2THREE.get(x[:1]) if isinstance(x, str) and x else None)
    q["alt_aa"] = aa.str.get(1).map(lambda x: ONE2THREE.get(x[:1]) if isinstance(x, str) and x else None)
    q["ref_aa"] = q["ref_aa"].where(q["ref_aa"].notna(), q["cv_ref_aa"])
    q["alt_aa"] = q["alt_aa"].where(q["alt_aa"].notna(), q["cv_alt_aa"])
    q["protein_position"] = pd.to_numeric(q["vep_protein_start"], errors="coerce")
    q["protein_position"] = q["protein_position"].where(q["protein_position"].notna(), q["cv_protein_position"])
    q["hgvs_c"] = q["vep_hgvsc"].where(q["vep_hgvsc"].notna(), q["cv_hgvs_c"])
    q["hgvs_p"] = q["vep_hgvsp"].where(q["vep_hgvsp"].notna(), q["cv_hgvs_p"])
    q["transcript"] = q["vep_transcript"].where(q["vep_transcript"].notna(), q["cv_tx"])
    return q


def kb_frame_for_rules(kb, genes, models):
    """ClinVar rows in the genes of interest with canonical-transcript geometry, for neighbour lookups."""
    sub = kb[kb["gene"].isin(genes)].copy()
    for c in ("consequence", "cls", "ref_aa", "alt_aa", "chrom"):
        sub[c] = sub[c].astype(object)
    sub = add_geometry(sub, models)
    # residue on the canonical transcript; fall back to the HGVS protein position if unmapped
    # (only for genes with no gene model: another transcript's numbering must not be joined to canonical residues)
    sub["residue"] = sub["g_residue"].where(sub["g_residue"].notna() | sub["g_n_exons"].notna(), sub["protein_position"])
    sub["hits_start_codon"] = start_codon_hits(sub, models)
    return sub


def start_codon_hits(df, models, gene_col="gene"):
    """True where the allele changes a base of the canonical start codon (CDS positions 1-3). An insertion
    counts only when it falls between two start-codon bases; one next to the codon leaves the ATG intact."""
    hit = np.zeros(len(df), dtype=bool)
    if not len(df):
        return hit
    lo = first_changed_pos(df).to_numpy()
    hi = (df["pos"] + df["ref"].str.len() - 1).to_numpy()
    ins = np.array([isinstance(a, str) and isinstance(r, str) and len(a) > len(r) and a.startswith(r)
                    for r, a in zip(df["ref"], df["alt"])], dtype=bool)
    left = hi  # pure insertion: new bases go between the last reference base and the next one
    for g, idx in pd.Series(np.arange(len(df))).groupby(df[gene_col].to_numpy()).indices.items():
        gm = models.get(g)
        if gm is None or not gm.coding:
            continue
        sc = [x for x in (gm.cds2g(1), gm.cds2g(2), gm.cds2g(3)) if x is not None]
        if not sc:
            continue
        sc = np.array(sc)
        over = ((lo[idx, None] <= sc[None, :]) & (hi[idx, None] >= sc[None, :])).any(1)
        between = np.isin(left[idx], sc) & np.isin(left[idx] + 1, sc)
        hit[idx] = np.where(ins[idx], between, over)
    return hit


def _ptc_exon(gm, ptc_residue):
    """1-based exon of the canonical transcript holding the first base of the stop codon at ptc_residue."""
    if gm is None or not gm.coding or ptc_residue is None or ptc_residue != ptc_residue:
        return np.nan
    e = gm.exon_of_cds((int(ptc_residue) - 1) * 3 + 1)
    return float(e) if 1 <= e <= gm.n_exons else np.nan


def exons_within(gm, pos, ref, alt):
    """1-based exons (transcript order) of the canonical transcript lying entirely inside a deletion; [] otherwise."""
    if gm is None or not isinstance(ref, str) or not isinstance(alt, str) or len(ref) <= len(alt):
        return []
    try:
        pos = int(pos)
    except (TypeError, ValueError):
        return []
    k = 0
    while k < len(alt) and ref[k] == alt[k]:   # shared prefix (VCF anchor base)
        k += 1
    lo, hi = pos + k, pos + len(ref) - 1 - (len(alt) - k)
    return [i + 1 for i, (s, e) in enumerate(gm.exons) if lo <= s and e <= hi]


def _skip_ptc_exon(gm, sk):
    """Exon (original numbering) holding the new stop codon of an out-of-frame exon skip or exon deletion."""
    if gm is None or not isinstance(sk, dict) or sk.get("ptc_cds") is None:
        return np.nan
    first_cds = max(1, gm.tx_cum[sk["exon"] - 1] + 1 - gm.cds_start_tx + 1)   # first CDS base of the removed exon
    c = sk["ptc_cds"] + (sk.get("coding_bases_removed") or 0) if sk["ptc_cds"] >= first_cds else sk["ptc_cds"]
    return _ptc_exon(gm, (c - 1) // 3 + 1)


def add_query_geometry(q, models):
    q = add_geometry(q, models)
    # residue on the MANE/canonical transcript: VEP's if annotated, else the gene model's, else ClinVar's HGVS
    vep_pos = pd.to_numeric(q["vep_protein_start"], errors="coerce")
    q["residue"] = vep_pos.where(vep_pos.notna(), q["g_residue"])
    q["residue"] = q["residue"].where(q["residue"].notna() | q["g_n_exons"].notna(), q["cv_protein_position"])
    # protein-truncation geometry
    fs_off = pd.to_numeric(q["vep_fs_ter_offset"], errors="coerce")
    fs_start = pd.to_numeric(q["vep_fs_start"], errors="coerce") if "vep_fs_start" in q else pd.Series(np.nan, index=q.index)
    is_fs = (q["consequence"] == "frameshift").to_numpy()
    # frameshifts: apply the allele to the canonical CDS and read the new frame (first altered residue, new stop codon)
    seq = [models[g].frameshift_ptc(p, rf, al) if (f and g in models and pd.notna(p)) else None
           for f, g, p, rf, al in zip(is_fs, q["gene"], q["pos"], q["ref"], q["alt"])]
    # read on into the 3' UTR where the new frame has no stop codon inside the CDS, and for stop-lost variants
    is_sl = (q["consequence"] == "stop_lost").to_numpy()
    rfr = [models[g].read_frame(p, rf, al) if ((sl or (f and (s is None or s[1] is None))) and g in models and pd.notna(p))
           else None for f, sl, s, g, p, rf, al in zip(is_fs, is_sl, seq, q["gene"], q["pos"], q["ref"], q["alt"])]
    seq_first = pd.Series([s[0] if s and s[0] is not None else (x["first_altered"] if (s is None and x and x["first_altered"])
                           else np.nan) for s, x in zip(seq, rfr)], index=q.index, dtype=float)
    seq_stop = pd.Series([s[1] if s and s[1] is not None else (x["stop"] if (x and x["stop"]) else np.nan)
                          for s, x in zip(seq, rfr)], index=q.index, dtype=float)
    # VEP's stop offset where available, else the stop codon read from the sequence, in the CDS or the 3' UTR
    # (NaN if it cannot be read, including non-stop decay)
    fs_ptc = (fs_start.fillna(q["residue"]) + fs_off - 1).where(fs_off.notna(), seq_stop)
    ptc = np.where(q["consequence"] == "nonsense", q["residue"], np.where(is_fs, fs_ptc, np.nan))
    q["ptc_residue"] = ptc
    q["ptc_from_vep"] = is_fs & fs_off.notna()
    q["fs_first_altered"] = np.where(is_fs, fs_start.where(fs_start.notna() & fs_off.notna(), seq_first), np.nan)
    # new frame runs to the end of the native CDS without meeting a stop codon (continues into the 3' UTR)
    q["fs_readthrough"] = [bool(f and s is not None and s[1] is None) for f, s in zip(is_fs, seq)]
    # codons past the native stop codon (sequence-based), and non-stop decay (no stop codon before the end of the cDNA)
    fs_ext, sl_ext, nsd = [], [], []
    for f, sl, g, s, x in zip(is_fs, is_sl, q["gene"], seq, rfr):
        plen = getattr(models[g], "protein_length", None) if g in models else None
        stop = x["stop"] if x else (s[1] if s else None)
        ext = stop - (plen + 1) if (stop and plen) else None
        fs_ext.append(float(ext) if (f and ext is not None and ext > 0) else np.nan)
        sl_ext.append(float(ext) if (sl and x and ext is not None and ext >= 0) else np.nan)
        nsd.append(x["nsd"] if x else (False if (f and s is not None and s[1] is not None) else None))
    q["fs_ext_codons"] = fs_ext
    q["stoplost_ext_codons"] = sl_ext
    q["nsd_predicted"] = nsd
    # exon holding the first base of the frameshift's stop codon
    q["fs_ptc_exon"] = [_ptc_exon(models.get(g), r) if f else np.nan for f, g, r in zip(is_fs, q["gene"], q["ptc_residue"])]
    nmd, skip_rows = [], []
    for g, r, cons, se in zip(q["gene"], q["ptc_residue"], q["consequence"], q["g_splice_exon"]):
        gm = models.get(g)
        nmd.append(gm.nmd_for_codon(r) if (gm is not None and pd.notna(r)) else None)
        skip_rows.append(gm.skip_exon_consequence(int(se)) if (gm is not None and cons == "canonical_splice" and pd.notna(se)) else None)
    q["nmd_predicted"] = nmd
    # deletions removing whole exons: a single-exon deletion gives the same product as skipping that exon
    q["exons_deleted"] = [exons_within(models.get(g), p, rf, al) if pd.notna(p) else []
                          for g, p, rf, al in zip(q["gene"], q["pos"], q["ref"], q["alt"])]
    skip_rows = [models[g].skip_exon_consequence(d[0]) if (len(d) == 1 and g in models) else s_
                 for g, d, s_ in zip(q["gene"], q["exons_deleted"], skip_rows)]
    q["skip"] = skip_rows
    q["del_ptc_exon"] = [_skip_ptc_exon(models.get(g), s_) if len(d) == 1 else np.nan
                         for g, d, s_ in zip(q["gene"], q["exons_deleted"], skip_rows)]
    plen = q["g_protein_length"]
    # a stop codon past the native one (read-through) removes nothing: clip at 0
    q["removed_fraction"] = np.where(q["ptc_residue"].notna() & plen.notna(),
                                     np.maximum(0.0, 1 - (q["ptc_residue"] - 1) / plen), np.nan)
    q["start_loss_like"] = [c == "start_lost" or (isinstance(s, dict) and s.get("frame") == "start_loss")
                            for c, s in zip(q["consequence"], q["skip"])]
    q["next_met"] = [models[g].next_inframe_met() if (g in models and sl) else None
                     for g, sl in zip(q["gene"], q["start_loss_like"])]
    # in-frame insertions/deletions: residues changed, length change, exon containment and sequence repeat
    geo = [models[g].inframe_change(p, rf, al) if (c == "inframe_indel" and g in models and pd.notna(p)) else None
           for c, g, p, rf, al in zip(q["consequence"], q["gene"], q["pos"], q["ref"], q["alt"])]
    for col, key in IF_COLS.items():
        vals = [x.get(key) if x else None for x in geo]
        if col in ("if_first_res", "if_last_res", "if_aa_delta"):
            q[col] = pd.Series([np.nan if v is None else float(v) for v in vals], index=q.index, dtype=float)
        else:
            q[col] = pd.Series(vals, index=q.index, dtype=object)
    return q


IF_COLS = {"if_first_res": "first_res", "if_last_res": "last_res", "if_aa_delta": "aa_delta", "if_within_exon": "within_exon",
           "if_repeat_unit": "repeat_unit", "if_repeat_copies": "repeat_copies", "if_repeat_gstart": "repeat_gstart",
           "if_repeat_gend": "repeat_gend"}


def gene_lof_table(kb_sub, clingen=None):
    """Per-gene ClinVar LoF summary (the original tocayo PVS1 gene test) + ClinGen HI score."""
    lof = kb_sub[kb_sub["consequence"].isin(LOF_TYPES)]
    g = lof.groupby("gene")["cls"]
    t = pd.DataFrame({"lof_n": g.size(),
                      "lof_plp": g.apply(lambda s: s.isin(PLP).sum()),
                      "lof_blb": g.apply(lambda s: s.isin(BLB).sum()),
                      "lof_vus": g.apply(lambda s: s.isin({"VUS", "CONF", "NP"}).sum())})
    t["lof_plp_share"] = t["lof_plp"] / t[["lof_plp", "lof_blb", "lof_vus"]].sum(1).replace(0, np.nan)
    if clingen is not None and len(clingen):
        t = t.join(clingen, how="outer")
    return t


def load_clingen_dosage(path):
    """ClinGen_gene_curation_list_GRCh38.tsv -> DataFrame indexed by gene with hi_score."""
    if not path:
        return None
    rows = []
    for line in open(path):
        if line.startswith("#"):
            continue
        x = line.rstrip("\n").split("\t")
        if len(x) > 4:
            rows.append((x[0], x[4]))
    d = pd.DataFrame(rows, columns=["gene", "hi_score"]).drop_duplicates("gene").set_index("gene")
    d["hi_score"] = pd.to_numeric(d["hi_score"], errors="coerce")
    return d


def lof_mechanism(row_gene, table, min_plp=3):
    """Automated LoF-mechanism level for a gene: ('established'|'likely'|'suspected'|'uncertain', reason)."""
    if table is None or row_gene not in table.index:
        return "uncertain", "no ClinGen dosage curation and no ClinVar LoF variants"
    r = table.loc[row_gene]
    hi = r.get("hi_score")
    share, nplp = r.get("lof_plp_share"), r.get("lof_plp")
    nplp = 0 if pd.isna(nplp) else int(nplp)
    cv_rule = pd.notna(share) and share > 0.5 and nplp >= min_plp
    if hi in (3, 30):
        return "established", f"ClinGen haploinsufficiency score {int(hi)}"
    if cv_rule:
        return "likely", f"ClinVar: {nplp} P/LP of {int(r['lof_plp'] + r['lof_blb'] + r['lof_vus'])} classified LoF variants ({share:.0%} > 50%, tocayo gene rule)"
    if hi == 2:
        return "likely", "ClinGen haploinsufficiency score 2"
    if hi == 1 or nplp >= 1:
        why = "ClinGen haploinsufficiency score 1" if hi == 1 else f"ClinVar: {nplp} P/LP LoF variant(s), share {0 if pd.isna(share) else share:.0%}"
        return "suspected", why
    return "uncertain", "no LoF evidence in ClinGen dosage curation or ClinVar"


# ------------------------------------------------------------------------------------------------
# ClinVar neighbours
# ------------------------------------------------------------------------------------------------
NB_COLS = ["variant_id", "variation_id", "hgvs_c", "hgvs_p", "consequence", "alt_aa", "cls", "stars"]
NB_TRUNC = ["nb_id", "variation_id", "hgvs_c", "hgvs_p", "consequence", "cls", "stars", "nb_residue"]
NB_LISTS = ("nb_same_aa", "nb_diff_aa", "nb_trunc_exon", "nb_trunc_ptc_exon", "nb_start_codon", "nb_ptc_before_next_met",
            "nb_splice_site", "nb_splice_pos", "nb_stop_lost", "nb_inframe")

_P_INDEL = re.compile(r"^p\.\(?(?P<p1>\d+)(?:_[A-Z][a-z]{2}(?P<p2>\d+))?(?P<op>delins|del|dup|ins)(?P<ins>(?:[A-Z][a-z]{2}|\*)*)\)?$")
_P_EXT = re.compile(r"^p\.\(?(?:Ter|\*)\d+[A-Z][a-z]{2}ext(?:Ter|\*)(?P<n>\d+|\?)\)?$")


def parse_p_inframe(hgvs_p):
    """(first_res, last_res, aa_delta) from an HGVS p. in-frame deletion, duplication, insertion or deletion-insertion,
    e.g. p.Ile305_Ser362del, p.Pro80del, p.Gly12_Ala13insSer, p.Lys5dup, p.Cys28_Lys29delinsTrp; None if not one.
    Same convention as GeneModel.inframe_change: deletions and deletion-insertions give the residues replaced,
    insertions and duplications the two residues flanking the inserted ones. aa_delta is None when the inserted
    sequence holds a stop codon."""
    if not isinstance(hgvs_p, str):
        return None
    m = _P_INDEL.match(re.sub(r"^p\.\(?[A-Z][a-z]{2}", "p.", hgvs_p))
    if not m:
        return None
    p1 = int(m["p1"])
    p2 = int(m["p2"]) if m["p2"] else p1
    ins = re.findall(r"[A-Z][a-z]{2}|\*", m["ins"])
    n_ins = None if any(a in ("Ter", "*") for a in ins) else len(ins)
    op = m["op"]
    if op == "del":
        return (p1, p2, -(p2 - p1 + 1)) if not ins else None
    if op == "dup":
        return (p2, p2 + 1, p2 - p1 + 1) if not ins else None
    if op == "ins":
        return (p1, p2, n_ins) if (ins and m["p2"]) else None
    return (p1, p2, None if n_ins is None else n_ins - (p2 - p1 + 1)) if ins else None


def parse_p_ext(hgvs_p):
    """Amino acids added by a stop-lost extension named in HGVS p., e.g. p.*480Glnext*33 or p.Ter480GlnextTer33 -> 33;
    None when not given (ext*? or no ext)."""
    m = _P_EXT.match(hgvs_p) if isinstance(hgvs_p, str) else None
    return int(m["n"]) if m and m["n"] != "?" else None


def _partner_ext(gm, pos, ref, alt, hgvs_p):
    """(ext_codons, nsd) of a stop-lost partner: read from the sequence when its allele can be placed, else ext from
    HGVS p."""
    x = gm.read_frame(pos, ref, alt) if gm is not None and pd.notna(pos) else None
    if x and (x["ext_codons"] is not None or x["nsd"]):
        return x["ext_codons"], x["nsd"]
    return parse_p_ext(hgvs_p), None


def _partner_range(gm, pos, ref, alt, hgvs_p):
    """(first_res, last_res, aa_delta) of an in-frame indel: geometry from its allele when the allele can be placed on
    the CDS (None if it is then not in frame or changes no residue), else HGVS p."""
    x = gm.inframe_change(pos, ref, alt) if gm is not None and pd.notna(pos) else None
    if x is None or x.get("length_change") is None:
        return parse_p_inframe(hgvs_p) or (None, None, None)
    return x["first_res"], x["last_res"], x["aa_delta"]


def _collect(m, key, cols):
    m = m.copy()
    m["_d"] = m[cols].to_dict("records")
    return m.groupby(key)["_d"].agg(list)


def add_neighbours(q, kb_sub, models=None):
    """Attach lists of ClinVar variants that bear on each query (excluding the query itself). Lists hold classified
    (P/LP, B/LB) variants, except the start-loss lists (nb_start_codon, nb_ptc_before_next_met), the stop-lost list
    (nb_stop_lost) and the in-frame list (nb_inframe), which hold any class. models (gene -> GeneModel) is used to
    read partner geometry from the partners' alleles; without it, geometry comes from their HGVS p. names."""
    models = models or {}
    qi = q.reset_index(drop=False).rename(columns={"index": "_qi"})
    cls_ok = kb_sub["cls"].isin(PLP | BLB)
    kb_c = kb_sub[cls_ok]
    # same residue, missense (PS1 / PM5)
    mis = kb_c[kb_c["consequence"] == "missense"][["gene", "residue", "ref_aa"] + [c for c in NB_COLS if c != "ref_aa"]]
    qm = qi[(qi["consequence"] == "missense") & qi["residue"].notna()][["_qi", "variant_id", "gene", "residue", "ref_aa", "alt_aa"]]
    m = qm.merge(mis, on=["gene", "residue"], suffixes=("", "_nb"))
    m = m[(m["variant_id"] != m["variant_id_nb"]) & ((m["ref_aa"] == m["ref_aa_nb"]) | m["ref_aa_nb"].isna())]
    m["grantham_nb"] = [grantham(a, b) for a, b in zip(m["ref_aa"], m["alt_aa_nb"])]
    m = m.rename(columns={c + "_nb": c + "_x" for c in ("variant_id", "alt_aa", "ref_aa")})
    m = m.rename(columns={"variant_id_x": "nb_id", "alt_aa_x": "nb_alt_aa"})
    cols = ["nb_id", "variation_id", "hgvs_c", "hgvs_p", "nb_alt_aa", "cls", "stars", "grantham_nb"]
    same = m[m["nb_alt_aa"] == m["alt_aa"]]
    diff = m[m["nb_alt_aa"] != m["alt_aa"]]
    q["nb_same_aa"] = qi["_qi"].map(_collect(same, "_qi", cols)).to_numpy() if len(same) else None
    q["nb_diff_aa"] = qi["_qi"].map(_collect(diff, "_qi", cols)).to_numpy() if len(diff) else None
    # same exon, truncating (context for PVS1: other LoF variants in the exon)
    tr = kb_c[kb_c["consequence"].isin({"nonsense", "frameshift"}) & kb_c["g_exon"].notna()][["gene", "g_exon", "residue"] + NB_COLS]
    qt = qi[qi["consequence"].isin({"nonsense", "frameshift"}) & qi["g_exon"].notna()][["_qi", "variant_id", "gene", "g_exon"]]
    m = qt.merge(tr, on=["gene", "g_exon"], suffixes=("", "_nb"))
    m = m[m["variant_id"] != m["variant_id_nb"]].rename(columns={"variant_id_nb": "nb_id", "residue": "nb_residue"})
    q["nb_trunc_exon"] = qi["_qi"].map(_collect(m, "_qi", NB_TRUNC)).to_numpy() if len(m) else None
    # frameshifts: truncating variants in the exon that holds the new stop codon
    # (and whole-exon deletions: truncating variants in the exon that holds the deletion's new stop codon)
    if "fs_ptc_exon" in qi:
        pe = qi["fs_ptc_exon"].where(qi["consequence"] == "frameshift")
        if "del_ptc_exon" in qi:
            pe = pe.fillna(qi["del_ptc_exon"])
        qp = qi.assign(_pe=pe)[pe.notna()][["_qi", "variant_id", "gene", "_pe"]]
        m = qp.rename(columns={"_pe": "g_exon"}).merge(tr, on=["gene", "g_exon"], suffixes=("", "_nb"))
        m = m[m["variant_id"] != m["variant_id_nb"]].rename(columns={"variant_id_nb": "nb_id", "residue": "nb_residue"})
        q["nb_trunc_ptc_exon"] = qi["_qi"].map(_collect(m, "_qi", NB_TRUNC)).to_numpy() if len(m) else None
    # start-loss queries: other variants changing the start codon, and truncating variants before the next in-frame Met
    # (any class: the rules choose which classes and review levels count)
    sl = qi["start_loss_like"].astype(bool) if "start_loss_like" in qi else pd.Series(False, index=qi.index)
    if sl.any() and "hits_start_codon" in kb_sub:
        sc = kb_sub[kb_sub["hits_start_codon"].astype(bool)][["gene", "residue"] + NB_COLS]
        m = qi[sl][["_qi", "variant_id", "gene"]].merge(sc, on="gene", suffixes=("", "_nb"))
        m = m[m["variant_id"] != m["variant_id_nb"]].rename(columns={"variant_id_nb": "nb_id", "residue": "nb_residue"})
        q["nb_start_codon"] = qi["_qi"].map(_collect(m, "_qi", NB_TRUNC)).to_numpy() if len(m) else None
    met = pd.to_numeric(qi["next_met"], errors="coerce") if "next_met" in qi else pd.Series(np.nan, index=qi.index)
    qm = qi[sl & met.notna()][["_qi", "variant_id", "gene"]].assign(next_met=met[sl & met.notna()])
    if len(qm):
        met_by_gene = qm.groupby("gene")["next_met"].first()  # one canonical transcript per gene
        ta = kb_sub[kb_sub["consequence"].isin({"nonsense", "frameshift"}) & kb_sub["residue"].notna()
                    & kb_sub["gene"].isin(met_by_gene.index)][["gene", "residue"] + NB_COLS]
        ta = ta[(ta["residue"] >= 2) & (ta["residue"] < ta["gene"].map(met_by_gene).astype(float))]
        m = qm.merge(ta, on="gene", suffixes=("", "_nb"))
        m = m[(m["variant_id"] != m["variant_id_nb"]) & (m["residue"] < m["next_met"])]
        m = m.rename(columns={"variant_id_nb": "nb_id", "residue": "nb_residue"})
        q["nb_ptc_before_next_met"] = qi["_qi"].map(_collect(m, "_qi", NB_TRUNC)).to_numpy() if len(m) else None
    # same splice site (context for canonical splice variants)
    sp = kb_c[(kb_c["consequence"] == "canonical_splice") & kb_c["g_splice_exon"].notna()][["gene", "g_splice_exon", "g_splice_type"] + NB_COLS]
    qs = qi[(qi["consequence"] == "canonical_splice") & qi["g_splice_exon"].notna()][["_qi", "variant_id", "gene", "g_splice_exon", "g_splice_type"]]
    m = qs.merge(sp, on=["gene", "g_splice_exon", "g_splice_type"], suffixes=("", "_nb"))
    m = m[m["variant_id"] != m["variant_id_nb"]].rename(columns={"variant_id_nb": "nb_id"})
    q["nb_splice_site"] = qi["_qi"].map(_collect(m, "_qi", ["nb_id", "variation_id", "hgvs_c", "cls", "stars"])).to_numpy() if len(m) else None
    # same genomic position, other allele (context for intronic and synonymous variants that may act on splicing)
    near = {"intronic", "synonymous"}
    sq = kb_c[kb_c["consequence"].isin(near)][["gene", "pos"] + NB_COLS]
    qq = qi[qi["consequence"].isin(near) & qi["pos"].notna()][["_qi", "variant_id", "gene", "pos"]]
    m = qq.astype({"pos": float}).merge(sq.astype({"pos": float}), on=["gene", "pos"], suffixes=("", "_nb"))
    m = m[m["variant_id"] != m["variant_id_nb"]].rename(columns={"variant_id_nb": "nb_id"})
    q["nb_splice_pos"] = qi["_qi"].map(_collect(m, "_qi", ["nb_id", "variation_id", "hgvs_c", "cls", "stars"])).to_numpy() if len(m) else None
    # stop-lost queries, and frameshifts that read through to the end of the mRNA (non-stop decay): other stop-lost
    # variants in the gene (any class), with the length of their extension
    nsd_fs = (qi["consequence"] == "frameshift") & (qi["nsd_predicted"] == True) if "nsd_predicted" in qi else False  # noqa: E712
    qsl = qi[(qi["consequence"] == "stop_lost") | nsd_fs][["_qi", "variant_id", "gene"]]
    if len(qsl):
        sl = kb_sub[(kb_sub["consequence"] == "stop_lost") & kb_sub["gene"].isin(set(qsl["gene"]))][["gene", "residue", "pos", "ref", "alt"] + NB_COLS]
        ext = [_partner_ext(models.get(g), p, rf, al, hp) for g, p, rf, al, hp in zip(sl["gene"], sl["pos"], sl["ref"], sl["alt"], sl["hgvs_p"])]
        sl = sl.assign(nb_ext_codons=pd.Series([e[0] for e in ext], index=sl.index, dtype=object),
                       nb_nsd=pd.Series([e[1] for e in ext], index=sl.index, dtype=object))
        m = qsl.merge(sl.drop(columns=["pos", "ref", "alt"]), on="gene", suffixes=("", "_nb"))
        m = m[m["variant_id"] != m["variant_id_nb"]].rename(columns={"variant_id_nb": "nb_id", "residue": "nb_residue"})
        q["nb_stop_lost"] = qi["_qi"].map(_collect(m, "_qi", NB_TRUNC + ["nb_ext_codons", "nb_nsd"])).to_numpy() if len(m) else None
    # in-frame indel queries: in-frame indels in the gene (any class) whose residue range overlaps or adjoins the query's
    qin = qi[qi["consequence"] == "inframe_indel"]
    if len(qin):
        first = qin["if_first_res"] if "if_first_res" in qin else pd.Series(np.nan, index=qin.index)
        last = qin["if_last_res"] if "if_last_res" in qin else pd.Series(np.nan, index=qin.index)
        # HGVS p. only when the query's own allele could not be placed on the CDS
        placed = qin["if_within_exon"].notna() if "if_within_exon" in qin else pd.Series(False, index=qin.index)
        hp = [parse_p_inframe(h) if (pd.isna(f) and not pl) else None for f, h, pl in zip(first, qin["hgvs_p"], placed)]
        qin = qin.assign(_f=[f if pd.notna(f) else (h[0] if h else np.nan) for f, h in zip(first, hp)],
                         _l=[v if pd.notna(v) else (h[1] if h else np.nan) for v, h in zip(last, hp)])
        qin = qin[qin["_f"].notna()][["_qi", "variant_id", "gene", "_f", "_l"]]
        ifr = kb_sub[(kb_sub["consequence"] == "inframe_indel") & kb_sub["gene"].isin(set(qin["gene"]))][["gene", "residue", "pos", "ref", "alt"] + NB_COLS]
        geo = [_partner_range(models.get(g), p, rf, al, h) for g, p, rf, al, h in zip(ifr["gene"], ifr["pos"], ifr["ref"], ifr["alt"], ifr["hgvs_p"])]
        ifr = ifr.assign(nb_first_res=[x[0] for x in geo], nb_last_res=[x[1] for x in geo],
                         nb_aa_delta=pd.Series([x[2] for x in geo], index=ifr.index, dtype=object))
        ifr = ifr[ifr["nb_first_res"].notna()].drop(columns=["pos", "ref", "alt"])
        m = qin.merge(ifr, on="gene", suffixes=("", "_nb"))
        m = m[(m["variant_id"] != m["variant_id_nb"]) & (m["nb_first_res"] <= m["_l"] + 1) & (m["nb_last_res"] >= m["_f"] - 1)]
        m = m.rename(columns={"variant_id_nb": "nb_id", "residue": "nb_residue"})
        m = m.astype({"nb_first_res": int, "nb_last_res": int}).astype({"nb_first_res": object, "nb_last_res": object})
        q["nb_inframe"] = qi["_qi"].map(_collect(m, "_qi", NB_TRUNC + ["nb_first_res", "nb_last_res", "nb_aa_delta"])).to_numpy() if len(m) else None
    for c in NB_LISTS:
        if c not in q.columns:
            q[c] = None
        q[c] = q[c].map(lambda x: x if isinstance(x, list) else [])
    # P/LP variants (>=1 star) downstream of a PTC / upstream of a rescue Met (critical-region proxies)
    plp1 = kb_sub[kb_sub["cls"].isin(PLP) & (kb_sub["stars"] >= 1) & kb_sub["residue"].notna()
                  & kb_sub["consequence"].isin({"missense", "inframe_indel", "nonsense", "frameshift", "start_lost"})]
    by_gene = {g: (np.sort(d["residue"].to_numpy()), np.sort(d.loc[d["consequence"].isin({"missense", "inframe_indel"}), "residue"].to_numpy()))
               for g, d in plp1.groupby("gene")}
    down_any, down_mis, up_met = [], [], []
    for g, r, met, sl in zip(q["gene"], q["ptc_residue"], q["next_met"], q["start_loss_like"]):
        allr, misr = by_gene.get(g, (np.array([]), np.array([])))
        if pd.notna(r):
            down_any.append(int(len(allr) - np.searchsorted(allr, r, side="right")))
            down_mis.append(int(len(misr) - np.searchsorted(misr, r, side="right")))
        else:
            down_any.append(None)
            down_mis.append(None)
        if sl and met:
            up_met.append(int(np.searchsorted(allr, met, side="left") - np.searchsorted(allr, 2, side="left")))
        else:
            up_met.append(None)
    q["plp_downstream_any"] = down_any
    q["plp_downstream_missense"] = down_mis
    q["plp_before_next_met"] = up_met
    return q
