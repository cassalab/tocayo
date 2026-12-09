"""Build the per-variant evidence context: annotation + gene-model geometry + ClinVar neighbours.

Everything here is vectorised over a pandas DataFrame so that the same code serves one variant
or all of ClinVar. The output is one row per query variant with plain columns (numbers, strings)
plus a few list columns holding the ClinVar neighbours that the rules cite.
"""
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
    a = pd.DataFrame([ann.get(v, {}) if isinstance(v, str) else {} for v in q["variant_id"]])
    a = a.drop(columns=[c for c in ("variant_id",) if c in a.columns])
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
    return sub


def add_query_geometry(q, models):
    q = add_geometry(q, models)
    # residue on the MANE/canonical transcript: VEP's if annotated, else the gene model's, else ClinVar's HGVS
    vep_pos = pd.to_numeric(q["vep_protein_start"], errors="coerce")
    q["residue"] = vep_pos.where(vep_pos.notna(), q["g_residue"])
    q["residue"] = q["residue"].where(q["residue"].notna() | q["g_n_exons"].notna(), q["cv_protein_position"])
    # protein-truncation geometry
    fs_off = pd.to_numeric(q["vep_fs_ter_offset"], errors="coerce")
    fs_start = pd.to_numeric(q["vep_fs_start"], errors="coerce") if "vep_fs_start" in q else pd.Series(np.nan, index=q.index)
    fs_ptc = (fs_start.fillna(q["residue"]) + fs_off - 1).where(fs_off.notna(), q["residue"])
    ptc = np.where(q["consequence"] == "nonsense", q["residue"], np.where(q["consequence"] == "frameshift", fs_ptc, np.nan))
    q["ptc_residue"] = ptc
    q["ptc_from_vep"] = (q["consequence"] == "frameshift") & fs_off.notna()
    nmd, skip_rows = [], []
    for g, r, cons, se in zip(q["gene"], q["ptc_residue"], q["consequence"], q["g_splice_exon"]):
        gm = models.get(g)
        nmd.append(gm.nmd_for_codon(r) if (gm is not None and pd.notna(r)) else None)
        skip_rows.append(gm.skip_exon_consequence(int(se)) if (gm is not None and cons == "canonical_splice" and pd.notna(se)) else None)
    q["nmd_predicted"] = nmd
    q["skip"] = skip_rows
    plen = q["g_protein_length"]
    q["removed_fraction"] = np.where(q["ptc_residue"].notna() & plen.notna(), 1 - (q["ptc_residue"] - 1) / plen, np.nan)
    q["start_loss_like"] = [c == "start_lost" or (isinstance(s, dict) and s.get("frame") == "start_loss")
                            for c, s in zip(q["consequence"], q["skip"])]
    q["next_met"] = [models[g].next_inframe_met() if (g in models and sl) else None
                     for g, sl in zip(q["gene"], q["start_loss_like"])]
    return q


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


def _collect(m, key, cols):
    m = m.copy()
    m["_d"] = m[cols].to_dict("records")
    return m.groupby(key)["_d"].agg(list)


def add_neighbours(q, kb_sub):
    """Attach lists of classified ClinVar variants that bear on each query (excluding the query itself)."""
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
    q["nb_trunc_exon"] = qi["_qi"].map(_collect(m, "_qi", ["nb_id", "variation_id", "hgvs_c", "hgvs_p", "consequence", "cls", "stars", "nb_residue"])).to_numpy() if len(m) else None
    # same splice site (context for canonical splice variants)
    sp = kb_c[(kb_c["consequence"] == "canonical_splice") & kb_c["g_splice_exon"].notna()][["gene", "g_splice_exon", "g_splice_type"] + NB_COLS]
    qs = qi[(qi["consequence"] == "canonical_splice") & qi["g_splice_exon"].notna()][["_qi", "variant_id", "gene", "g_splice_exon", "g_splice_type"]]
    m = qs.merge(sp, on=["gene", "g_splice_exon", "g_splice_type"], suffixes=("", "_nb"))
    m = m[m["variant_id"] != m["variant_id_nb"]].rename(columns={"variant_id_nb": "nb_id"})
    q["nb_splice_site"] = qi["_qi"].map(_collect(m, "_qi", ["nb_id", "variation_id", "hgvs_c", "cls", "stars"])).to_numpy() if len(m) else None
    for c in ("nb_same_aa", "nb_diff_aa", "nb_trunc_exon", "nb_splice_site"):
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
