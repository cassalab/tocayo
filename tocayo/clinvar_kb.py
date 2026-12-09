"""Build a columnar ClinVar knowledge base (Parquet) from NCBI's variant_summary.txt.gz.

One row per GRCh38 variant with VCF-style alleles. HGVS names are parsed into the fields that the
evidence rules need (consequence class, protein position, amino acids, splice offset), so ClinVar
neighbours can be found with table joins instead of per-variant VEP calls.

    python -m tocayo build-kb variant_summary.txt.gz kb/clinvar_kb.parquet
"""
import json
import os
import re
import time

import numpy as np
import pandas as pd

USE = ["Type", "Name", "GeneSymbol", "ClinicalSignificance", "LastEvaluated", "Assembly", "Chromosome",
       "ReviewStatus", "NumberSubmitters", "VariationID", "PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF",
       "PhenotypeList", "OriginSimple"]

# Review status -> ClinVar gold stars. Both old ("interpretations") and new ("classifications") wording.
STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, conflicting interpretations": 1,
    "criteria provided, conflicting classifications": 1,
    "criteria provided, single submitter": 1,
    "no assertion for the individual variant": 0,
    "no assertion criteria provided": 0,
    "no assertion provided": 0,
    "no classification provided": 0,
    "no classification for the single variant": 0,
    "no classifications from unflagged records": 0,
}

# Germline classification -> short class. Anything not listed (risk factor, drug response, low penetrance,
# "-" = no germline classification, ...) becomes "other" and is never used as P/LP or B/LB evidence.
CLASS = {
    "Pathogenic": "P", "Likely pathogenic": "LP", "Pathogenic/Likely pathogenic": "PLP",
    "Benign": "B", "Likely benign": "LB", "Benign/Likely benign": "BLB",
    "Uncertain significance": "VUS",
    "Conflicting classifications of pathogenicity": "CONF", "Conflicting interpretations of pathogenicity": "CONF",
    "not provided": "NP", "-": "NONE",
}
AA3 = {"Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "His", "Ile", "Leu", "Lys", "Met", "Phe", "Pro",
       "Ser", "Thr", "Trp", "Tyr", "Val", "Sec", "Ter"}
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def _class(sig):
    s = sig.fillna("-").astype(str)
    # "Pathogenic; risk factor" style compound entries: keep the germline part before ';'
    first = s.str.split(";", n=1).str.get(0).str.strip()
    return first.map(CLASS).fillna("other")


def parse_hgvs(df):
    """Vectorised parse of ClinVar Name strings, e.g. 'NM_007294.4(BRCA1):c.5266dup (p.Gln1756fs)'."""
    name = df["Name"].fillna("").astype(str)
    m = name.str.extract(r"^(?P<tx>[NX][MR]_\d+(?:\.\d+)?)\((?P<gene_hgvs>[^)]+)\):(?P<hgvs_c>c\.[^ ]+)(?: \((?P<hgvs_p>p\.[^)]+)\))?")
    for c in m.columns:
        df[c] = m[c]
    df["gene"] = df["gene_hgvs"].where(df["gene_hgvs"].notna(), df["GeneSymbol"])
    df["gene"] = df["gene"].where(~df["gene"].fillna("").str.contains(r"[|;]"), None)
    hp = df["hgvs_p"].fillna("")
    p = hp.str.extract(r"^p\.\(?(?P<ref_aa>[A-Z][a-z]{2})(?P<protein_position>\d+)(?P<rest>.*?)\)?$")
    df["ref_aa"] = p["ref_aa"]
    df["protein_position"] = pd.to_numeric(p["protein_position"], errors="coerce")
    rest = p["rest"].fillna("")
    alt3 = rest.str.extract(r"^([A-Z][a-z]{2})$")[0]
    hc = df["hgvs_c"].fillna("")
    cpos = hc.str.extract(r"^c\.(?P<c_pos>\d+)(?P<off>[+-]\d+)?")
    df["c_pos"] = pd.to_numeric(cpos["c_pos"], errors="coerce")
    df["splice_offset"] = pd.to_numeric(cpos["off"], errors="coerce")
    utr = hc.str.match(r"^c\.[-*]")

    cons = pd.Series("other", index=df.index, dtype=object)
    is_fs = rest.str.contains("fs")
    is_ext = (df["ref_aa"] == "Ter") & rest.str.contains("ext|[A-Z][a-z]{2}", regex=True)
    is_stop = (alt3 == "Ter") & (df["ref_aa"] != "Ter")
    is_syn = rest.str.startswith("=") | hp.str.contains(r"p\.\(?=", regex=True) | (alt3 == df["ref_aa"])
    is_start = (df["ref_aa"] == "Met") & (df["protein_position"] == 1) & ~is_syn
    is_inframe = rest.str.contains(r"del|dup|ins", regex=True) & ~is_fs
    is_mis = alt3.notna() & ~is_stop & ~is_syn & (df["ref_aa"] != "Ter") & alt3.isin(AA3)
    off = df["splice_offset"]
    is_canon = df["hgvs_p"].isna() & off.isin([1, 2, -1, -2]) & df["c_pos"].notna() & ~utr \
        & hc.str.match(r"^c\.\d+[+-][12][ACGT]>[ACGT]$|^c\.\d+[+-][12]del[ACGT]?$|^c\.\d+[+-][12]dup[ACGT]?$")
    is_intr = df["hgvs_p"].isna() & off.notna() & ~is_canon & ~utr
    cons[is_intr] = "intronic"
    cons[utr] = "utr"
    cons[is_canon] = "canonical_splice"
    cons[is_inframe] = "inframe_indel"
    cons[is_mis] = "missense"
    cons[is_syn] = "synonymous"
    cons[is_ext] = "stop_lost"
    cons[is_start] = "start_lost"
    cons[is_stop] = "nonsense"
    cons[is_fs] = "frameshift"
    df["consequence"] = cons
    df["alt_aa"] = alt3.where(is_mis | is_stop | is_syn)
    df.loc[is_syn, "alt_aa"] = df.loc[is_syn, "ref_aa"]
    return df


def _snv_codon_window(df):
    """Genomic window of the codon of a coding SNV (used to confirm that two ClinVar names on
    different transcripts refer to the same codon). Same logic as the original tocayo scripts."""
    c = df["hgvs_c"].fillna("").str.extract(r"^c\.(\d+)([ACGT])>([ACGT])$")
    plus = (c[1] == df["ref"]) & (c[2] == df["alt"])
    minus = (c[1].map(COMP) == df["ref"]) & (c[2].map(COMP) == df["alt"])
    strand = np.where(plus, 1, np.where(minus, -1, 0))
    codonpos = (pd.to_numeric(c[0], errors="coerce") - 1) % 3 + 1
    lo = np.where(strand == 1, df["pos"] - (codonpos - 1), np.where(strand == -1, df["pos"] - (3 - codonpos), np.nan))
    df["strand_hgvs"] = strand
    df["codon_lo"] = lo
    return df


def build(src, out, log=print):
    t0 = time.time()
    parts, n_rows = [], 0
    for ch in pd.read_csv(src, sep="\t", dtype=str, usecols=USE, chunksize=1_000_000, na_values=["na"],
                          keep_default_na=False, low_memory=False):
        n_rows += len(ch)
        ch = ch[(ch["Assembly"] == "GRCh38") & (ch["ReferenceAlleleVCF"] != "na") & ch["ReferenceAlleleVCF"].notna()
                & ch["AlternateAlleleVCF"].notna() & (ch["ReferenceAlleleVCF"] != "-") & (ch["AlternateAlleleVCF"] != "-")]
        ch = ch[ch["ReferenceAlleleVCF"].str.fullmatch(r"[ACGTN]+") & ch["AlternateAlleleVCF"].str.fullmatch(r"[ACGTN]+")]
        parts.append(ch)
        log(f"  read {n_rows:,} rows, kept {sum(len(p) for p in parts):,} GRCh38 VCF-style variants ({time.time() - t0:.0f}s)")
    df = pd.concat(parts, ignore_index=True)
    df = df.rename(columns={"Chromosome": "chrom", "PositionVCF": "pos", "ReferenceAlleleVCF": "ref",
                            "AlternateAlleleVCF": "alt", "VariationID": "variation_id", "ReviewStatus": "review_status",
                            "ClinicalSignificance": "clinsig", "Type": "var_type", "LastEvaluated": "last_evaluated",
                            "PhenotypeList": "phenotypes", "NumberSubmitters": "n_submitters", "OriginSimple": "origin"})
    df["pos"] = pd.to_numeric(df["pos"], errors="coerce")
    df = df[df["pos"].notna()].copy()
    df["pos"] = df["pos"].astype(np.int64)
    df["variant_id"] = df["chrom"] + "-" + df["pos"].astype(str) + "-" + df["ref"] + "-" + df["alt"]
    df["cls"] = _class(df["clinsig"])
    df["stars"] = df["review_status"].map(STARS).fillna(0).astype(np.int8)
    df = parse_hgvs(df)
    df = _snv_codon_window(df)
    # one row per allele: prefer the record with most stars, then most submitters
    df["n_submitters"] = pd.to_numeric(df["n_submitters"], errors="coerce").fillna(0).astype(np.int32)
    df = df.sort_values(["variant_id", "stars", "n_submitters"], ascending=[True, False, False])
    df = df.drop_duplicates("variant_id").reset_index(drop=True)
    keep = ["variant_id", "chrom", "pos", "ref", "alt", "variation_id", "var_type", "gene", "tx", "hgvs_c", "hgvs_p",
            "consequence", "ref_aa", "protein_position", "alt_aa", "c_pos", "splice_offset", "strand_hgvs", "codon_lo",
            "cls", "clinsig", "stars", "review_status", "n_submitters", "last_evaluated", "phenotypes", "origin"]
    df = df[keep]
    for c in ["chrom", "var_type", "consequence", "ref_aa", "alt_aa", "cls", "review_status", "origin"]:
        df[c] = df[c].astype("category")
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    df.to_parquet(out, index=False)
    meta = {"source": os.path.abspath(src), "rows_in_file": n_rows, "variants": len(df),
            "built_seconds": round(time.time() - t0, 1),
            "by_class": df["cls"].value_counts().to_dict(),
            "by_consequence": df["consequence"].value_counts().to_dict()}
    json.dump(meta, open(re.sub(r"\.parquet$", "", out) + ".meta.json", "w"), indent=1, default=str)
    log(f"ClinVar KB: {len(df):,} variants written to {out} in {time.time() - t0:.0f}s")
    return df


def load(path):
    return pd.read_parquet(path)
