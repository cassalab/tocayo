"""Variant annotation through Ensembl VEP: consequence on the MANE Select / canonical transcript,
REVEL, AlphaMissense, SpliceAI (masked), CADD, LOFTEE, and gnomAD v4 exome/genome frequencies.

Two sources share one parser:
  * the Ensembl VEP REST service (default; batches of up to 200, cached in SQLite), and
  * JSON lines written by a local VEP install (`vep --json` with the same plugins), for large runs:
        python -m tocayo import-vep-json vep_output.json --cache-dir CACHE
"""
import gzip
import json
import re

from . import rest

VEP_OPTS = {"REVEL": 1, "AlphaMissense": 1, "numbers": 1, "hgvs": 1, "mane": 1, "canonical": 1,
            "SpliceAI": 1, "CADD": 1, "LoF": 1, "af_gnomade": 1, "af_gnomadg": 1}
# gnomAD "grpmax" genetic-ancestry groups (bottlenecked groups excluded, as in gnomAD's own grpmax)
GRPMAX = ["afr", "amr", "eas", "nfe", "sas"]


def _vep_input(vid):
    c, p, r, a = vid.split("-")
    return f"{c} {p} . {r} {a} . . ."


def _vid_from_input(s):
    f = s.split()
    return f"{f[0]}-{f[1]}-{f[3]}-{f[4]}"


def pick_transcript(tcs, gene=None):
    """MANE Select first, then Ensembl canonical, then any protein-coding transcript (optionally of `gene`)."""
    if gene:
        g = [t for t in tcs if t.get("gene_symbol") == gene]
        tcs = g or tcs
    for key in (lambda t: "mane_select" in t, lambda t: t.get("canonical") == 1,
                lambda t: t.get("biotype") == "protein_coding"):
        hit = [t for t in tcs if key(t)]
        if hit:
            return hit[0]
    return tcs[0] if tcs else None


def _gene_fields(tcs, t):
    """Fields of transcript t, with SpliceAI and REVEL fallbacks over the transcripts of t's gene."""
    rec = {}
    gene = t.get("gene_symbol")
    same = [x for x in tcs if x.get("gene_symbol") == gene]
    # SpliceAI and the most damaging per-gene values can sit on any transcript: take the max over the gene
    sai = [x["spliceai"] for x in same if isinstance(x.get("spliceai"), dict)]
    if sai:
        best = max(sai, key=lambda s: max(s.get(k, 0) or 0 for k in ("DS_AG", "DS_AL", "DS_DG", "DS_DL")))
        rec["spliceai_max"] = max(best.get(k, 0) or 0 for k in ("DS_AG", "DS_AL", "DS_DG", "DS_DL"))
        rec["spliceai_detail"] = {k: best.get(k) for k in ("DS_AG", "DS_AL", "DS_DG", "DS_DL", "DP_AG", "DP_AL", "DP_DG", "DP_DL")}
    am = t.get("alphamissense") or {}
    hgvsp = t.get("hgvsp") or ""
    fs = re.search(r"p\.[A-Z][a-z]{2}(\d+)[A-Za-z]*fsTer(\d+)", hgvsp)
    rec.update({
        "gene": gene, "transcript": t.get("transcript_id"), "mane_select": t.get("mane_select"),
        "consequence_terms": ",".join(t.get("consequence_terms", [])), "impact": t.get("impact"),
        "hgvsc": (t.get("hgvsc") or "").split(":")[-1] or None, "hgvsp": hgvsp.split(":")[-1] or None,
        "protein_start": t.get("protein_start"), "protein_end": t.get("protein_end"), "amino_acids": t.get("amino_acids"),
        "cds_start": t.get("cds_start"), "exon": t.get("exon"), "intron": t.get("intron"),
        "revel": t.get("revel"), "alphamissense": am.get("am_pathogenicity"), "alphamissense_class": am.get("am_class"),
        "cadd_phred": t.get("cadd_phred"), "cadd_raw": t.get("cadd_raw"),
        "loftee": t.get("lof"), "loftee_filter": t.get("lof_filter"), "loftee_flags": t.get("lof_flags"),
        "fs_ter_offset": int(fs.group(2)) if fs else None,
        "fs_start": int(fs.group(1)) if fs else None,
    })
    if rec["revel"] is None:  # REVEL is reported per transcript; fall back to any transcript of the gene
        rv = [x.get("revel") for x in same if x.get("revel") is not None]
        rec["revel"] = max(rv) if rv else None
    return rec


def slim(v):
    """Flatten one VEP JSON record to the fields the evidence rules use."""
    vid = _vid_from_input(v["input"]) if "input" in v else v.get("id")
    _, _, ref, alt = vid.split("-")
    if len(ref) != len(alt) and ref[0] == alt[0]:  # VEP keys frequencies by the trimmed allele
        alt = alt[1:] or "-"
    rec = {"variant_id": vid, "most_severe": v.get("most_severe_consequence")}
    freq = {}
    for c in v.get("colocated_variants", []) or []:
        f = (c.get("frequencies") or {}).get(alt)
        if f and any(k.startswith("gnomad") for k in f):
            freq = f
            if c.get("id", "").startswith("rs"):
                rec["rsid"] = c["id"]
            break
    rec["gnomad_exomes_af"] = freq.get("gnomade")
    rec["gnomad_genomes_af"] = freq.get("gnomadg")
    grp = [freq.get(f"{src}_{g}") for src in ("gnomade", "gnomadg") for g in GRPMAX]
    grp = [x for x in grp if x is not None]
    rec["gnomad_grpmax_af"] = max(grp) if grp else None
    rec["in_gnomad"] = bool(freq) and any((freq.get(k) or 0) > 0 for k in freq if k.startswith("gnomad"))
    tcs = v.get("transcript_consequences") or []
    pc = [x for x in tcs if x.get("biotype") == "protein_coding"] or tcs
    t = pick_transcript(pc)
    if t is None:
        return rec
    rec.update(_gene_fields(tcs, t))
    # overlapping genes: keep each other gene's fields so a caller that knows the gene can use them
    others = {}
    for g in dict.fromkeys(x.get("gene_symbol") for x in pc):
        if g and g != rec["gene"]:
            tg = pick_transcript(pc, g)
            if tg is not None and tg.get("gene_symbol") == g:
                others[g] = _gene_fields(tcs, tg)
    if others:
        rec["by_gene"] = others
    return rec


def fetch(variant_ids, cache, workers=2, log=None, batch=200):
    """variant_id -> slim record, from cache or the VEP REST service."""
    def run(b):
        r = rest.request("/vep/homo_sapiens/region", dict(VEP_OPTS, variants=[_vep_input(x) for x in b]), log=log)
        if r is None:
            return None
        if isinstance(r, dict) and "_error" in r:
            if len(b) == 1:
                return {b[0]: {"variant_id": b[0], "_error": r.get("_body", "")[:200]}}
            h = len(b) // 2
            x, y = run(b[:h]), run(b[h:])
            return None if x is None or y is None else {**x, **y}
        return {s["variant_id"]: s for s in (slim(v) for v in r)}

    return rest.batched_fetch(variant_ids, run, cache, "vep", batch, workers, log, "variants")


def import_vep_json(path, cache, log=print):
    """Load JSON-lines output of a local `vep --json` run into the annotation cache."""
    op = gzip.open if path.endswith(".gz") else open
    buf, n = {}, 0
    with op(path, "rt") as f:
        for line in f:
            if not line.strip():
                continue
            s = slim(json.loads(line))
            buf[s["variant_id"]] = s
            if len(buf) >= 50000:
                cache.put_many("vep", buf)
                n += len(buf)
                buf = {}
                log(f"  imported {n:,}")
    cache.put_many("vep", buf)
    n += len(buf)
    log(f"imported {n:,} VEP records from {path}")
    return n
