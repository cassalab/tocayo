"""Orchestration: inputs -> annotation -> gene models -> ClinVar neighbours -> evidence -> outputs.

Each step logs what it did and how long it took, and every variant carries a trace that can be
rendered as text (report.md) or read as JSON (trace.jsonl).
"""
import json
import math
import os
import time

import numpy as np
import pandas as pd

from . import annotate, clinvar_kb, context, genes, inputs, rest
from .evidence import load_profile

KB_COLS = ["variant_id", "chrom", "pos", "ref", "alt", "variation_id", "gene", "tx", "hgvs_c", "hgvs_p", "consequence",
           "ref_aa", "protein_position", "alt_aa", "cls", "clinsig", "stars", "review_status", "phenotypes"]


class Log:
    def __init__(self, quiet=False):
        self.t0 = time.time()
        self.quiet = quiet
        self.steps = []

    def __call__(self, msg):
        if not self.quiet:
            print(f"[{time.time() - self.t0:7.1f}s] {msg}", flush=True)

    def step(self, name):
        self.steps.append((name, time.time()))
        self(f"== {name}")

    def timings(self):
        out, s = {}, self.steps + [("end", time.time())]
        for (a, t1), (_, t2) in zip(s, s[1:]):
            out[a] = round(t2 - t1, 2)
        return out


def _param_value(v):
    """A --param value: JSON when it parses (numbers, true/false/null, lists, objects), else the plain string
    (words such as none or full, file paths, empty)."""
    if not isinstance(v, str):
        return v
    try:
        return json.loads(v)
    except ValueError:
        return v


def _parse_params(defaults, overrides):
    cfg = dict(defaults)
    for k, v in (overrides or {}).items():
        if k not in cfg:
            raise SystemExit(f"unknown parameter {k}; known: {', '.join(sorted(cfg))}")
        cfg[k] = _param_value(v)
    return cfg


def load_extra(path):
    """TSV: variant_id <tab> code <tab> points <tab> reason. e.g. 17-43057062-T-C  PS3_Moderate  2  MAVE score -3.1"""
    out = {}
    if not path:
        return out
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        x = line.rstrip("\n").split("\t") + ["", "", ""]
        out.setdefault(x[0], []).append((x[1], float(x[2]), x[3]))
    return out


def run(queries, kb_path, cache_dir, profile="acmg_svi", params=None, annotation="rest", gene_models="rest",
        clingen=None, gene_config=None, extra=None, workers=2, quiet=False, kb=None, log=None, trusted_ids=False):
    log = log or Log(quiet)
    cache = rest.Cache(os.path.join(cache_dir, "ensembl_cache.sqlite"))
    prof = load_profile(profile)
    cfg = _parse_params(prof.DEFAULTS, params)

    log.step("1. ClinVar knowledge base")
    if kb is None:
        kb = pd.read_parquet(kb_path, columns=KB_COLS)
    log(f"{len(kb):,} ClinVar variants loaded from {kb_path}")

    log.step("2. Resolve input")
    resolved = [(v, v, "ClinVar KB") for v in queries] if trusted_ids else inputs.resolve(queries, cache, kb, log)
    bad = [r for r in resolved if r[1] is None]
    log(f"{len(resolved)} input variants; {len(resolved) - len(bad)} resolved to GRCh38 alleles" + (f"; {len(bad)} unresolved" if bad else ""))
    for r in bad[:10]:
        log(f"   unresolved: {r[0]} ({r[2]})")

    log.step("3. Annotate (Ensembl VEP: MANE transcript, REVEL, SpliceAI, CADD, LOFTEE, gnomAD)")
    vids = [r[1] for r in resolved if r[1]]
    ann = _annotate(vids, cache, annotation, workers, log)
    log(f"{len(ann):,} of {len(set(vids)):,} variants annotated (mode: {annotation})")

    q = context.build_query_frame(resolved, kb, ann)

    log.step("4. Gene models (canonical/MANE transcript, exons, CDS sequence, isoforms)")
    gene_list = sorted(set(q["gene"].dropna()))
    models = _models(gene_list, cache, gene_models, workers, log)
    log(f"{len(models)} of {len(gene_list)} gene models available")

    log.step("5. ClinVar neighbours and gene-level LoF statistics")
    kb_sub = context.kb_frame_for_rules(kb, gene_list, models)
    log(f"{len(kb_sub):,} ClinVar variants in the {len(gene_list)} query genes mapped to canonical transcripts")
    q = context.add_query_geometry(q, models)
    q = context.add_neighbours(q, kb_sub, models)
    gt = context.gene_lof_table(kb_sub, context.load_clingen_dosage(clingen))
    # SpliceAI for partner variants: P/LP missense partners cited by PS1/PM5 (splicing caveat), and classified
    # (P/LP and B/LB) partners at the same splice site or the same genomic position (SpliceAI strength)
    splice_cols = ("nb_splice_site", "nb_splice_pos")
    nb_ids = sorted({n["nb_id"] for col in ("nb_same_aa", "nb_diff_aa") for lst in q[col] for n in lst if n["cls"] in context.PLP}
                    | {n["nb_id"] for col in splice_cols for lst in q[col] for n in lst if n["cls"] in context.PLP | context.BLB})
    if nb_ids:
        log(f"annotating {len(nb_ids)} partner variants (P/LP missense partners: splicing check; splice-site and same-position partners: SpliceAI strength)")
        nb_ann = _annotate(nb_ids, cache, annotation, workers, log)
        for col in ("nb_same_aa", "nb_diff_aa") + splice_cols:
            for lst in q[col]:
                for n in lst:
                    a = nb_ann.get(n["nb_id"])
                    n["spliceai"] = a.get("spliceai_max") if a else None
    n_nb = int(sum(q[c].map(len).sum() for c in ("nb_same_aa", "nb_diff_aa", "nb_trunc_exon", "nb_splice_site", "nb_splice_pos")))
    log(f"{n_nb} classified ClinVar neighbour links found")

    log.step(f"6. Evidence ({prof.NAME})")
    ctx = {"gene_table": gt, "gene_config": _load_gene_config(gene_config), "extra": load_extra(extra), "models": models}
    res, evrows, traces = evaluate_frame(q, prof, cfg, ctx)
    log(f"evaluated {len(res):,} variants")
    log.step("done")
    return res, evrows, traces, log


def evaluate_frame(q, prof, cfg, ctx):
    records = q.to_dict("records")
    res, evrows, traces = [], [], []
    for r in records:
        r = {k: (None if isinstance(v, float) and v != v else v) for k, v in r.items()}  # NaN -> None
        if not isinstance(r.get("variant_id"), str):
            res.append({"query": r["query"], "variant_id": None, "class": None, "note": r["input_note"]})
            traces.append({"query": r["query"], "variant_id": None, "note": r["input_note"]})
            continue
        ev = prof.evaluate(r, cfg, ctx)
        comb = prof.combine(ev, cfg)
        res.append(_summary_row(r, ev, comb))
        for e in ev:
            evrows.append({"variant_id": r["variant_id"], **{k: v for k, v in e.as_dict().items() if k != "detail"}})
        traces.append(_trace(r, ev, comb))
    return pd.DataFrame(res), pd.DataFrame(evrows), traces


def _annotate(vids, cache, mode, workers, log):
    if not vids or mode == "none":
        return {}
    if mode == "cache":
        got = cache.get_many("vep", vids)
        return {k: v for k, v in got.items() if not v.get("_missing")}
    return annotate.fetch(vids, cache, workers=workers, log=log)


def _models(gene_list, cache, mode, workers, log):
    if mode == "none" or not gene_list:
        return {}
    if mode == "cache":
        got = cache.get_many("gene_models", gene_list)
        return {k: genes.GeneModel(v) for k, v in got.items() if not v.get("_missing")}
    return genes.fetch_models(gene_list, cache, log=log, workers=workers)


def _load_gene_config(path):
    """TSV with header: gene, then any of bs1_af, lof_mechanism (established/likely/suspected/uncertain)."""
    if not path:
        return {}
    d = pd.read_csv(path, sep="\t", dtype=str).set_index("gene")
    out = {}
    for g, row in d.iterrows():
        out[g] = {k: (float(v) if k.endswith("_af") else v) for k, v in row.items() if isinstance(v, str) and v}
    return out


def _clean(v):
    if isinstance(v, float) and math.isnan(v):
        return None
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating,)):
        return None if np.isnan(v) else float(v)
    return v


def _summary_row(r, ev, comb):
    g = lambda k: _clean(r.get(k))
    return {
        "query": g("query"), "variant_id": g("variant_id"), "gene": g("gene"), "transcript": g("transcript"),
        "mane_select": g("vep_mane_select"), "hgvs_c": g("hgvs_c"), "hgvs_p": g("hgvs_p"), "consequence": g("consequence"),
        "clinvar_variation_id": g("cv_variation_id"), "clinvar_class": g("cv_clinsig"), "clinvar_stars": g("cv_stars"),
        "revel": g("vep_revel"), "alphamissense": g("vep_alphamissense"), "spliceai_max": g("vep_spliceai_max"),
        "cadd_phred": g("vep_cadd_phred"), "gnomad_grpmax_af": g("vep_gnomad_grpmax_af"), "loftee": g("vep_loftee"),
        "exon": g("g_exon"), "n_exons": g("g_n_exons"), "nmd_predicted": g("nmd_predicted"),
        "codes": comb["codes"], "points": comb["points"], "class": comb["class"],
    }


def _trace(r, ev, comb):
    keep = ["query", "input_note", "variant_id", "gene", "transcript", "vep_mane_select", "hgvs_c", "hgvs_p", "consequence",
            "residue", "ref_aa", "alt_aa", "cv_variation_id", "cv_clinsig", "cv_stars", "cv_review_status", "cv_phenotypes",
            "vep_rsid", "vep_revel", "vep_alphamissense", "vep_alphamissense_class", "vep_spliceai_max", "vep_cadd_phred",
            "vep_gnomad_exomes_af", "vep_gnomad_genomes_af", "vep_gnomad_grpmax_af", "vep_in_gnomad", "vep_loftee",
            "vep_loftee_filter", "vep_loftee_flags", "vep__error", "annotated", "g_exon", "g_n_exons", "g_cds", "g_protein_length",
            "g_isoform_frac", "g_splice_exon", "g_splice_type", "ptc_residue", "ptc_from_vep", "fs_first_altered",
            "fs_readthrough", "fs_ptc_exon", "nmd_predicted", "removed_fraction", "skip", "next_met", "plp_before_next_met",
            "plp_downstream_any", "plp_downstream_missense", "nb_same_aa", "nb_diff_aa", "nb_trunc_exon", "nb_trunc_ptc_exon",
            "nb_start_codon", "nb_ptc_before_next_met", "nb_splice_site", "nb_splice_pos", "exons_deleted", "del_ptc_exon",
            "fs_ext_codons", "stoplost_ext_codons", "nsd_predicted", "if_first_res", "if_last_res", "if_aa_delta",
            "if_within_exon", "if_repeat_unit", "if_repeat_copies", "if_repeat_gstart", "if_repeat_gend", "nb_stop_lost",
            "nb_inframe"]
    t = {k: _clean(r.get(k)) for k in keep}
    t["evidence"] = [e.as_dict() for e in ev]
    t["result"] = comb
    return t


# ------------------------------------------------------------------------------------------------
# Outputs
# ------------------------------------------------------------------------------------------------
def write_outputs(out_dir, res, evrows, traces, log, report_limit=200, profile_name=""):
    os.makedirs(out_dir, exist_ok=True)
    res.to_csv(os.path.join(out_dir, "results.tsv"), sep="\t", index=False)
    evrows.to_csv(os.path.join(out_dir, "evidence_long.tsv"), sep="\t", index=False)
    with open(os.path.join(out_dir, "trace.jsonl"), "w") as f:
        for t in traces:
            f.write(json.dumps(t, default=_jsonable) + "\n")
    if len(traces) <= report_limit:
        with open(os.path.join(out_dir, "report.md"), "w") as f:
            f.write(f"# tocayo report ({profile_name})\n\n")
            for t in traces:
                f.write(render_trace(t) + "\n")
    json.dump({"timings_seconds": log.timings(), "variants": len(res),
               "classes": res["class"].value_counts(dropna=False).to_dict() if "class" in res else {}},
              open(os.path.join(out_dir, "run_summary.json"), "w"), indent=1, default=str)


def _jsonable(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return None if np.isnan(o) else float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return str(o)


def _f(x, fmt="{:.3g}"):
    return "n/a" if x is None else fmt.format(x)


def _ext_note(t, ext, stop_lost=False):
    if t.get("nsd_predicted") is True:
        return "; no stop codon before the end of the transcript: non-stop decay predicted"
    if ext is None:
        return ""
    if stop_lost:
        return f"; protein extended by {int(ext)} amino acids to the next in-frame stop codon"
    return f"; new stop codon at p.{int(t['ptc_residue']) if t.get('ptc_residue') else '?'}, {int(ext)} codons past the native stop codon"


def render_trace(t):
    if not t.get("variant_id"):
        return f"## {t['query']}\n\nNot resolved: {t.get('note')}\n"
    L = [f"## {t['query']}  ->  {t['variant_id']} (GRCh38)", ""]
    L.append("**1. Variant**")
    L.append(f"- Gene {t.get('gene')}, transcript {t.get('transcript')}" + (f" (MANE Select {t['vep_mane_select']})" if t.get("vep_mane_select") else ""))
    L.append(f"- {t.get('hgvs_c')} {t.get('hgvs_p') or ''} : {t.get('consequence')}" + (f", dbSNP {t['vep_rsid']}" if t.get("vep_rsid") else ""))
    if t.get("cv_variation_id"):
        L.append(f"- ClinVar VCV{t['cv_variation_id']}: {t.get('cv_clinsig')} ({int(t.get('cv_stars') or 0)} stars, {t.get('cv_review_status')})")
    else:
        L.append("- Not in ClinVar")
    L.append("")
    L.append("**2. Annotation (Ensembl VEP)**")
    if t.get("annotated"):
        L.append(f"- REVEL {_f(t.get('vep_revel'))}; AlphaMissense {_f(t.get('vep_alphamissense'))} (reference only, not scored); "
                 f"SpliceAI max {_f(t.get('vep_spliceai_max'))}; CADD {_f(t.get('vep_cadd_phred'))}")
        L.append(f"- gnomAD exomes AF {_f(t.get('vep_gnomad_exomes_af'))}, genomes AF {_f(t.get('vep_gnomad_genomes_af'))}, "
                 f"group max AF {_f(t.get('vep_gnomad_grpmax_af'))}" + ("" if t.get("vep_in_gnomad") else " (absent)"))
        if t.get("vep_loftee"):
            L.append(f"- LOFTEE {t['vep_loftee']}" + (f" ({t['vep_loftee_filter']})" if t.get("vep_loftee_filter") else ""))
    else:
        L.append("- not annotated" + (f" ({t['vep__error']})" if t.get("vep__error") else ""))
    L.append("")
    L.append("**3. Gene model (canonical transcript)**")
    if t.get("g_n_exons"):
        loc = f"exon {int(t['g_exon'])}/{int(t['g_n_exons'])}" if t.get("g_exon") else (
            f"{t['g_splice_type']} site of exon {int(t['g_splice_exon'])}/{int(t['g_n_exons'])}" if t.get("g_splice_exon") else "intronic/outside CDS")
        L.append(f"- {loc}; protein length {int(t['g_protein_length']) if t.get('g_protein_length') else 'n/a'}; "
                 f"position in {_f(t.get('g_isoform_frac'), '{:.0%}')} of protein-coding isoforms")
        if t.get("ptc_residue"):
            L.append(f"- premature stop at p.{int(t['ptc_residue'])}; NMD predicted: {t.get('nmd_predicted')}; "
                     f"protein removed {_f(t.get('removed_fraction'), '{:.0%}')}; P/LP (>=1*) missense/in-frame downstream: {t.get('plp_downstream_missense') if t.get('plp_downstream_missense') is None else int(t['plp_downstream_missense'])}")
        if t.get("fs_readthrough"):
            L.append(f"- frameshift from p.{int(t['fs_first_altered']) if t.get('fs_first_altered') else '?'}: the new reading frame has no stop codon "
                     f"before the end of the native CDS (read-through into the 3' UTR)" + _ext_note(t, t.get("fs_ext_codons")))
        if t.get("consequence") == "stop_lost":
            L.append("- stop-lost: the native stop codon becomes a sense codon" + (_ext_note(t, t.get("stoplost_ext_codons"), stop_lost=True)
                     if t.get("stoplost_ext_codons") is not None or t.get("nsd_predicted") is not None else "; extension not read (no 3' UTR sequence)"))
        if t.get("consequence") == "inframe_indel" and t.get("if_within_exon") is not None:
            rng = (f"p.{int(t['if_first_res'])}" + (f"-{int(t['if_last_res'])}" if t.get("if_last_res") != t.get("if_first_res") else "")
                   if t.get("if_first_res") is not None else "residues n/a")
            d = t.get("if_aa_delta")
            rep = (f"; repeat {t['if_repeat_unit']} x {t['if_repeat_copies']} (g.{t['if_repeat_gstart']}-{t['if_repeat_gend']})"
                   if t.get("if_repeat_copies") else "; not a repeat-unit change")
            L.append(f"- in-frame change at {rng}, net {'n/a' if d is None else f'{int(d):+d}'} aa; within one coding exon: "
                     f"{'yes' if t['if_within_exon'] else 'no'}{rep}")
        if t.get("skip"):
            s = t["skip"]
            L.append(f"- skipping exon {s['exon']}: {s['frame']}" + (f", new PTC at c.{s.get('ptc_cds')}, NMD {s.get('nmd')}" if s['frame'] in ('out_of_frame', 'in_frame_stop') else "")
                     + f", {s.get('coding_bases_removed')} coding bases")
        if t.get("next_met"):
            L.append(f"- next in-frame Met at p.{int(t['next_met'])}; P/LP (>=1*) variants before it: {int(t.get('plp_before_next_met') or 0)}")
    else:
        L.append("- no gene model")
    L.append("")
    nb = [("same amino acid change", t.get("nb_same_aa")), ("other missense at this residue", t.get("nb_diff_aa")),
          ("truncating variants in this exon", t.get("nb_trunc_exon")),
          ("truncating variants in the exon of the new stop codon", t.get("nb_trunc_ptc_exon")),
          ("other variants at the start codon", t.get("nb_start_codon")),
          ("truncating variants before the next in-frame Met", t.get("nb_ptc_before_next_met")),
          ("variants at this splice site", t.get("nb_splice_site")), ("other alleles at this position", t.get("nb_splice_pos")),
          ("other stop-lost variants in this gene", t.get("nb_stop_lost")),
          ("in-frame indels at overlapping or adjacent residues", t.get("nb_inframe"))]
    nb = [(a, b) for a, b in nb if b]
    L.append("**4. Classified ClinVar neighbours**")
    if not nb:
        L.append("- none")
    for label, lst in nb:
        items = ", ".join(f"{n.get('hgvs_p') or n.get('hgvs_c')} {n['cls']}/{n.get('stars')}*" + (f"/SAI {n['spliceai']:.2f}" if n.get("spliceai") is not None else "") for n in lst[:8])
        L.append(f"- {label} ({len(lst)}): {items}" + (" ..." if len(lst) > 8 else ""))
    L.append("")
    L.append("**5. Evidence**")
    L.append("")
    L.append("| code | applied | points | reason |")
    L.append("|---|---|---|---|")
    for e in t["evidence"]:
        L.append(f"| {e['code']} | {'yes' if e['applied'] else 'no'} | {e['points'] if e['applied'] else ''} | {e['reason']} |")
    res = t["result"]
    L.append("")
    L.append(f"**Result: {res['class']}** ({'stand-alone' if res['points'] is None else str(res['points']) + ' points'}; codes {res['codes'] or 'none'})")
    L.append("")
    return "\n".join(L)
