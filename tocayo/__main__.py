"""Command line interface.

    python -m tocayo build-kb  variant_summary.txt.gz  kb/clinvar_kb.parquet
    python -m tocayo classify  --kb kb/clinvar_kb.parquet  -v 17-43057062-T-C -v NM_007294.4:c.5266dup  -o out/
    python -m tocayo classify  --kb kb/clinvar_kb.parquet  -i variants.vcf  -o out/
    python -m tocayo clinvar   --kb kb/clinvar_kb.parquet  --classes VUS,CONF  -o out_clinvar/
    python -m tocayo import-vep-json  vep_output.json.gz
    python -m tocayo backfill-cdna  --cache-dir tocayo_cache  [--genes genes.txt]
"""
import argparse
import os
import sys

import pandas as pd

from . import annotate, clinvar_kb, genes, pipeline, rest


def _common(p):
    p.add_argument("--kb", required=True, help="ClinVar KB parquet from build-kb")
    p.add_argument("-o", "--out", required=True, help="output directory")
    p.add_argument("--cache-dir", default=os.environ.get("TOCAYO_CACHE", "tocayo_cache"), help="Ensembl response cache (SQLite)")
    p.add_argument("--profile", default="acmg_svi", help="rule profile: acmg_svi, or a path to a profile .py file")
    p.add_argument("--param", action="append", default=[], metavar="KEY=VALUE", help="override a profile parameter (repeatable)")
    p.add_argument("--annotation", choices=["rest", "cache", "none"], default="rest",
                   help="rest: Ensembl VEP REST (cached); cache: cached/imported annotations only; none: ClinVar/gene-model evidence only")
    p.add_argument("--gene-models", choices=["rest", "cache", "none"], default="rest")
    p.add_argument("--clingen-dosage", help="ClinGen_gene_curation_list_GRCh38.tsv (haploinsufficiency scores for the LoF mechanism)")
    p.add_argument("--gene-config", help="TSV with per-gene settings (gene, bs1_af)")
    p.add_argument("--extra-evidence", help="TSV: variant_id, code, points, reason (functional or case-level evidence)")
    p.add_argument("--workers", type=int, default=2, help="parallel Ensembl requests (keep <= 3 for the public server)")
    p.add_argument("-q", "--quiet", action="store_true")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="tocayo", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    b = sub.add_parser("build-kb", help="parse ClinVar variant_summary.txt.gz into a Parquet knowledge base")
    b.add_argument("variant_summary")
    b.add_argument("out_parquet")

    c = sub.add_parser("classify", help="evaluate one or more variants and show every step")
    c.add_argument("-v", "--variant", action="append", default=[], help="variant (genomic, HGVS, rsID, ClinVar VCV); repeatable")
    c.add_argument("-i", "--input", help="file: VCF, or one variant per line")
    c.add_argument("--print", dest="show", action="store_true", help="print the per-variant report to the terminal")
    _common(c)

    v = sub.add_parser("clinvar", help="evaluate ClinVar variants in bulk")
    v.add_argument("--classes", default="VUS,CONF,NP", help="ClinVar classes to evaluate (KB 'cls' codes) or 'all'")
    v.add_argument("--consequences", default="missense,nonsense,frameshift,canonical_splice,start_lost,stop_lost,inframe_indel,synonymous,intronic",
                   help="consequence classes to evaluate, or 'all'")
    v.add_argument("--genes", help="comma-separated gene list (default: all)")
    v.add_argument("--limit", type=int, help="evaluate at most this many variants (for testing)")
    v.add_argument("--chunk-genes", type=int, default=2000, help="genes per processing chunk")
    v.add_argument("--trace", action="store_true", help="also write trace.jsonl (several KB per variant)")
    v.add_argument("--all-evidence", action="store_true",
                   help="also write evidence_all_long.tsv.gz with the codes not applied and their reasons (larger)")
    _common(v)

    g = sub.add_parser("build-genes", help="build all gene models from Ensembl GTF + CDS FASTA into the cache")
    g.add_argument("gtf")
    g.add_argument("cds_fasta")
    g.add_argument("--cdna-fasta", help="Ensembl cDNA FASTA (cdna.all.fa.gz): adds the full transcript sequence (3' UTR)")
    g.add_argument("--cache-dir", default=os.environ.get("TOCAYO_CACHE", "tocayo_cache"))

    f = sub.add_parser("backfill-cdna", help="add canonical-transcript cDNA (3' UTR) to cached gene models that lack it")
    f.add_argument("--genes", help="file with one gene symbol per line (default: every cached coding model)")
    f.add_argument("--cache-dir", default=os.environ.get("TOCAYO_CACHE", "tocayo_cache"))
    f.add_argument("--workers", type=int, default=3, help="parallel Ensembl requests (keep <= 3 for the public server)")

    i = sub.add_parser("import-vep-json", help="load JSON-lines output of a local `vep --json` run into the cache")
    i.add_argument("json")
    i.add_argument("--cache-dir", default=os.environ.get("TOCAYO_CACHE", "tocayo_cache"))

    a = ap.parse_args(argv)
    if a.cmd == "build-kb":
        clinvar_kb.build(a.variant_summary, a.out_parquet)
        return
    if a.cmd == "build-genes":
        from . import genes_gtf
        genes_gtf.build(a.gtf, a.cds_fasta, rest.Cache(os.path.join(a.cache_dir, "ensembl_cache.sqlite")), cdna_fa=a.cdna_fasta)
        return
    if a.cmd == "backfill-cdna":
        syms = [x.strip() for x in open(a.genes) if x.strip() and not x.startswith("#")] if a.genes else None
        res = genes.backfill_cdna(rest.Cache(os.path.join(a.cache_dir, "ensembl_cache.sqlite")), syms,
                                  log=lambda m: print(m, flush=True), workers=a.workers)
        print(res, flush=True)
        return
    if a.cmd == "import-vep-json":
        annotate.import_vep_json(a.json, rest.Cache(os.path.join(a.cache_dir, "ensembl_cache.sqlite")))
        return
    params = dict(x.split("=", 1) for x in a.param)
    kw = dict(cache_dir=a.cache_dir, profile=a.profile, params=params, annotation=a.annotation, gene_models=a.gene_models,
              clingen=a.clingen_dosage, gene_config=a.gene_config, extra=a.extra_evidence, workers=a.workers, quiet=a.quiet)
    prof_name = os.path.basename(a.profile)
    if a.cmd == "classify":
        from .inputs import read_lines
        qs = list(a.variant) + (list(read_lines(a.input)) if a.input else [])
        if not qs:
            sys.exit("no variants given (-v or -i)")
        res, ev, tr, log = pipeline.run(qs, a.kb, **kw)
        pipeline.write_outputs(a.out, res, ev, tr, log, profile_name=prof_name)
        if a.show:
            for t in tr:
                print(pipeline.render_trace(t))
        cols = ["query", "gene", "hgvs_p", "consequence", "codes", "points", "class"]
        with pd.option_context("display.width", 200, "display.max_colwidth", 60):
            print(res[[c for c in cols if c in res]].to_string(index=False))
        print(f"\nwrote {a.out}/results.tsv, evidence_long.tsv, trace.jsonl" + (", report.md" if len(tr) <= 200 else ""))
        return
    if a.cmd == "clinvar":
        run_clinvar(a, kw, prof_name)


def run_clinvar(a, kw, prof_name):
    """Bulk mode: chunk ClinVar by gene so memory stays bounded and each chunk reuses one gene-model fetch."""
    log = pipeline.Log(a.quiet)
    kb = pd.read_parquet(a.kb, columns=pipeline.KB_COLS)
    sel = kb
    if a.classes != "all":
        sel = sel[sel["cls"].isin(a.classes.split(","))]
    if a.consequences != "all":
        sel = sel[sel["consequence"].isin(a.consequences.split(","))]
    if a.genes:
        sel = sel[sel["gene"].isin(a.genes.split(","))]
    sel = sel[sel["gene"].notna()]
    if a.limit:
        sel = sel.head(a.limit)
    genes_all = sorted(sel["gene"].unique())
    log(f"bulk run: {len(sel):,} ClinVar variants in {len(genes_all):,} genes")
    os.makedirs(a.out, exist_ok=True)
    parts_res, parts_ev = [], []
    for k in range(0, len(genes_all), a.chunk_genes):
        gs = set(genes_all[k:k + a.chunk_genes])
        qs = sel.loc[sel["gene"].isin(gs), "variant_id"].tolist()
        log(f"chunk {k // a.chunk_genes + 1}: {len(gs)} genes, {len(qs):,} variants")
        res, ev, tr, clog = pipeline.run(qs, a.kb, kb=kb, log=pipeline.Log(quiet=True) if a.quiet else None, trusted_ids=True, **kw)
        parts_res.append(res)
        parts_ev.append(ev if a.all_evidence else ev[ev["applied"]])
        if a.trace:
            import json
            with open(os.path.join(a.out, "trace.jsonl"), "a") as f:
                for t in tr:
                    f.write(json.dumps(t, default=pipeline._jsonable) + "\n")
    res = pd.concat(parts_res, ignore_index=True)
    ev = pd.concat(parts_ev, ignore_index=True)
    res.to_csv(os.path.join(a.out, "results.tsv.gz"), sep="\t", index=False)
    if a.all_evidence:
        ev.to_csv(os.path.join(a.out, "evidence_all_long.tsv.gz"), sep="\t", index=False)
        ev = ev[ev["applied"]]
    ev.to_csv(os.path.join(a.out, "evidence_applied_long.tsv.gz"), sep="\t", index=False)
    summ = res.groupby(["consequence", "class"], dropna=False).size().unstack(fill_value=0)
    summ.to_csv(os.path.join(a.out, "class_by_consequence.tsv"), sep="\t")
    log(f"done: {len(res):,} variants -> {a.out}")
    print(summ.to_string())


if __name__ == "__main__":
    main()
