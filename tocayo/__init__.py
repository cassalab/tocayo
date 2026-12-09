"""tocayo: end-to-end ACMG/AMP evidence pipeline built on ClinVar and Ensembl.

Modules
-------
clinvar_kb   Build a parsed, columnar ClinVar knowledge base from variant_summary.txt.gz.
rest         Small Ensembl REST client with retries, rate limiting and a SQLite cache.
genes        Gene models (canonical/MANE transcript, exons, CDS, protein sequence) from Ensembl.
annotate     Per-variant annotation (consequence, REVEL, SpliceAI, CADD, gnomAD, LOFTEE) from
             Ensembl VEP (REST service, or JSON written by a local VEP install).
inputs       Parse user input: genomic names, VCF, HGVS, rsIDs, ClinVar IDs.
evidence     Rule profiles that turn the above into evidence codes and points.
pipeline     Orchestration and the per-variant trace.
"""
__version__ = "2.0.0"
