# Tocayo

Tocayo finds ACMG/AMP evidence for sequence variants from what is already known about their neighbours in ClinVar: the same amino acid change (PS1), another missense change at the same residue (PM5), and loss-of-function variants in genes where loss of function causes disease (PVS1). The original pipeline (Bhat et al., *Genetics in Medicine* 2023, [PMC10223563](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10223563/)) produced annual lists of ClinVar VUS with this evidence.

**Version 2** turns tocayo into an end-to-end, single-command pipeline:

- takes one variant or a batch (genomic coordinates, VCF, HGVS, rsID or ClinVar ID),
- looks up each variant in ClinVar and annotates it with Ensembl VEP (MANE Select transcript, REVEL, SpliceAI, CADD, LOFTEE, gnomAD v4),
- builds the gene model from Ensembl (exons, CDS and cDNA sequence, isoforms) to predict NMD, exon skipping, start-codon rescue,
  read-through into the 3' UTR (frameshift and stop-lost extensions, non-stop decay) and in-frame indel and repeat geometry,
- applies the ACMG/AMP criteria with the published ClinGen Sequence Variant Interpretation (SVI) refinements,
- adds Bayesian points (Tavtigian et al.) and reports a provisional class,
- and writes a step-by-step trace for every variant, so each decision can be checked.

It is built to run on all of ClinVar: neighbour lookups are table joins, gene models are fetched once per gene, and every Ensembl response is cached.

> **What the output is, and is not.** Tocayo automates the criteria that can be read from sequence context, population data, in silico predictors and ClinVar. It does not see case data (segregation, de novo status, case-control counts, phenotype) or functional assays unless you supply them (see [Adding your own evidence](#adding-your-own-evidence)). The class it reports is the class supported by the automated evidence alone. It is a research and triage tool, not a clinical classification.

The original scripts are kept unchanged in `general/`, `clinvar_only/` and `dbnsfp_catalog/` (see [Original pipeline](#original-pipeline-v1)).

---

## Contents

- [Install](#install)
- [Quick start](#quick-start)
- [What happens to each variant](#what-happens-to-each-variant)
- [Criteria implemented](#criteria-implemented)
- [Worked examples](#worked-examples)
- [Outputs](#outputs)
- [Running on all of ClinVar](#running-on-all-of-clinvar)
- [Parameters](#parameters)
- [Adding your own evidence](#adding-your-own-evidence)
- [Rule profiles](#rule-profiles)
- [Limitations](#limitations)
- [What changed from version 1](#what-changed-from-version-1)
- [Original pipeline (v1)](#original-pipeline-v1)

---

## Install

Python 3.9 or later.

```bash
pip install -e .
```

or, without installing, `pip install -r requirements.txt` and run `python -m tocayo ...` from the repository folder. The only dependencies are pandas, numpy and pyarrow. Network access to `rest.ensembl.org` is needed unless you supply your own VEP output (see [Running on all of ClinVar](#running-on-all-of-clinvar)).

## Quick start

1. Download ClinVar's tab-delimited summary (about 450 MB) and build the knowledge base (about 1 minute, 4.6 million GRCh38 variants):

```bash
curl -O https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz
```

```bash
python -m tocayo build-kb variant_summary.txt.gz kb/clinvar_kb.parquet
```

2. Optional but recommended: ClinGen's dosage curations, used to decide whether loss of function is a disease mechanism for a gene (PVS1):

```bash
curl -o kb/ClinGen_gene_curation_list_GRCh38.tsv https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv
```

3. Optional, for large batches: build every gene model at once from Ensembl's GTF and CDS files (about 180 MB, 30 seconds). Without this step gene models are fetched from the Ensembl REST service as needed, which is fine for a few hundred genes:

```bash
curl -O https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz
```

```bash
curl -O https://ftp.ensembl.org/pub/release-116/fasta/homo_sapiens/cds/Homo_sapiens.GRCh38.cds.all.fa.gz
```

```bash
python -m tocayo build-genes Homo_sapiens.GRCh38.116.gtf.gz Homo_sapiens.GRCh38.cds.all.fa.gz
```

The models are identical to the REST ones (checked on 185 genes: exons, CDS coordinates and sequence, protein length, isoforms).
The full transcript sequence (cDNA, for reading a frameshifted or stop-lost frame into the 3' UTR) comes from the cDNA FASTA
(`--cdna-fasta Homo_sapiens.GRCh38.cdna.all.fa.gz`) or, for models already in the cache, from Ensembl `/sequence/id`
(about one transcript per second per worker):

```bash
python -m tocayo backfill-cdna --cache-dir tocayo_cache [--genes genes.txt]
```

A cDNA is used only if its length equals the summed exon lengths and it holds the CDS at the annotated position.

4. Classify variants:

```bash
python -m tocayo classify --kb kb/clinvar_kb.parquet --clingen-dosage kb/ClinGen_gene_curation_list_GRCh38.tsv -v 10-87933092-G-C -v NM_007294.4:c.5266dup --print -o out/
```

`--print` shows the full trace in the terminal. For a batch, use `-i variants.vcf` or `-i variants.txt` (one variant per line). The worked examples below come from `examples/worked_examples.txt`.

Ensembl responses are cached in `tocayo_cache/` (or `--cache-dir`), so a repeated run is fast and puts no load on Ensembl.

## What happens to each variant

Each run prints its steps with timings, and the same steps appear in each variant's report:

| Step | What it does | Source |
|---|---|---|
| 1. ClinVar knowledge base | Loads the parsed ClinVar table (one row per GRCh38 allele: classification, review stars, HGVS, consequence class, protein position, amino acids) | `build-kb` from `variant_summary.txt.gz` |
| 2. Resolve input | Genomic forms are parsed directly. HGVS names are matched to ClinVar's own names first, then sent to Ensembl Variant Recoder, as are rsIDs. ClinVar VCV IDs are looked up in the knowledge base. Indels are left-aligned against GRCh38 so they match ClinVar's alleles | Ensembl `/variant_recoder`, `/sequence/region` |
| 3. Annotate | Consequence on the MANE Select transcript (else Ensembl canonical), HGVS, REVEL, AlphaMissense, SpliceAI (masked, highest delta score over the gene's transcripts), CADD, LOFTEE, gnomAD v4 exome and genome frequencies and the group maximum over non-bottlenecked groups | Ensembl VEP REST, release 116, or your own VEP output |
| 4. Gene model | Canonical (MANE Select) transcript exons, CDS and cDNA sequence (3' UTR) and protein, and the coding exons of every protein-coding isoform | Ensembl `/lookup/symbol` and `/sequence/id`, or the release 116 GTF and CDS (and cDNA) FASTA (`build-genes`) |
| 5. Geometry and neighbours | Exon number, CDS and protein position, NMD prediction (stop codon 50 or more nt before the last exon junction), consequence of skipping an exon at a disrupted splice site (in or out of frame, position of the new stop codon, NMD), next in-frame Met for start loss, share of isoforms containing the position. Frameshifts and stop-lost variants are read on into the 3' UTR (new stop codon, codons added, non-stop decay when no stop codon is met); in-frame indels get the residues changed, the length change, whether they lie in one coding exon, and the repeat unit and copy number of a simple sequence repeat at the site. Then the classified ClinVar variants at the same residue, in the same exon and at the same splice site, other stop-lost variants in the gene and in-frame indels at overlapping or adjacent residues, plus per-gene LoF statistics | computed locally |
| 6. Evidence | Each criterion is evaluated and recorded as applied or not, with points and a one-line reason. Points are summed into a class | rule profile (default `acmg_svi`) |

## Criteria implemented

Default profile `acmg_svi`. Points follow Tavtigian et al. 2018 and 2020: Supporting 1, Moderate 2, Strong 4, Very strong 8, negative for benign. Classes: Pathogenic at 10 or more, Likely pathogenic 6 to 9, VUS 0 to 5, Likely benign -1 to -6, Benign at -7 or less. BA1 is stand-alone.

| Code | Rule as implemented | Reference |
|---|---|---|
| **PVS1** | Only if loss of function is a disease mechanism for the gene: ClinGen haploinsufficiency score 3 or 30 (established), or ClinGen score 2, or the original tocayo rule: more than half of the gene's classified nonsense, frameshift and canonical splice variants in ClinVar are P/LP, with at least 3 P/LP (likely). Then the Abou Tayoun decision tree: **nonsense/frameshift** with NMD predicted gives PVS1 (Strong if fewer than half of protein-coding isoforms contain the position). Without NMD: PVS1_Strong if the truncated region contains at least 2 P/LP (one star or more) missense or in-frame variants (critical-region proxy) or more than 10% of the protein is removed, else PVS1_Moderate. For frameshifts the new stop position comes from VEP (`fsTer`). **Canonical splice (±1, ±2)**: a variant counts if any changed base overlaps the site (so multi-base deletions are caught). Skipping of the disrupted exon is modelled on the CDS sequence; out of frame with NMD gives PVS1, and so does an in-frame skip that creates a stop codon at the new junction with NMD. Otherwise the same Strong/Moderate rules apply. Skipping an exon that holds the start codon is scored with the start-loss rules. **Start loss**: PVS1_Moderate if P/LP variants lie between codon 2 and the next in-frame Met, else PVS1_Supporting | Abou Tayoun et al. 2018 (PMID 30192042); ClinGen dosage curation |
| **PS1** | Another nucleotide change giving the same amino acid change is Pathogenic (PS1) or Likely pathogenic / P/LP (PS1_Moderate) in ClinVar, with at least one review star, and the partner's SpliceAI is below 0.2 (its pathogenicity is not explained by splicing) | Richards et al. 2015; Walker et al. 2023 (PMID 37352859); tocayo |
| **PM5** | A different missense change at the same residue is Pathogenic (PM5) or Likely pathogenic (PM5_Supporting), at least one star, partner SpliceAI below 0.2. Not applied if a B/LB missense exists at the same residue (tocayo rule) or if PS1 is already applied. Nonsense partners are not used | Richards et al. 2015; tocayo |
| **PM2_Supporting** | Absent from gnomAD exomes and genomes (threshold adjustable) | ClinGen SVI PM2 recommendation (2020) |
| **BA1** | gnomAD group-maximum allele frequency above 5% | Ghosh et al. 2018 |
| **BS1** | Group-maximum frequency above a gene-specific threshold, if one is given in `--gene-config` (no default, because a universal threshold would be wrong for most genes) | Whiffin et al. 2017 (PMID 28518168) |
| **PP3 / BP4 (missense)** | REVEL at or above 0.644 / 0.773 / 0.932 gives PP3 Supporting / Moderate / Strong. BP4 Supporting / Moderate / Strong at or below 0.290 / 0.183 / 0.016, and only if SpliceAI is at or below 0.1. If REVEL is not pathogenic but SpliceAI is 0.2 or more, PP3 (Supporting) for a splice effect. REVEL and SpliceAI are not added together | Pejaver et al. 2022 (PMID 36413997); Walker et al. 2023 |
| **PP3 / BP4 / BP7 (other)** | Synonymous and intronic variants: SpliceAI 0.2 or more gives PP3; 0.1 or less gives BP7 for synonymous and deep intronic (+7 or beyond, -21 or beyond) variants and BP4 otherwise. Conservation is not checked | Walker et al. 2023 |
| **PM4** | In-frame indel or stop loss, when PVS1 does not apply (repeat regions are not checked) | Richards et al. 2015 |
| Not automated | PS2, PS3, PS4, PM1, PM3, PM6, PP1, PP2, PP4, BS2, BS3, BS4, BP1, BP2, BP3, BP5 need case-level, functional or gene-specific data. Supply them with `--extra-evidence` | |

AlphaMissense and CADD are reported for reference and are not scored. Following ClinGen's advice, one calibrated predictor (REVEL) is chosen in advance.

## Worked examples

Ten inputs from `examples/worked_examples.txt`, chosen to show each kind of evidence. Outputs are in `examples/output/` (`report.md` has the full trace of every variant). ClinVar release of 2026-11-30, Ensembl release 116.

```bash
python -m tocayo classify --kb kb/clinvar_kb.parquet --clingen-dosage kb/ClinGen_gene_curation_list_GRCh38.tsv -i examples/worked_examples.txt -o examples/output
```

| Input | Gene, protein change | ClinVar now | Codes | Points | Automated class |
|---|---|---|---|---|---|
| `10-87933092-G-C` | PTEN p.Trp111Cys | VUS, 1 star | PM2_Supporting, PS1_Moderate, PP3_Moderate | 5 | VUS |
| `14-23419994-G-T` | MYH7 p.Arg1193Ser | Conflicting | PM5_Supporting, PP3_Moderate | 3 | VUS |
| `13-32336498-G-T` | BRCA2 p.Gly715Ter | VUS, 0 stars | PM2_Supporting, PVS1 | 9 | Likely pathogenic |
| `17-7675238-T-G` | TP53 c.376-2A>C | VUS, 0 stars | PVS1 | 8 | Likely pathogenic |
| `NM_007294.4:c.5266dup` | BRCA1 p.Gln1756ProfsTer74 | Pathogenic, expert panel | PVS1_Strong | 4 | VUS |
| `2-47403192-A-G` | MSH2 p.Met1? | VUS, expert panel | PVS1_Moderate | 2 | VUS |
| `19-11102727-AGTTCTGGAG-A` | LDLR p.Phe86_Arg88del | VUS | PM2_Supporting, PM4 | 3 | VUS |
| `19-11100245-C-T` | LDLR p.Asn30= | Conflicting | BP7 | -1 | Likely benign |
| `rs1799966` | BRCA1 p.Ser1613Gly (and two unobserved alleles) | Benign | BA1 | | Benign |
| `VCV000037584` | BRCA1 c.4357+1G>A | Pathogenic, expert panel | PVS1 | 8 | Likely pathogenic |

How to read them:

**PS1, PTEN p.Trp111Cys.** Another nucleotide change at this codon, also giving p.Trp111Cys, is classified P/LP with two stars, and its SpliceAI score (0.01) shows it does not act through splicing. Because the partner is "Pathogenic/Likely pathogenic" and not "Pathogenic", PS1 is applied at Moderate. PM5 is not stacked on PS1 even though p.Trp111Arg is Pathogenic with three stars. REVEL 0.923 gives PP3_Moderate. Total 5 points, one short of Likely pathogenic. Excerpt of the trace:

```
**4. Classified ClinVar neighbours**
- same amino acid change (1): p.Trp111Cys PLP/2*/SAI 0.01
- other missense at this residue (1): p.Trp111Arg P/3*/SAI 0.00

| PM2_Supporting | yes | 1 | absent from gnomAD exomes and genomes (coverage not checked) |
| PS1_Moderate   | yes | 2 | same amino acid change as Likely pathogenic p.Trp111Cys [PLP, 2*, VCV3669092, SpliceAI 0.01] |
| PM5            | no  |   | not combined with PS1 at the same residue |
| PP3_Moderate   | yes | 2 | REVEL 0.923 >= 0.773 |
```

**PM5, MYH7 p.Arg1193Ser.** Three other missense changes at Arg1193 are Likely pathogenic (one with three stars). None is Pathogenic, so PM5 is applied at Supporting. LoF is not considered for MYH7 missense.

**PVS1 for a nonsense variant, BRCA2 p.Gly715Ter.** The stop codon is in exon 11 of 27, far upstream of the last exon junction, so NMD is predicted. BRCA2 has ClinGen haploinsufficiency score 3. PVS1 plus PM2_Supporting gives 9 points, Likely pathogenic. ClinVar has one zero-star VUS submission.

**PVS1 for a canonical splice variant, TP53 c.376-2A>C.** The variant disrupts the acceptor of exon 5. Skipping exon 5 removes 184 coding bases (not a multiple of 3). Translating the skipped CDS puts the new stop at c.553, upstream of the last junction, so NMD is predicted and PVS1 applies. SpliceAI (1.00) agrees.

**A frameshift without NMD, BRCA1 c.5266dup.** The HGVS input matched ClinVar's name and was resolved to `17-43057062-T-TG`. VEP gives p.Gln1756ProfsTer74, so the new stop is at codon 1829, in the last exon: NMD is not predicted. The removed region (the C-terminal BRCT domain) holds 32 P/LP missense or in-frame variants, so PVS1_Strong applies. The variant is common enough in gnomAD (founder allele) that PM2 does not apply. Expert panels classify it Pathogenic using case-control and segregation data that this pipeline does not see. This is the expected pattern: the automated evidence is a floor, not a ceiling.

**Start loss, MSH2 c.1A>G.** The next in-frame Met is codon 26, and 26 P/LP variants lie between codons 2 and 25, so an alternative start would not rescue function: PVS1_Moderate.

**In-frame deletion, LDLR c.257_265del.** PM4 (in-frame deletion) and PM2_Supporting.

**Synonymous, LDLR c.90C>T.** SpliceAI 0.00 gives BP7. Apart from frequency-based codes, this is the only benign evidence the automated rules can give a synonymous variant.

**rsID input, rs1799966.** Ensembl reports three alternate alleles at this position, and each is evaluated. The common one (p.Ser1613Gly, group-maximum frequency above 5%) meets BA1. The other two are not seen in gnomAD or only very rarely, and are listed so that nothing is silently dropped.

**ClinVar ID input, VCV000037584** (BRCA1 c.4357+1G>A): resolved through the knowledge base; out-of-frame skipping of exon 12 with NMD gives PVS1.

## Outputs

`classify` writes to the output folder:

| File | Content |
|---|---|
| `results.tsv` | One row per variant: identifiers, transcript, HGVS, consequence, ClinVar class and stars, REVEL, AlphaMissense, SpliceAI, CADD, gnomAD frequency, LOFTEE, exon, NMD, applied codes, points, class |
| `evidence_long.tsv` | One row per variant and criterion considered: applied or not, points, reason |
| `trace.jsonl` | Everything the rules saw for each variant, including the ClinVar neighbours with their IDs, classifications and stars |
| `report.md` | The readable trace (written for up to 200 variants) |
| `run_summary.json` | Step timings and class counts |

`clinvar` (bulk mode) writes `results.tsv.gz`, `evidence_applied_long.tsv.gz` and `class_by_consequence.tsv`, and `trace.jsonl` only with `--trace`.

## Running on all of ClinVar

```bash
python -m tocayo clinvar --kb kb/clinvar_kb.parquet --clingen-dosage kb/ClinGen_gene_curation_list_GRCh38.tsv --gene-models cache --classes all --consequences all -o out_clinvar/
```

Run `build-genes` first (Quick start, step 3) so that no gene model has to be fetched over the network.

`--classes` takes the knowledge base's codes (`P,LP,PLP,VUS,CONF,NP,B,LB,BLB,NONE,other`), `--genes` restricts to a gene list, and `--limit` takes the first N variants for testing. Variants are processed in chunks of 2,000 genes.

Measured on a laptop (ClinVar 2026-11-30):

| Step | Time |
|---|---|
| Build the knowledge base (4.6 million GRCh38 variants) | about 50 s |
| Evidence for 47,224 variants in 12 genes, gene models cached | about 2 s |
| Gene models: `build-genes` from the GTF (all 77,118 genes) | about 30 s |
| Gene models through the REST service | about 20 genes per minute |
| VEP annotation through the REST service (1,000 random ClinVar VUS, 2 parallel requests) | 380 s, about 2.6 variants per second |
| Evidence for those 1,000 variants once annotated (857 genes, 1.08 million ClinVar neighbours scanned) | about 20 s, most of it annotating 17 PS1/PM5 partner variants |
| Whole ClinVar (4,623,390 variants in 20,117 genes) with cached gene models, no VEP annotation | 423 s (7 min), peak memory about 9 GB resident |

In that whole-ClinVar run only about 1,200 variants had cached VEP annotation, so the evidence is the ClinVar and gene-model part: PVS1 (25,765 canonical splice, 112,672 frameshift and 66,155 nonsense variants reach Likely pathogenic on PVS1 alone), PS1, PM5 and PM4. Without gnomAD, REVEL and SpliceAI there is no PM2, BA1, PP3, BP4 or BP7, so almost everything else stays VUS. Import a local VEP run first for full evidence.

The evidence engine is not the bottleneck. Per-variant annotation is: the public VEP service handles a few variants per second, which is fine for a batch of thousands but would take days for 4.6 million variants and would be unfair use of a shared server. For whole-ClinVar runs, annotate once with a local VEP install and import its output:

```bash
vep --input_file clinvar.vcf --format vcf --json --output_file clinvar_vep.json --assembly GRCh38 --cache --offline --fork 8 \
  --mane --canonical --numbers --hgvs --af_gnomade --af_gnomadg --check_existing \
  --plugin REVEL,file=revel_grch38.tsv.gz --plugin AlphaMissense,file=AlphaMissense_hg38.tsv.gz \
  --plugin SpliceAI,snv=spliceai_scores.masked.snv.hg38.vcf.gz,indel=spliceai_scores.masked.indel.hg38.vcf.gz \
  --plugin CADD,snv=whole_genome_SNVs.tsv.gz,indels=gnomad.genomes.r4.0.indel.tsv.gz --plugin LoF,loftee_path=/path/to/loftee
```

```bash
python -m tocayo import-vep-json clinvar_vep.json
```

```bash
python -m tocayo clinvar --kb kb/clinvar_kb.parquet --annotation cache --classes all --consequences all -o out_clinvar/
```

The JSON from a local VEP has the same structure as the REST service's, so one parser serves both. `--annotation cache` uses only cached or imported annotations; `--annotation none` runs the ClinVar and gene-model evidence alone (PVS1, PS1, PM5 without the splicing check), which already covers what the original tocayo lists contained.

## Parameters

Change any rule parameter with `--param key=value` (values are JSON, so lists work). The defaults are in `tocayo/evidence/acmg_svi.py` under `DEFAULTS`:

| Parameter | Default | Meaning |
|---|---|---|
| `neighbour_min_stars` | 1 | ClinVar review stars a P/LP partner needs for PS1/PM5 |
| `neighbour_max_spliceai` | 0.2 | partners at or above this SpliceAI score are not used for PS1/PM5 |
| `pm5_block_if_blb_at_residue` | true | no PM5 if a B/LB missense exists at the residue |
| `pm5_with_ps1` | false | allow PM5 together with PS1 |
| `revel_pp3`, `revel_bp4` | Pejaver 2022 | thresholds and strengths |
| `spliceai_pp3`, `spliceai_bp4` | 0.2, 0.1 | Walker 2023 |
| `ba1_af`, `bs1_af`, `pm2_max_af` | 0.05, none, 0 | population thresholds |
| `pvs1_mechanism_levels` | established, likely | LoF-mechanism levels that allow PVS1 |
| `pvs1_min_plp_for_clinvar_rule` | 3 | P/LP LoF variants the ClinVar gene rule needs |
| `pvs1_min_isoform_frac` | 0.5 | below this share of isoforms, PVS1 is reduced one level |
| `pvs1_critical_region_min_plp` | 2 | P/LP missense/in-frame variants that mark a truncated region as critical |
| `pvs1_removed_fraction_strong` | 0.10 | removed protein share above which PVS1_Strong applies |

Per-gene settings go in a TSV given with `--gene-config`: header `gene`, then `bs1_af` (BS1 threshold) and/or `lof_mechanism` (`established`, `likely`, `suspected` or `uncertain`; overrides the ClinGen/ClinVar rule for PVS1).

## Adding your own evidence

Functional assay results, case data and VCEP-specific criteria can be added with a TSV (`variant_id`, `code`, `points`, `reason`):

```
17-43057062-T-C	PS3_Moderate	2	MAVE score -3.1, calibrated OddsPath 5.2
17-43057062-T-C	PP1	1	co-segregation in 2 families
```

```bash
python -m tocayo classify --kb kb/clinvar_kb.parquet -i variants.txt --extra-evidence my_evidence.tsv -o out/
```

They are added to the points and listed with the automated codes.

## Rule profiles

Rules live in profiles (`tocayo/evidence/`). A profile is a Python file with `DEFAULTS`, `evaluate(row, cfg, ctx)` and `combine(evidence, cfg)`. All profiles see the same context (annotation, gene model, ClinVar neighbours with stars), so a new rule set needs no change to the rest of the pipeline. Load one with `--profile path/to/profile.py`. A profile for the ClinGen Sequence Variant Classification (SVC) v4.0 standard will be added once it is published.

## Limitations

- **Population frequency.** The Ensembl service reports allele frequencies, not the filtering allele frequency (FAF) or allele numbers. The group maximum over African, Admixed American, East Asian, non-Finnish European and South Asian groups is used in place of the FAF. Absence from gnomAD is not checked against coverage.
- **NMD and exon skipping** use the canonical (MANE Select) transcript and the 50-nucleotide rule. The splice model assumes skipping of the disrupted exon; cryptic splice sites are not modelled.
- **Exon relevance** is approximated by the share of Ensembl protein-coding isoforms whose CDS contains the position. It does not use expression (pext, GTEx). Below 50%, PVS1 is reduced one level. This is milder than Abou Tayoun et al., where an exon absent from biologically relevant transcripts makes PVS1 not applicable, because isoform share is a weak proxy for relevance.
- **Critical regions** are approximated by counts of P/LP missense and in-frame variants in ClinVar.
- **LoF mechanism** comes from ClinGen dosage scores or ClinVar's LoF P/LP share, not from gene-disease curation of each disease.
- **ClinVar classifications are taken at face value**, filtered only by review stars. A neighbour may itself have been classified using the variant being evaluated; check the cited VCV records for important decisions.
- **rsIDs** expand to every allele Ensembl knows at the position, including alleles never observed.
- **Gene models from the GTF.** For 191 of 20,492 coding genes the CDS sequence length in the Ensembl CDS FASTA does not match the annotated CDS coordinates. Their geometry is still computed from coordinates, but translation-based steps (exon skipping, next Met) may be wrong for them.
- **Protein positions** are on the canonical transcript. ClinVar variants outside its CDS are not used as PS1/PM5 neighbours (their HGVS numbering may refer to another transcript), except in genes with no gene model.
- **Indel normalisation** uses 200 nt of flanking reference. An indel in a longer repeat is kept as given and flagged in the notes.
- One disease per gene is assumed.

## What changed from version 1

| Version 1 | Version 2 |
|---|---|
| About 40 scripts run in order, with hard-coded paths, a job scheduler and a local VEP install | One package and one command |
| Lists of ClinVar VUS with PS1, PM5 or PVS1 evidence | Any variant set; all automatable ACMG/AMP criteria with SVI refinements; points and class; per-variant trace |
| ClinVar SNVs only | SNVs and indels; HGVS, rsID, ClinVar ID and VCF input |
| PVS1: LOFTEE high-confidence variant in a gene where more than half of LoF variants are P/LP | Abou Tayoun decision tree: NMD from the gene model, exon skipping, start-codon rescue, critical-region and truncation-size downgrades; LoF mechanism from ClinGen dosage or the original ClinVar rule; LOFTEE reported |
| PS1/PM5 strength fixed | P versus LP partners distinguished; SpliceAI check on partners (Walker 2023); review-star filter |
| Filters for allele frequency, SpliceAI, CADD, review stars applied in the paper's supplement | Frequency and in silico evidence scored as BA1/BS1/PM2_Supporting/PP3/BP4/BP7 with calibrated thresholds |
| Pair matching by row-by-row loops (days on today's ClinVar) | Table joins (seconds) |
| ClinVar's renamed terms ("Conflicting classifications", "no classification provided") silently dropped | Recognised |

## Original pipeline (v1)

The scripts in `general/`, `clinvar_only/` and `dbnsfp_catalog/` are kept as they were. They need ClinVar's `variant_summary.txt`, the dbNSFP subset (`dbnsfp_subset.sqlite`, https://figshare.com/s/daadeb328a109f1f5f65), and a local Ensembl VEP with the CADD and LOFTEE plugins, and are run in numbered order after replacing the file paths. Pre-computed lists from the paper (ClinVar 2021-12-19, dbNSFP v4.2a):

- Excel: https://figshare.com/s/a8ed691e7985afdbb0a1
- CSV: https://figshare.com/s/b29d7d45d62bff0b3bc9

## Citation

Bhat et al. Genetics in Medicine 2023. PMC10223563.
