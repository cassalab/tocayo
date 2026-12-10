# tocayo report (acmg_svi)

## 10-87933092-G-C  ->  10-87933092-G-C (GRCh38)

**1. Variant**
- Gene PTEN, transcript ENST00000371953 (MANE Select NM_000314.8)
- c.333G>C p.Trp111Cys : missense
- ClinVar VCV581617: Uncertain significance (1 stars, criteria provided, single submitter)

**2. Annotation (Ensembl VEP)**
- REVEL 0.923; AlphaMissense 1 (reference only, not scored); SpliceAI max 0; CADD 34
- gnomAD exomes AF n/a, genomes AF n/a, group max AF n/a (absent)

**3. Gene model (canonical transcript)**
- exon 5/9; protein length 403; position in 100% of protein-coding isoforms

**4. Classified ClinVar neighbours**
- same amino acid change (1): p.Trp111Cys PLP/2*/SAI 0.01
- other missense at this residue (1): p.Trp111Arg P/3*/SAI 0.00

**5. Evidence**

| code | applied | points | reason |
|---|---|---|---|
| BS1 | no |  | no gene-specific BS1 threshold configured |
| PM2_Supporting | yes | 1 | absent from gnomAD exomes and genomes (coverage not checked) |
| PS1_Moderate | yes | 2 | same amino acid change as Likely pathogenic p.Trp111Cys [PLP, 2*, VCV3669092, SpliceAI 0.01] |
| PM5 | no |  | not combined with PS1 at the same residue |
| PP3_Moderate | yes | 2 | REVEL 0.923 >= 0.773 |

**Result: Uncertain significance** (5 points; codes PM2_Supporting,PS1_Moderate,PP3_Moderate)

## 14-23419994-G-T  ->  14-23419994-G-T (GRCh38)

**1. Variant**
- Gene MYH7, transcript ENST00000355349 (MANE Select NM_000257.4)
- c.3577C>A p.Arg1193Ser : missense, dbSNP rs886039090
- ClinVar VCV264233: Conflicting classifications of pathogenicity (1 stars, criteria provided, conflicting classifications)

**2. Annotation (Ensembl VEP)**
- REVEL 0.839; AlphaMissense 0.979 (reference only, not scored); SpliceAI max 0; CADD 29.2
- gnomAD exomes AF 6.91e-07, genomes AF n/a, group max AF 9.07e-07

**3. Gene model (canonical transcript)**
- exon 27/40; protein length 1935; position in 95% of protein-coding isoforms

**4. Classified ClinVar neighbours**
- other missense at this residue (3): p.Arg1193Leu LP/1*/SAI 0.00, p.Arg1193His LP/3*/SAI 0.00, p.Arg1193Gly LP/1*/SAI 0.00

**5. Evidence**

| code | applied | points | reason |
|---|---|---|---|
| BS1 | no |  | no gene-specific BS1 threshold configured |
| PM2_Supporting | no |  | present in gnomAD (group-max AF 9.07e-07) |
| PS1 | no |  | no P/LP variant with the same amino acid change |
| PM5_Supporting | yes | 1 | different missense at the same residue is Likely pathogenic: p.Arg1193Leu [LP, 1*, VCV4801928, SpliceAI 0.00]; p.Arg1193His [LP, 3*, VCV42965, SpliceAI 0.00]; p.Arg1193Gly [LP, 1*, VCV2177351, SpliceAI 0.00] |
| PP3_Moderate | yes | 2 | REVEL 0.839 >= 0.773 |

**Result: Uncertain significance** (3 points; codes PM5_Supporting,PP3_Moderate)

## 13-32336498-G-T  ->  13-32336498-G-T (GRCh38)

**1. Variant**
- Gene BRCA2, transcript ENST00000380152 (MANE Select NM_000059.4)
- c.2143G>T p.Gly715Ter : nonsense
- ClinVar VCV1697218: Uncertain significance (0 stars, no assertion criteria provided)

**2. Annotation (Ensembl VEP)**
- REVEL n/a; AlphaMissense n/a (reference only, not scored); SpliceAI max 0; CADD 23.8
- gnomAD exomes AF n/a, genomes AF n/a, group max AF n/a (absent)
- LOFTEE HC

**3. Gene model (canonical transcript)**
- exon 11/27; protein length 3418; position in 100% of protein-coding isoforms
- premature stop at p.715; NMD predicted: True; protein removed 79%; P/LP (>=1*) missense/in-frame downstream: 352

**4. Classified ClinVar neighbours**
- truncating variants in this exon (2522): p.Leu638fs P/1*, p.Leu638Ter P/3*, p.Ser641fs PLP/2*, p.Ser642fs P/3*, p.Ser642fs P/3*, p.Ser642fs P/1*, p.Val643fs P/1*, p.Arg645fs P/3* ...

**5. Evidence**

| code | applied | points | reason |
|---|---|---|---|
| BS1 | no |  | no gene-specific BS1 threshold configured |
| PM2_Supporting | yes | 1 | absent from gnomAD exomes and genomes (coverage not checked) |
| PVS1 | yes | 8 | PTC at p.715; NMD predicted (>= 50 nt before the last exon junction); exon in 100% of Ensembl protein-coding isoforms; LoF mechanism established (ClinGen haploinsufficiency score 3) |
| PP3 | no |  | not used with PVS1-type variants |

**Result: Likely pathogenic** (9 points; codes PM2_Supporting,PVS1)

## 17-7675238-T-G  ->  17-7675238-T-G (GRCh38)

**1. Variant**
- Gene TP53, transcript ENST00000269305 (MANE Select NM_000546.6)
- c.376-2A>C  : canonical_splice, dbSNP rs786202799
- ClinVar VCV1298328: Uncertain significance (0 stars, no assertion criteria provided)

**2. Annotation (Ensembl VEP)**
- REVEL n/a; AlphaMissense n/a (reference only, not scored); SpliceAI max 1; CADD 34
- gnomAD exomes AF 6.84e-07, genomes AF n/a, group max AF 1.16e-05
- LOFTEE HC

**3. Gene model (canonical transcript)**
- acceptor site of exon 5/11; protein length 393; position in 76% of protein-coding isoforms
- skipping exon 5: out_of_frame, new PTC at c.553, NMD True, 184 coding bases

**4. Classified ClinVar neighbours**
- variants at this splice site (6): c.376-1G>T P/2*/SAI 1.00, c.376-1G>C P/1*/SAI 1.00, c.376-1G>A PLP/2*/SAI 1.00, c.376-2del LP/1*/SAI 1.00, c.376-2A>T PLP/2*/SAI 1.00, c.376-2A>G PLP/2*/SAI 1.00

**5. Evidence**

| code | applied | points | reason |
|---|---|---|---|
| BS1 | no |  | no gene-specific BS1 threshold configured |
| PM2_Supporting | no |  | present in gnomAD (group-max AF 1.16e-05) |
| PVS1 | yes | 8 | acceptor of exon 5/11; exon skipping is out of frame, new PTC at c.553 predicted to trigger NMD; SpliceAI 1.00; exon in 76% of Ensembl protein-coding isoforms; LoF mechanism established (ClinGen haploinsufficiency score 3) |
| PP3 | no |  | not used with PVS1-type variants |

**Result: Likely pathogenic** (8 points; codes PVS1)

## NM_007294.4:c.5266dup  ->  17-43057062-T-TG (GRCh38)

**1. Variant**
- Gene BRCA1, transcript ENST00000357654 (MANE Select NM_007294.4)
- c.5266dup p.Gln1756ProfsTer74 : frameshift, dbSNP rs80357906
- ClinVar VCV17677: Pathogenic (3 stars, reviewed by expert panel)

**2. Annotation (Ensembl VEP)**
- REVEL n/a; AlphaMissense n/a (reference only, not scored); SpliceAI max 0; CADD 33
- gnomAD exomes AF 6.91e-05, genomes AF 5.26e-05, group max AF 5.88e-05
- LOFTEE HC

**3. Gene model (canonical transcript)**
- exon 19/23; protein length 1863; position in 93% of protein-coding isoforms
- premature stop at p.1829; NMD predicted: False; protein removed 2%; P/LP (>=1*) missense/in-frame downstream: 32

**4. Classified ClinVar neighbours**
- truncating variants in this exon (63): p.Asp1757fs P/0*, p.Lys1759fs P/3*, p.Asp1757fs P/3*, p.Asp1757fs P/3*, p.Arg1758fs P/1*, p.Asp1757fs P/3*, p.Asp1757fs P/2*, p.Asp1757fs P/3* ...

**5. Evidence**

| code | applied | points | reason |
|---|---|---|---|
| BS1 | no |  | no gene-specific BS1 threshold configured |
| PM2_Supporting | no |  | present in gnomAD (group-max AF 5.88e-05) |
| PVS1_Strong | yes | 4 | PTC at p.1829 (from VEP fsTer); NMD not predicted; truncated region holds 32 P/LP (>=1*) missense/in-frame variants (critical region proxy); exon in 93% of Ensembl protein-coding isoforms; LoF mechanism established (ClinGen haploinsufficiency score 3) |
| PP3 | no |  | not used with PVS1-type variants |

**Result: Uncertain significance** (4 points; codes PVS1_Strong)

## 2-47403192-A-G  ->  2-47403192-A-G (GRCh38)

**1. Variant**
- Gene MSH2, transcript ENST00000233146 (MANE Select NM_000251.3)
- c.1A>G p.Met1? : start_lost, dbSNP rs267607911
- ClinVar VCV90833: Uncertain significance (3 stars, reviewed by expert panel)

**2. Annotation (Ensembl VEP)**
- REVEL n/a; AlphaMissense n/a (reference only, not scored); SpliceAI max 0; CADD 22.6
- gnomAD exomes AF 8.32e-06, genomes AF n/a, group max AF 3.61e-05

**3. Gene model (canonical transcript)**
- exon 1/16; protein length 934; position in 96% of protein-coding isoforms
- next in-frame Met at p.26; P/LP (>=1*) variants before it: 26

**4. Classified ClinVar neighbours**
- none

**5. Evidence**

| code | applied | points | reason |
|---|---|---|---|
| BS1 | no |  | no gene-specific BS1 threshold configured |
| PM2_Supporting | no |  | present in gnomAD (group-max AF 3.61e-05) |
| PVS1_Moderate | yes | 2 | start loss; next in-frame Met at p.26; 26 P/LP variant(s) between p.2 and p.26; LoF mechanism established (ClinGen haploinsufficiency score 3) |

**Result: Uncertain significance** (2 points; codes PVS1_Moderate)

## 19-11102727-AGTTCTGGAG-A  ->  19-11102727-AGTTCTGGAG-A (GRCh38)

**1. Variant**
- Gene LDLR, transcript ENST00000558518 (MANE Select NM_000527.5)
- c.257_265del p.Phe86_Arg88del : inframe_indel
- ClinVar VCV251097: Uncertain significance (3 stars, reviewed by expert panel)

**2. Annotation (Ensembl VEP)**
- REVEL n/a; AlphaMissense n/a (reference only, not scored); SpliceAI max n/a; CADD n/a
- gnomAD exomes AF n/a, genomes AF n/a, group max AF n/a (absent)

**3. Gene model (canonical transcript)**
- exon 3/18; protein length 860; position in 93% of protein-coding isoforms

**4. Classified ClinVar neighbours**
- none

**5. Evidence**

| code | applied | points | reason |
|---|---|---|---|
| BS1 | no |  | no gene-specific BS1 threshold configured |
| PM2_Supporting | yes | 1 | absent from gnomAD exomes and genomes (coverage not checked) |
| PM4 | yes | 2 | inframe indel changes protein length (repeat regions not checked; BP3 not evaluated) |

**Result: Uncertain significance** (3 points; codes PM2_Supporting,PM4)

## 19-11100245-C-T  ->  19-11100245-C-T (GRCh38)

**1. Variant**
- Gene LDLR, transcript ENST00000558518 (MANE Select NM_000527.5)
- c.90C>T p.Asn30= : synonymous, dbSNP rs72658855
- ClinVar VCV251012: Conflicting classifications of pathogenicity (1 stars, criteria provided, conflicting classifications)

**2. Annotation (Ensembl VEP)**
- REVEL n/a; AlphaMissense n/a (reference only, not scored); SpliceAI max 0; CADD 4.14
- gnomAD exomes AF 0.000913, genomes AF 0.00893, group max AF 0.033

**3. Gene model (canonical transcript)**
- exon 2/18; protein length 860; position in 96% of protein-coding isoforms

**4. Classified ClinVar neighbours**
- none

**5. Evidence**

| code | applied | points | reason |
|---|---|---|---|
| BS1 | no |  | no gene-specific BS1 threshold configured |
| PM2_Supporting | no |  | present in gnomAD (group-max AF 0.033) |
| BP7 | yes | -1 | synonymous variant, SpliceAI 0.00 <= 0.1 (conservation not checked) |

**Result: Likely benign** (-1 points; codes BP7)

## rs1799966  ->  17-43071077-T-A (GRCh38)

**1. Variant**
- Gene BRCA1, transcript ENST00000357654 (MANE Select NM_007294.4)
- c.4837A>T p.Ser1613Cys : missense, dbSNP rs1799966
- ClinVar VCV37613: Benign/Likely benign (2 stars, criteria provided, multiple submitters, no conflicts)

**2. Annotation (Ensembl VEP)**
- REVEL 0.505; AlphaMissense 0.102 (reference only, not scored); SpliceAI max 0; CADD 16.3
- gnomAD exomes AF 1.44e-05, genomes AF 0.000184, group max AF 0.000677

**3. Gene model (canonical transcript)**
- exon 15/23; protein length 1863; position in 95% of protein-coding isoforms

**4. Classified ClinVar neighbours**
- other missense at this residue (1): p.Ser1613Gly B/3*

**5. Evidence**

| code | applied | points | reason |
|---|---|---|---|
| BS1 | no |  | no gene-specific BS1 threshold configured |
| PM2_Supporting | no |  | present in gnomAD (group-max AF 0.000677) |
| PS1 | no |  | no P/LP variant with the same amino acid change |
| PM5 | no |  | no P/LP missense at this residue |
| PP3/BP4 | no |  | REVEL 0.505 in the indeterminate range; SpliceAI 0.00 |

**Result: Uncertain significance** (0 points; codes none)

## VCV000037584  ->  17-43082403-C-T (GRCh38)

**1. Variant**
- Gene BRCA1, transcript ENST00000357654 (MANE Select NM_007294.4)
- c.4357+1G>A  : canonical_splice, dbSNP rs80358027
- ClinVar VCV37584: Pathogenic (3 stars, reviewed by expert panel)

**2. Annotation (Ensembl VEP)**
- REVEL n/a; AlphaMissense n/a (reference only, not scored); SpliceAI max 0.99; CADD 28.4
- gnomAD exomes AF 6.84e-07, genomes AF 1.31e-05, group max AF 2.99e-05
- LOFTEE HC

**3. Gene model (canonical transcript)**
- donor site of exon 12/23; protein length 1863; position in 93% of protein-coding isoforms
- skipping exon 12: out_of_frame, new PTC at c.4192, NMD True, 172 coding bases

**4. Classified ClinVar neighbours**
- variants at this splice site (6): c.4357+2T>G PLP/2*/SAI 0.99, c.4357+2T>C P/1*/SAI 0.51, c.4357+2T>A P/1*/SAI 0.99, c.4357+1del PLP/2*/SAI 1.00, c.4357+1G>T P/3*/SAI 1.00, c.4357+1G>C PLP/2*/SAI 1.00

**5. Evidence**

| code | applied | points | reason |
|---|---|---|---|
| BS1 | no |  | no gene-specific BS1 threshold configured |
| PM2_Supporting | no |  | present in gnomAD (group-max AF 2.99e-05) |
| PVS1 | yes | 8 | donor of exon 12/23; exon skipping is out of frame, new PTC at c.4192 predicted to trigger NMD; SpliceAI 0.99; exon in 93% of Ensembl protein-coding isoforms; LoF mechanism established (ClinGen haploinsufficiency score 3) |
| PP3 | no |  | not used with PVS1-type variants |

**Result: Likely pathogenic** (8 points; codes PVS1)

## rs1799966  ->  17-43071077-T-C (GRCh38)

**1. Variant**
- Gene BRCA1, transcript ENST00000357654 (MANE Select NM_007294.4)
- c.4837A>G p.Ser1613Gly : missense, dbSNP rs1799966
- ClinVar VCV41827: Benign (3 stars, reviewed by expert panel)

**2. Annotation (Ensembl VEP)**
- REVEL 0.252; AlphaMissense 0.084 (reference only, not scored); SpliceAI max 0; CADD 6.9
- gnomAD exomes AF 0.34, genomes AF 0.318, group max AF 0.499

**3. Gene model (canonical transcript)**
- exon 15/23; protein length 1863; position in 95% of protein-coding isoforms

**4. Classified ClinVar neighbours**
- other missense at this residue (1): p.Ser1613Cys BLB/2*

**5. Evidence**

| code | applied | points | reason |
|---|---|---|---|
| BA1 | yes | -99 | gnomAD group-max AF 0.499 > 0.05 (stand-alone benign) |
| PM2_Supporting | no |  | present in gnomAD (group-max AF 0.499) |
| PS1 | no |  | no P/LP variant with the same amino acid change |
| PM5 | no |  | no P/LP missense at this residue |
| BP4 | yes | -1 | REVEL 0.252 <= 0.29 and SpliceAI 0.00 <= 0.1 |

**Result: Benign** (stand-alone; codes BA1)

## rs1799966  ->  17-43071077-T-G (GRCh38)

**1. Variant**
- Gene BRCA1, transcript ENST00000357654 (MANE Select NM_007294.4)
- c.4837A>C p.Ser1613Arg : missense
- ClinVar VCV1743457: Uncertain significance (1 stars, criteria provided, single submitter)

**2. Annotation (Ensembl VEP)**
- REVEL 0.574; AlphaMissense 0.295 (reference only, not scored); SpliceAI max 0; CADD 12.6
- gnomAD exomes AF n/a, genomes AF n/a, group max AF n/a (absent)

**3. Gene model (canonical transcript)**
- exon 15/23; protein length 1863; position in 95% of protein-coding isoforms

**4. Classified ClinVar neighbours**
- other missense at this residue (2): p.Ser1613Cys BLB/2*, p.Ser1613Gly B/3*

**5. Evidence**

| code | applied | points | reason |
|---|---|---|---|
| BS1 | no |  | no gene-specific BS1 threshold configured |
| PM2_Supporting | yes | 1 | absent from gnomAD exomes and genomes (coverage not checked) |
| PS1 | no |  | no P/LP variant with the same amino acid change |
| PM5 | no |  | no P/LP missense at this residue |
| PP3/BP4 | no |  | REVEL 0.574 in the indeterminate range; SpliceAI 0.00 |

**Result: Uncertain significance** (1 points; codes PM2_Supporting)

