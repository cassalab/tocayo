"""Build every gene model at once from Ensembl's GTF and CDS FASTA (no REST calls).

    python -m tocayo build-genes Homo_sapiens.GRCh38.116.gtf.gz Homo_sapiens.GRCh38.cds.all.fa.gz \
        [--cdna-fasta Homo_sapiens.GRCh38.cdna.all.fa.gz]

Files: https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/  and  .../fasta/homo_sapiens/cds/ (and .../cdna/)
The models are written to the same cache, in the same format as the REST lookups, so the rest of the
pipeline cannot tell the difference. Use this for large runs; the REST route is fine for a few genes.
"""
import gzip
import re
import time
from collections import defaultdict

PRIMARY = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}
ATTR = re.compile(r'(\S+) "([^"]*)"')


def _read_cds(path, versions=None):
    """FASTA -> {unversioned id: sequence}; versions, if a dict, receives {unversioned id: version}."""
    seqs, cur, buf = {}, None, []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if cur:
                    seqs[cur] = "".join(buf)
                full = line[1:].split()[0]
                cur, buf = full.split(".", 1)[0], []
                if versions is not None and "." in full:
                    versions[cur] = full.split(".", 1)[1]
            else:
                buf.append(line.strip())
    if cur:
        seqs[cur] = "".join(buf)
    return seqs


def build(gtf, cds_fa, cache, log=print, cdna_fa=None):
    t0 = time.time()
    tx = {}
    with gzip.open(gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            x = line.split("\t", 8)
            feat = x[2]
            if feat not in ("transcript", "exon", "CDS") or x[0] not in PRIMARY:
                continue
            a = dict(ATTR.findall(x[8]))
            tid = a.get("transcript_id")
            if feat == "transcript":
                tx[tid] = {"gene": a.get("gene_name") or a.get("gene_id"), "gene_id": a["gene_id"], "chrom": x[0],
                           "strand": 1 if x[6] == "+" else -1, "biotype": a.get("transcript_biotype"),
                           "version": a.get("transcript_version"), "canonical": 'tag "Ensembl_canonical"' in x[8],
                           "mane": 'tag "MANE_Select"' in x[8], "exons": [], "cds": []}
            elif tid in tx:
                (tx[tid]["exons"] if feat == "exon" else tx[tid]["cds"]).append((int(x[3]), int(x[4])))
    log(f"  parsed {len(tx):,} transcripts from GTF ({time.time() - t0:.0f}s)")
    seqs = _read_cds(cds_fa)
    log(f"  read {len(seqs):,} CDS sequences ({time.time() - t0:.0f}s)")
    cdna_ver = {}
    cdna = _read_cds(cdna_fa, cdna_ver) if cdna_fa else {}
    if cdna_fa:
        log(f"  read {len(cdna):,} cDNA sequences ({time.time() - t0:.0f}s)")
    by_gene = defaultdict(list)
    for tid, t in tx.items():
        by_gene[t["gene"]].append((tid, t))
    out = {}
    for g, lst in by_gene.items():
        can = [p for p in lst if p[1]["canonical"]]
        # one gene symbol can map to several loci (PAR copies, readthroughs): prefer MANE, protein coding, chrX over Y
        can.sort(key=lambda p: (not p[1]["mane"], p[1]["biotype"] != "protein_coding", p[1]["chrom"] == "Y"))
        if not can:
            continue
        cid, c = can[0]
        same_locus = [p for p in lst if p[1]["gene_id"] == c["gene_id"]]
        strand = c["strand"]
        m = {"gene": g, "gene_id": c["gene_id"], "chrom": c["chrom"], "strand": strand, "canonical": cid,
             "canonical_version": c["version"], "biotype": c["biotype"],
             "exons": [list(e) for e in sorted(c["exons"], reverse=(strand == -1))],
             "pc_cds": [sorted([list(e) for e in t["cds"]]) for _, t in same_locus if t["biotype"] == "protein_coding" and t["cds"]],
             "source": "Ensembl GTF"}
        m["n_protein_coding_tx"] = len(m["pc_cds"])
        if c["cds"]:
            lo = min(s for s, _ in c["cds"])
            hi = max(e for _, e in c["cds"])
            # Ensembl GTF CDS excludes the stop codon; REST Translation coordinates include it
            seq = seqs.get(cid, "")
            stop_in_seq = seq[-3:] in ("TAA", "TAG", "TGA")
            if strand == 1:
                hi = hi + 3 if stop_in_seq else hi
            else:
                lo = lo - 3 if stop_in_seq else lo
            m["tl_start"], m["tl_end"] = lo, hi
            m["cds_seq"] = seq
            m["protein_length"] = len(seq) // 3 - (1 if stop_in_seq else 0)
            if cid in cdna:
                m["cdna_seq"], m["cdna_version"] = cdna[cid], cdna_ver.get(cid)
        out[g] = m
    cache.put_many("gene_models", out)
    log(f"gene models: {len(out):,} genes written to cache ({time.time() - t0:.0f}s)")
    return len(out)
