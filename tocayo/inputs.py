"""Turn user input into GRCh38 variant IDs of the form CHROM-POS-REF-ALT (VCF-style alleles).

Accepted, one per line or as a VCF:
  17-43057062-T-C   chr17:43057062:T:C   17:g.43057062T>C   chr17 43057062 T C
  NM_007294.4:c.5266dup   NM_007294.4(BRCA1):c.5266dup   ENST00000357654.9:c.5267A>G
  rs80357906
  VCV000017661   clinvar:17661   (ClinVar VariationID, resolved through the local ClinVar KB)
HGVS and rsIDs are resolved with Ensembl's Variant Recoder (cached). One input can give several
alleles (an rsID with two alternate alleles); all are kept, with the original query recorded.
"""
import gzip
import re

from . import rest

GENOMIC = [
    re.compile(r"^(?:chr)?([0-9XYM]{1,2}|MT)[-:\s_]+(\d+)[-:\s_]+([ACGTN]+)[-:\s_>/]+([ACGTN]+)$", re.I),
    re.compile(r"^(?:chr)?([0-9XYM]{1,2}|MT):g\.(\d+)([ACGT])>([ACGT])$", re.I),
]
CLINVAR = re.compile(r"^(?:VCV0*|clinvar:)(\d+)(?:\.\d+)?$", re.I)
RSID = re.compile(r"^rs\d+$", re.I)


def norm_chrom(c):
    c = c.upper().replace("CHR", "")
    return "MT" if c == "M" else c


def read_lines(path):
    """Yield query strings from a VCF (CHROM POS ID REF ALT ...) or a one-per-line text file
    (first tab-separated column is used, so a TSV with extra columns works)."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        lines = f.read().splitlines()
    is_vcf = path.endswith((".vcf", ".vcf.gz")) or (lines and lines[0].startswith("##fileformat=VCF"))
    for line in lines:
        if not line.strip() or line.startswith("#"):
            continue
        x = line.split("\t")
        if is_vcf:
            for alt in x[4].split(","):
                if alt not in (".", "*"):
                    yield f"{x[0]}-{x[1]}-{x[3]}-{alt}"
        else:
            yield x[0].strip()


def resolve(queries, cache, kb=None, log=None, normalize_indels=True):
    """Return list of (query, variant_id or None, note)."""
    out, recode = [], []
    by_vcv = by_hgvs = None
    for q in queries:
        q = q.strip()
        g = next((m for m in (r.match(q) for r in GENOMIC) if m), None)
        if g:
            out.append([q, f"{norm_chrom(g.group(1))}-{int(g.group(2))}-{g.group(3).upper()}-{g.group(4).upper()}", "genomic"])
            continue
        m = CLINVAR.match(q)
        if m:
            if kb is None:
                out.append([q, None, "ClinVar ID given but no ClinVar KB loaded"])
                continue
            if by_vcv is None:
                by_vcv = dict(zip(kb["variation_id"].astype(str), kb["variant_id"]))
            vid = by_vcv.get(m.group(1))
            out.append([q, vid, "ClinVar VariationID" if vid else "VariationID not in KB (not GRCh38 VCF-style?)"])
            continue
        # HGVS: drop a ClinVar-style "(GENE)" after the accession; try ClinVar's own names first
        h = re.sub(r"^([NX][MRC]_\d+(?:\.\d+)?)\([^)]*\)", r"\1", q)
        if kb is not None and re.match(r"^[NX]M_\d+\.\d+:c\.", h):
            if by_hgvs is None:
                k = kb[kb["tx"].notna() & kb["hgvs_c"].notna()]
                by_hgvs = dict(zip(k["tx"].astype(str) + ":" + k["hgvs_c"].astype(str), k["variant_id"]))
            vid = by_hgvs.get(h)
            if vid:
                out.append([q, vid, "matched a ClinVar HGVS name"])
                continue
        out.append([q, None, "pending"])
        recode.append((len(out) - 1, h))
    if recode:
        got = recode_ids([h for _, h in recode], cache, log)
        extra = []
        for i, h in recode:
            vids = got.get(h) or []
            if not vids:
                out[i][2] = "could not be resolved by Ensembl Variant Recoder"
                continue
            out[i][1], out[i][2] = vids[0], "resolved by Ensembl Variant Recoder"
            for v in vids[1:]:
                extra.append([out[i][0], v, "resolved by Ensembl Variant Recoder (additional allele)"])
        out += extra
    # left-align indels against the reference so they match ClinVar's VCF-style alleles
    ind = [i for i, x in enumerate(out) if normalize_indels and x[1] and len(x[1].split("-")[2]) != len(x[1].split("-")[3])]
    if ind:
        fixed = normalize([out[i][1] for i in ind], cache, log)
        for i in ind:
            new, note = fixed.get(out[i][1], (out[i][1], None))
            if new != out[i][1]:
                out[i][2] += f"; left-aligned from {out[i][1]}"
                out[i][1] = new
            if note:
                out[i][2] += f"; {note}"
    return [tuple(x) for x in out]


def _left_align(pos, ref, alt, seq, seq_start):
    """vt-style normalisation. seq covers [seq_start, ...] on the plus strand."""
    base = lambda p: seq[p - seq_start]
    changed = True
    while changed:
        changed = False
        if ref and alt and ref[-1] == alt[-1]:
            ref, alt, changed = ref[:-1], alt[:-1], True
        if (not ref or not alt) and pos - 1 >= seq_start:
            pos -= 1
            ref, alt, changed = base(pos) + ref, base(pos) + alt, True
    if not ref or not alt:
        return None  # repeat runs past the fetched window; caller keeps the input allele
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def normalize(vids, cache, log=None, flank=200):
    """variant_id -> (left-aligned variant_id, note). Reference fetched from Ensembl /sequence/region."""
    def run(b):
        regions = []
        for v in b:
            c, p, r, a = v.split("-")
            p = int(p)
            regions.append(f"{c}:{max(1, p - flank)}..{p + len(r) + 1}:1")
        res = rest.request("/sequence/region/human", {"regions": regions}, log=log)
        if res is None or isinstance(res, dict):
            return None
        out = {}
        for v, x in zip(b, res):
            out[v] = {"seq": x.get("seq", ""), "start": int(x["id"].split(":")[3]) if x.get("id") else None}
        return out

    got = rest.batched_fetch(vids, run, cache, "refseq_window", 50, 2, log, "indels to normalise")
    out = {}
    for v in vids:
        g = got.get(v)
        c, p, r, a = v.split("-")
        if not g or not g.get("seq") or not g.get("start"):
            out[v] = (v, "reference not fetched; indel not normalised")
            continue
        seq, st, p = g["seq"].upper(), g["start"], int(p)
        if seq[p - st:p - st + len(r)] != r:
            out[v] = (v, f"REF {r} does not match GRCh38 ({seq[p - st:p - st + len(r)]})")
            continue
        la = _left_align(p, r, a, seq, st)
        if la is None:
            out[v] = (v, "not normalised: repeat extends beyond the fetched reference window")
            continue
        np_, nr, na = la
        out[v] = (f"{c}-{np_}-{nr}-{na}", None)
    return out


def recode_ids(ids, cache, log=None):
    def run(b):
        r = rest.request("/variant_recoder/homo_sapiens", {"ids": b, "vcf_string": 1, "fields": "vcf_string"}, log=log)
        if r is None:
            return None
        if isinstance(r, dict) and "_error" in r:
            if len(b) == 1:
                return {b[0]: {"vcf": []}}
            h = len(b) // 2
            x, y = run(b[:h]), run(b[h:])
            return None if x is None or y is None else {**x, **y}
        res = {}
        for item, q in zip(r, b):
            vcf = []
            for allele, d in (item or {}).items():
                if isinstance(d, dict):
                    for s in d.get("vcf_string", []) or []:
                        c, p, ref, alt = s.split("-")
                        if re.fullmatch(r"[0-9XY]{1,2}|MT", c):
                            vcf.append(f"{c}-{p}-{ref}-{alt}")
            res[q] = {"vcf": sorted(set(vcf))}
        return res

    got = rest.batched_fetch(ids, run, cache, "recoder", 100, 2, log, "HGVS/rsIDs", cache_missing=False)
    return {k: v.get("vcf", []) for k, v in got.items()}
