"""Gene models from Ensembl: canonical (MANE Select) transcript structure, CDS sequence, and the
coding exons of every protein-coding isoform. Used for NMD prediction, exon numbering, exon
relevance, exon-skipping consequences of canonical splice variants, and start-loss rescue.

All lookups are cached per gene, so a whole-ClinVar run asks Ensembl about each gene once.
"""
import bisect

from . import rest

CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(_b):
    for j, b in enumerate(_b):
        for k, c in enumerate(_b):
            CODON[a + b + c] = _aa[16 * i + 4 * j + k]

NMD_RULE_NT = 50  # PTC >= 50 nt upstream of the last exon-exon junction triggers NMD (Nagy & Maquat 1998)


def translate(seq):
    return "".join(CODON.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))


_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq):
    return seq.translate(_COMP)[::-1]


def _slim_gene(g):
    """Keep only what the rules need from a /lookup/symbol expand=1 record."""
    tx = [t for t in g.get("Transcript", []) if t.get("biotype") == "protein_coding" and t.get("Translation")]
    can = [t for t in g.get("Transcript", []) if t.get("is_canonical")]
    if not can:
        return None
    c = can[0]
    strand = c["strand"]
    ex = sorted(((e["start"], e["end"]) for e in c.get("Exon", [])), reverse=(strand == -1))

    def cds_intervals(t):
        tl = t["Translation"]
        return [[max(s, tl["start"]), min(e, tl["end"])] for s, e in ((x["start"], x["end"]) for x in t["Exon"])
                if e >= tl["start"] and s <= tl["end"]]

    out = {"gene": g.get("display_name"), "gene_id": g["id"], "chrom": g["seq_region_name"], "strand": strand,
           "canonical": c["id"], "canonical_version": c.get("version"), "biotype": c.get("biotype"),
           "exons": [list(x) for x in ex], "n_protein_coding_tx": len(tx),
           "pc_cds": [cds_intervals(t) for t in tx]}
    if c.get("Translation"):
        out["tl_start"], out["tl_end"] = c["Translation"]["start"], c["Translation"]["end"]
        out["protein_id"] = c["Translation"]["id"]
        out["protein_length"] = c["Translation"]["length"]
    return out


def fetch_models(symbols, cache, log=None, workers=3):
    """Gene symbol -> slim model dict (cached). Adds 'cds_seq' for coding canonical transcripts."""
    def fetch(batch):
        r = rest.request("/lookup/symbol/homo_sapiens", {"symbols": batch, "expand": 1}, log=log)
        if r is None:
            return None
        if "_error" in r:
            return {s: {"_missing": 1} for s in batch}
        out = {}
        for s in batch:
            g = r.get(s)
            m = _slim_gene(g) if g else None
            out[s] = m if m else {"_missing": 1}
        ids = [m["canonical"] for m in out.values() if m.get("tl_start")]
        if ids:
            seqs = rest.request("/sequence/id", {"ids": ids, "type": "cds"}, log=log)
            if seqs is None:
                return None
            by = {x.get("query", x.get("id")): x["seq"] for x in seqs} if isinstance(seqs, list) else {}
            for m in out.values():
                if m.get("canonical") in by:
                    m["cds_seq"] = by[m["canonical"]]
        return out

    syms = sorted({s for s in symbols if isinstance(s, str) and s})
    return {k: GeneModel(v) for k, v in rest.batched_fetch(syms, fetch, cache, "gene_models", 25, workers, log, "genes").items()}


class GeneModel:
    """Coordinate logic on one canonical transcript. Genomic positions are 1-based GRCh38."""

    def __init__(self, d):
        self.d = d
        self.gene, self.chrom, self.strand = d["gene"], d["chrom"], d["strand"]
        self.exons = [tuple(e) for e in d["exons"]]  # transcript order
        self.n_exons = len(self.exons)
        self.coding = "tl_start" in d
        lens = [e - s + 1 for s, e in self.exons]
        self.tx_cum = [0]
        for x in lens:
            self.tx_cum.append(self.tx_cum[-1] + x)
        self.cds_seq = d.get("cds_seq", "")
        self.protein = translate(self.cds_seq) if self.cds_seq else ""
        if self.coding:
            start_g = d["tl_start"] if self.strand == 1 else d["tl_end"]
            self.cds_start_tx = self.g2tx(start_g)
            stop_g = d["tl_end"] if self.strand == 1 else d["tl_start"]
            self.cds_end_tx = self.g2tx(stop_g)
            self.protein_length = d.get("protein_length")
            self.last_junction_tx = self.tx_cum[-2] if self.n_exons > 1 else None  # last base of penultimate exon
            if self.cds_start_tx is None or self.cds_end_tx is None:
                # translation end falls outside the annotated exons (incomplete CDS or a split stop codon):
                # fall back to the CDS length, else treat as non-coding
                if self.cds_start_tx is not None and self.cds_seq:
                    self.cds_end_tx = self.cds_start_tx + len(self.cds_seq) - 1
                else:
                    self.coding = False

    # -- coordinates --------------------------------------------------------------------------------
    def exon_of(self, pos):
        """1-based exon index (transcript order) containing pos, else None."""
        for i, (s, e) in enumerate(self.exons):
            if s <= pos <= e:
                return i + 1
        return None

    def g2tx(self, pos):
        """Genomic -> 1-based transcript (cDNA incl. UTR) coordinate, or None if intronic/outside."""
        for i, (s, e) in enumerate(self.exons):
            if s <= pos <= e:
                off = pos - s if self.strand == 1 else e - pos
                return self.tx_cum[i] + off + 1
        return None

    def g2cds(self, pos):
        t = self.g2tx(pos)
        if t is None or not self.coding:
            return None
        c = t - self.cds_start_tx + 1
        return c if 1 <= c <= (self.cds_end_tx - self.cds_start_tx + 1) else None

    def cds2tx(self, c):
        return self.cds_start_tx + c - 1

    def exon_of_cds(self, c):
        t = self.cds2tx(c)
        return bisect.bisect_left(self.tx_cum, t)  # 1-based exon index

    def cds2g(self, c):
        """CDS coordinate -> genomic position, or None if it falls outside the annotated exons."""
        if not self.coding:
            return None
        t = self.cds2tx(c)
        if t < 1 or t > self.tx_cum[-1]:
            return None
        i = bisect.bisect_left(self.tx_cum, t) - 1  # 0-based exon index
        s, e = self.exons[i]
        off = t - self.tx_cum[i] - 1
        return s + off if self.strand == 1 else e - off

    # -- frameshifts --------------------------------------------------------------------------------
    def _cds_base(self, g):
        """Plus-strand reference base at genomic position g if it lies in the CDS, else None."""
        c = self.g2cds(g)
        if c is None:
            return None
        b = self.cds_seq[c - 1]
        return b if self.strand == 1 else revcomp(b)

    def _cds_span(self, lo, r):
        """CDS interval (c_lo, c_hi) of deleted genomic bases [lo, lo + len(r) - 1], or, for an insertion (r empty)
        between lo - 1 and lo, (c_hi + 1, c_hi) with c_hi the CDS base before the insertion. None if not all in the CDS."""
        if r:
            c1, c2 = self.g2cds(lo), self.g2cds(lo + len(r) - 1)
            if c1 is None or c2 is None or abs(c2 - c1) + 1 != len(r):  # outside the CDS, or spanning an intron
                return None
            return min(c1, c2), max(c1, c2)
        c1, c2 = self.g2cds(lo - 1), self.g2cds(lo)
        if c1 is None or c2 is None or abs(c1 - c2) != 1:
            return None
        return min(c1, c2) + 1, min(c1, c2)

    def _slide_into_cds(self, lo, r, a):
        """Shift a pure deletion (r) or insertion (a) along the genome to an equivalent placement whose changed bases
        all lie in the CDS. Each one-base shift must keep the resulting sequence the same, which is checked against
        the CDS sequence, so intronic sequence is never assumed. Returns (lo, r, a) or None."""
        is_del = bool(r)
        for step in (1, -1):
            l, s = lo, r or a
            for _ in range(len(s) + 1):
                if step == 1:   # the base just after the change must equal the first changed base
                    b = self._cds_base(l + (len(s) if is_del else 0))
                    if b is None or b != s[0]:
                        break
                    l, s = l + 1, s[1:] + b
                else:           # the base just before the change must equal the last changed base
                    b = self._cds_base(l - 1)
                    if b is None or b != s[-1]:
                        break
                    l, s = l - 1, b + s[:-1]
                if self._cds_span(l, s if is_del else "") is not None:
                    return (l, s, "") if is_del else (l, "", s)
        return None

    def frameshift_ptc(self, pos, ref, alt):
        """Apply a VCF allele (genomic, plus-strand bases) to the canonical CDS and read the new frame.

        Returns (first_altered, stop, length_change):
          first_altered  first residue whose amino acid differs from the reference protein
          stop           residue number of the first stop codon in the new frame, or None when the new frame
                         reaches the end of the native CDS without one (read-through into the 3' UTR)
          length_change  net change in CDS length in nucleotides (inserted minus deleted bases)
        Returns None without CDS sequence, when any changed base (or either side of an insertion) lies
        outside the CDS, or when the reference allele does not match the CDS sequence. An insertion or deletion
        in a repeat at an exon edge is first moved to its equivalent placement inside the CDS, if there is one.
        """
        if not self.coding or not self.cds_seq or not isinstance(ref, str) or not isinstance(alt, str):
            return None
        try:
            pos = int(pos)
        except (TypeError, ValueError):
            return None
        ref, alt = ref.upper(), alt.upper()
        # every reference base that lies in the CDS (anchor base included) must match the CDS sequence
        for i, b in enumerate(ref):
            c = self.g2cds(pos + i)
            if c is not None and (self.cds_seq[c - 1] if self.strand == 1 else revcomp(self.cds_seq[c - 1])) != b:
                return None
        # minimal change: drop the shared prefix (VCF anchor base) and shared suffix
        k = 0
        while k < min(len(ref), len(alt)) and ref[k] == alt[k]:
            k += 1
        r, a, lo = ref[k:], alt[k:], pos + k
        j = 0
        while j < min(len(r), len(a)) and r[len(r) - 1 - j] == a[len(a) - 1 - j]:
            j += 1
        r, a = r[:len(r) - j], a[:len(a) - j]
        if not r and not a:
            return None
        span = self._cds_span(lo, r)
        if span is None and (not r or not a):
            # a pure insertion or deletion in a repeat at the edge of an exon can straddle the exon boundary in
            # its left-aligned VCF form; use the equivalent placement inside the CDS when there is one
            moved = self._slide_into_cds(lo, r, a)
            if moved is not None:
                lo, r, a = moved
                span = self._cds_span(lo, r)
        if span is None:
            return None
        c_lo, c_hi = span  # deleted CDS bases (1-based; empty with c_hi = c_lo - 1 for a pure insertion)
        if self.strand == -1:
            a = revcomp(a)
        new = self.cds_seq[:c_lo - 1] + a + self.cds_seq[c_hi:]
        k0 = (c_lo - 1) // 3  # first changed codon (0-based)
        prot = translate(new[k0 * 3:])
        s = prot.find("*")
        stop = k0 + s + 1 if s >= 0 else None
        ref_prot = self.protein[k0:]
        n = s + 1 if s >= 0 else len(prot)
        d = next((i for i in range(n) if i >= len(ref_prot) or prot[i] != ref_prot[i]), None)
        first = k0 + d + 1 if d is not None else None
        return first, stop, len(a) - len(r)

    # -- NMD ----------------------------------------------------------------------------------------
    def nmd_for_ptc_cds(self, ptc_cds):
        """True if a stop codon starting at CDS coordinate ptc_cds is predicted to trigger NMD."""
        if not self.coding or ptc_cds is None:
            return None
        if self.n_exons < 2:
            return False
        return self.last_junction_tx - self.cds2tx(ptc_cds) >= NMD_RULE_NT

    def nmd_for_codon(self, protein_pos):
        if protein_pos is None or protein_pos != protein_pos:   # None or NaN (neighbour without a residue)
            return None
        return self.nmd_for_ptc_cds((int(protein_pos) - 1) * 3 + 1)

    # -- isoforms -----------------------------------------------------------------------------------
    def isoform_fraction(self, pos):
        """Fraction of Ensembl protein-coding isoforms whose CDS includes pos (exon relevance proxy)."""
        pcs = self.d.get("pc_cds") or []
        if not pcs:
            return None
        hit = sum(any(s <= pos <= e for s, e in ivs) for ivs in pcs)
        return hit / len(pcs)

    def exon_isoform_fraction(self, exon_index):
        s, e = self.exons[exon_index - 1]
        mid = (s + e) // 2
        return self.isoform_fraction(mid)

    # -- canonical splice ---------------------------------------------------------------------------
    def splice_site(self, pos):
        """For a genomic position within 2 nt of an exon boundary in an intron: (exon_index, 'donor'|'acceptor', offset).
        Exon index is the exon whose boundary is disrupted (donor: exon upstream; acceptor: exon downstream)."""
        for i, (s, e) in enumerate(self.exons):
            # 3' end of exon in transcript orientation
            end3 = e if self.strand == 1 else s
            beg5 = s if self.strand == 1 else e
            d_off = (pos - end3) * self.strand  # +1/+2 = donor
            a_off = (pos - beg5) * self.strand  # -1/-2 = acceptor
            if i < self.n_exons - 1 and d_off in (1, 2):
                return i + 1, "donor", d_off
            if i > 0 and a_off in (-1, -2):
                return i + 1, "acceptor", a_off
        return None

    def exon_coding_len(self, exon_index):
        """Number of CDS bases in an exon (0 if fully UTR)."""
        if not self.coding:
            return 0
        s_t, e_t = self.tx_cum[exon_index - 1] + 1, self.tx_cum[exon_index]
        lo, hi = max(s_t, self.cds_start_tx), min(e_t, self.cds_end_tx)
        return max(0, hi - lo + 1)

    def skip_exon_consequence(self, exon_index):
        """Predicted consequence of skipping one exon of the canonical transcript, using the CDS sequence.

        Returns dict(frame='in_frame'|'out_of_frame'|'non_coding', nmd=bool|None, ptc_cds, removed_fraction,
        removed_aa, first/last flags). Out-of-frame: the new stop codon is found by translating the spliced CDS.
        """
        if not self.coding or exon_index < 1 or exon_index > self.n_exons:
            return None
        s_t, e_t = self.tx_cum[exon_index - 1] + 1, self.tx_cum[exon_index]
        lo, hi = max(s_t, self.cds_start_tx), min(e_t, self.cds_end_tx)
        n = hi - lo + 1
        res = {"exon": exon_index, "n_exons": self.n_exons, "coding_bases_removed": max(0, n),
               "first_exon": exon_index == 1, "last_exon": exon_index == self.n_exons}
        if n <= 0:
            res.update(frame="non_coding", nmd=None, removed_fraction=0.0)
            return res
        c_lo, c_hi = lo - self.cds_start_tx + 1, hi - self.cds_start_tx + 1
        L = self.cds_end_tx - self.cds_start_tx + 1
        if s_t <= self.cds_start_tx <= e_t:
            # the skipped exon holds the start codon: translation must restart elsewhere (start-loss logic)
            res.update(frame="start_loss", nmd=None, removed_fraction=None)
            return res
        if n % 3 == 0:
            res.update(frame="in_frame", nmd=False, removed_fraction=n / L, removed_aa=n // 3)
            if not self.cds_seq or (c_lo - 1) % 3 == 0:
                return res
            # the codon spanning the new junction is new and may be a stop codon
            new = self.cds_seq[:c_lo - 1] + self.cds_seq[c_hi:]
            start_codon = (c_lo - 1) // 3
            if translate(new[start_codon * 3:start_codon * 3 + 3]) != "*":
                return res
            res["frame"] = "in_frame_stop"
        else:
            res["frame"] = "out_of_frame"
        if not self.cds_seq:
            # without sequence assume the PTC lies in the next exon
            res.update(nmd=exon_index + 1 < self.n_exons, ptc_cds=None, removed_fraction=1 - (c_lo - 1) / L)
            return res
        new = self.cds_seq[:c_lo - 1] + self.cds_seq[c_hi:]
        start_codon = (c_lo - 1) // 3
        prot = translate(new[start_codon * 3:])
        k = prot.find("*")
        ptc = None if k < 0 else start_codon * 3 + k * 3 + 1  # CDS coordinate in the skipped transcript
        if ptc is None:
            res.update(nmd=False, ptc_cds=None, removed_fraction=1 - (c_lo - 1) / L)
            return res
        # transcript coordinates of the skipped transcript: everything after the skipped exon moves up by its length
        exon_len = e_t - s_t + 1
        ptc_tx = self.cds_start_tx + ptc - 1
        if self.n_exons - 1 < 2:
            last_junction = None  # single remaining exon
        elif exon_index == self.n_exons:
            last_junction = self.tx_cum[-3]
        elif exon_index == self.n_exons - 1:
            last_junction = self.tx_cum[-3]
        else:
            last_junction = self.tx_cum[-2] - exon_len
        nmd = None if last_junction is None else last_junction - ptc_tx >= NMD_RULE_NT
        res.update(nmd=bool(nmd), ptc_cds=ptc, removed_fraction=1 - (c_lo - 1) / L)
        return res

    def next_inframe_met(self):
        """Protein position (1-based) of the first downstream in-frame Met, for start-loss rescue."""
        if not self.protein:
            return None
        k = self.protein.find("M", 1)
        return k + 1 if k > 0 else None
