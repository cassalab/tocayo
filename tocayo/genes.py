"""Gene models from Ensembl: canonical (MANE Select) transcript structure, CDS and cDNA sequence, and the
coding exons of every protein-coding isoform. Used for NMD prediction, exon numbering, exon
relevance, exon-skipping consequences of canonical splice variants, start-loss rescue, reading a
frameshifted or stop-lost frame into the 3' UTR, and in-frame indel / sequence-repeat geometry.

All lookups are cached per gene, so a whole-ClinVar run asks Ensembl about each gene once.
"""
import bisect
import os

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


def _translate_to_stop(seq, k0):
    """Translation of seq from codon k0 (0-based) up to and including the first stop codon (all of it if none)."""
    prot, j = "", k0 * 3
    while j + 3 <= len(seq):
        p = translate(seq[j:j + 300])
        s = p.find("*")
        if s >= 0:
            return prot + p[:s + 1]
        prot += p
        j += 300
    return prot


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


SEQ_BATCH = 50  # Ensembl REST POST /sequence/id accepts at most 50 ids per request


def _fetch_seqs(ids, kind, log=None):
    """Transcript id -> (sequence, version) from POST /sequence/id (kind 'cds' or 'cdna'); None on hard failure.
    A batch rejected with HTTP 400 (e.g. one unknown id) is retried one id at a time."""
    out = {}
    for i in range(0, len(ids), SEQ_BATCH):
        batch = ids[i:i + SEQ_BATCH]
        r = rest.request("/sequence/id", {"ids": batch, "type": kind}, log=log)
        if r is None:
            return None
        if isinstance(r, dict) and "_error" in r:
            if len(batch) == 1:
                continue
            sub = {}
            for x in batch:
                got = _fetch_seqs([x], kind, log)
                if got is None:
                    return None
                sub.update(got)
            out.update(sub)
            continue
        for x in r if isinstance(r, list) else []:
            if x.get("seq"):
                out[x.get("query", x.get("id"))] = (x["seq"], x.get("version"))
    return out


def fetch_models(symbols, cache, log=None, workers=3):
    """Gene symbol -> slim model dict (cached). Adds 'cds_seq' and 'cdna_seq' (with 'cdna_version') for coding
    canonical transcripts."""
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
            cdna = _fetch_seqs(ids, "cdna", log)
            if cdna is None:
                return None
            for m in out.values():
                if m.get("canonical") in cdna:
                    m["cdna_seq"], m["cdna_version"] = cdna[m["canonical"]]
        return out

    syms = sorted({s for s in symbols if isinstance(s, str) and s})
    return {k: GeneModel(v) for k, v in rest.batched_fetch(syms, fetch, cache, "gene_models", 25, workers, log, "genes").items()}


def backfill_cdna(cache, symbols=None, log=None, batch=SEQ_BATCH, workers=3):
    """Add 'cdna_seq' (canonical transcript cDNA, Ensembl /sequence/id type=cdna) to cached coding gene models that
    lack it. Symbols are filled in the order given (default: every cached model). Each batch is written as soon as it
    arrives (small committed transactions), so a concurrent reader of the cache is never locked out for long. Returns
    counts: candidates, filled, valid, not_returned, failed_batches and invalid (reason -> count; GeneModel's own check
    that the cDNA matches the exons and holds the CDS at its transcript position)."""
    import threading
    say = log or (lambda m: None)
    keys = list(dict.fromkeys(symbols)) if symbols is not None else cache.keys("gene_models")
    by_tx, order = {}, []
    for i in range(0, len(keys), 2000):             # scan in chunks to keep memory low
        for k, m in cache.get_many("gene_models", keys[i:i + 2000]).items():
            if isinstance(m, dict) and not m.get("_missing") and m.get("tl_start") and m.get("canonical") and "cdna_seq" not in m:
                if m["canonical"] not in by_tx:
                    order.append(m["canonical"])
                by_tx.setdefault(m["canonical"], []).append(k)
    res = {"candidates": sum(map(len, by_tx.values())), "filled": 0, "valid": 0, "not_returned": 0, "failed_batches": 0,
           "invalid": {}}
    say(f"[gene_models] {len(keys)} cached models scanned; {res['candidates']} coding models without cDNA ({len(order)} transcripts)")
    batches = [order[i:i + batch] for i in range(0, len(order), batch)]
    lock = threading.Lock()
    state = {"done": 0}

    def run():
        while True:
            with lock:
                if not batches:
                    return
                b = batches.pop(0)
            seqs = _fetch_seqs(b, "cdna", log)
            if seqs is None:
                with lock:
                    res["failed_batches"] += 1
                say(f"[gene_models] a cDNA batch of {len(b)} failed after retries; left unfilled")
                continue
            got = cache.get_many("gene_models", [k for t in b for k in by_tx[t]])
            upd, stats = {}, []
            for t in b:
                if t not in seqs:
                    stats.append(("missing", len(by_tx[t])))
                    continue
                for k in by_tx[t]:
                    m = dict(got[k])
                    m["cdna_seq"], m["cdna_version"] = seqs[t]
                    gm = GeneModel(m)
                    stats.append(("valid", 1) if gm.cdna_ok else ((gm.cdna_note or "?").split(":")[0], 1))
                    upd[k] = m
            if upd:
                cache.put_many("gene_models", upd)
            with lock:
                res["filled"] += len(upd)
                for what, n in stats:
                    if what == "valid":
                        res["valid"] += n
                    elif what == "missing":
                        res["not_returned"] += n
                    else:
                        res["invalid"][what] = res["invalid"].get(what, 0) + n
                state["done"] += len(b)
                if state["done"] == len(order) or state["done"] % (batch * 10) < len(b):
                    say(f"[gene_models] cDNA {state['done']}/{len(order)} transcripts; {res['filled']} models filled, "
                        f"{res['valid']} validated")

    th = [threading.Thread(target=run) for _ in range(max(1, workers))]
    for t in th:
        t.start()
    for t in th:
        t.join()
    return res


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
        # full transcript sequence: the 3' UTR is used only when the cDNA agrees with the exons and the CDS
        self.cdna_seq = d.get("cdna_seq") or ""
        self.cdna_note = self._check_cdna()
        self.cdna_ok = self.cdna_note is None
        self.utr3_seq = self.cdna_seq[self.cds_end_tx:] if self.cdna_ok else ""

    def _check_cdna(self):
        """None if the cDNA is usable, else why not."""
        c = self.cdna_seq
        if not c:
            return "no cDNA sequence"
        if not self.coding or not self.cds_seq:
            return "no CDS sequence"
        v_c, v_m = self.d.get("cdna_version"), self.d.get("canonical_version")
        if v_c is not None and v_m is not None and str(v_c) != str(v_m):
            return f"transcript version differs: cDNA version {v_c}, gene model version {v_m}"
        if len(c) != self.tx_cum[-1]:
            return f"length differs: cDNA {len(c)} nt, exons sum to {self.tx_cum[-1]} nt"
        if c[self.cds_start_tx - 1:self.cds_end_tx] != self.cds_seq:
            return "CDS mismatch: the CDS sequence is not found at its transcript position in the cDNA"
        return None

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
        return self.tx2g(self.cds2tx(c))

    def tx2g(self, t):
        """1-based transcript (cDNA) coordinate -> genomic position, or None outside the transcript."""
        if t < 1 or t > self.tx_cum[-1]:
            return None
        i = bisect.bisect_left(self.tx_cum, t) - 1  # 0-based exon index
        s, e = self.exons[i]
        off = t - self.tx_cum[i] - 1
        return s + off if self.strand == 1 else e - off

    # -- applying an allele to the coding sequence --------------------------------------------------
    # Coordinates in this section are "frame" coordinates: 1 = first base of the start codon, counted along the
    # transcript. The frame sequence is the CDS, or (ext=True, validated cDNA only) the CDS followed by the 3' UTR.
    def _frame(self, ext):
        """(frame sequence, number of frame positions that map to the transcript)."""
        if ext and self.cdna_ok:
            seq = self.cds_seq + self.utr3_seq
            return seq, len(seq)
        return self.cds_seq, min(len(self.cds_seq), self.cds_end_tx - self.cds_start_tx + 1)

    def _g2f(self, g, n):
        t = self.g2tx(g)
        if t is None:
            return None
        c = t - self.cds_start_tx + 1
        return c if 1 <= c <= n else None

    def _frame_base(self, g, seq, n):
        """Plus-strand reference base at genomic position g if it lies in the frame sequence, else None."""
        c = self._g2f(g, n)
        if c is None:
            return None
        b = seq[c - 1]
        return b if self.strand == 1 else revcomp(b)

    def _frame_span(self, lo, r, n):
        """Frame interval (c_lo, c_hi) of deleted genomic bases [lo, lo + len(r) - 1], or, for an insertion (r empty)
        between lo - 1 and lo, (c_hi + 1, c_hi) with c_hi the base before the insertion. None unless all of it lies
        in the frame sequence and in one exon."""
        if r:
            c1, c2 = self._g2f(lo, n), self._g2f(lo + len(r) - 1, n)
            if c1 is None or c2 is None or abs(c2 - c1) + 1 != len(r):  # outside the sequence, or spanning an intron
                return None
            return min(c1, c2), max(c1, c2)
        c1, c2 = self._g2f(lo - 1, n), self._g2f(lo, n)
        if c1 is None or c2 is None or abs(c1 - c2) != 1:
            return None
        return min(c1, c2) + 1, min(c1, c2)

    def _slide_into_frame(self, lo, r, a, seq, n):
        """Shift a pure deletion (r) or insertion (a) along the genome to an equivalent placement whose changed bases
        all lie in the frame sequence. Each one-base shift must keep the resulting sequence the same, which is checked
        against the known sequence, so intronic sequence is never assumed. Returns (lo, r, a) or None."""
        is_del = bool(r)
        for step in (1, -1):
            l, s = lo, r or a
            for _ in range(len(s) + 1):
                if step == 1:   # the base just after the change must equal the first changed base
                    b = self._frame_base(l + (len(s) if is_del else 0), seq, n)
                    if b is None or b != s[0]:
                        break
                    l, s = l + 1, s[1:] + b
                else:           # the base just before the change must equal the last changed base
                    b = self._frame_base(l - 1, seq, n)
                    if b is None or b != s[-1]:
                        break
                    l, s = l - 1, b + s[:-1]
                if self._frame_span(l, s if is_del else "", n) is not None:
                    return (l, s, "") if is_del else (l, "", s)
        return None

    def _apply(self, pos, ref, alt, ext=False):
        """Place a VCF allele (genomic, plus-strand bases) on the frame sequence.

        Returns (c_lo, c_hi, a, seq): the replaced frame bases c_lo..c_hi (1-based; c_hi = c_lo - 1 for a pure
        insertion), the inserted bases in transcript orientation, and the frame sequence. On failure returns a
        string: 'no_sequence', 'no_allele', 'ref_mismatch', 'no_change' or 'outside' (a changed base, or either side
        of an insertion, lies outside the frame sequence or the change spans an intron). An insertion or deletion in
        a repeat at an exon edge is first moved to its equivalent placement inside the sequence, if there is one.
        """
        if not self.coding or not self.cds_seq:
            return "no_sequence"
        if not isinstance(ref, str) or not isinstance(alt, str):
            return "no_allele"
        try:
            pos = int(pos)
        except (TypeError, ValueError):
            return "no_allele"
        seq, n = self._frame(ext)
        ref, alt = ref.upper(), alt.upper()
        # every reference base that lies in the frame sequence (anchor base included) must match it
        for i, b in enumerate(ref):
            if self._frame_base(pos + i, seq, n) not in (None, b):
                return "ref_mismatch"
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
            return "no_change"
        span = self._frame_span(lo, r, n)
        if span is None and (not r or not a):
            # a pure insertion or deletion in a repeat at the edge of an exon can straddle the exon boundary in
            # its left-aligned VCF form; use the equivalent placement inside the sequence when there is one
            moved = self._slide_into_frame(lo, r, a, seq, n)
            if moved is not None:
                lo, r, a = moved
                span = self._frame_span(lo, r, n)
        if span is None:
            return "outside"
        if self.strand == -1:
            a = revcomp(a)
        return span[0], span[1], a, seq

    # -- frameshifts, stop-lost, read-through -------------------------------------------------------
    def frameshift_ptc(self, pos, ref, alt):
        """Apply a VCF allele (genomic, plus-strand bases) to the canonical CDS and read the new frame.

        Returns (first_altered, stop, length_change):
          first_altered  first residue whose amino acid differs from the reference protein
          stop           residue number of the first stop codon in the new frame, or None when the new frame
                         reaches the end of the native CDS without one (read-through into the 3' UTR; see read_frame)
          length_change  net change in CDS length in nucleotides (inserted minus deleted bases)
        Returns None without CDS sequence, when any changed base (or either side of an insertion) lies
        outside the CDS, or when the reference allele does not match the CDS sequence. An insertion or deletion
        in a repeat at an exon edge is first moved to its equivalent placement inside the CDS, if there is one.
        """
        x = self._apply(pos, ref, alt)
        if isinstance(x, str):
            return None
        c_lo, c_hi, a, seq = x
        new = seq[:c_lo - 1] + a + seq[c_hi:]
        k0 = (c_lo - 1) // 3  # first changed codon (0-based)
        prot = translate(new[k0 * 3:])
        s = prot.find("*")
        stop = k0 + s + 1 if s >= 0 else None
        ref_prot = self.protein[k0:]
        n = s + 1 if s >= 0 else len(prot)
        d = next((i for i in range(n) if i >= len(ref_prot) or prot[i] != ref_prot[i]), None)
        first = k0 + d + 1 if d is not None else None
        return first, stop, len(a) - (c_hi - c_lo + 1)

    def read_frame(self, pos, ref, alt):
        """Apply a VCF allele to the CDS and read the resulting frame to its first stop codon, continuing through
        the 3' UTR when the validated cDNA is available (the allele itself may then also touch the 3' UTR).

        Returns None when the allele cannot be placed (see _apply), else a dict:
          first_altered  first residue whose amino acid differs from the reference protein (None if none before
                         the stop)
          stop           residue number of the first stop codon of the new frame, counted from the start of the
                         protein (> protein_length + 1 when it lies past the native stop codon); None if no stop
                         codon is found in the sequence available
          stop_in_cds    the stop codon lies wholly inside the (edited) CDS
          ext_codons     stop - (protein_length + 1), the number of codons added past the native stop codon, when
                         stop >= protein_length + 1; else None
          nsd            non-stop decay: True when the frame reaches the end of the cDNA without a stop codon,
                         False when a stop codon is found, None when no stop codon is found and the 3' UTR is not
                         available or not annotated (a transcript ending at its stop codon has no known mRNA end)
          length_change  inserted minus deleted bases
          utr_read       whether the 3' UTR sequence was available
        """
        x = self._apply(pos, ref, alt, ext=True)
        if isinstance(x, str):
            return None
        c_lo, c_hi, a, seq = x
        dl = len(a) - (c_hi - c_lo + 1)
        new = seq[:c_lo - 1] + a + seq[c_hi:]
        k0 = (c_lo - 1) // 3
        prot = _translate_to_stop(new, k0)
        s = len(prot) - 1 if prot.endswith("*") else -1
        stop = k0 + s + 1 if s >= 0 else None
        ref_prot = self.protein[k0:]
        n = s + 1 if s >= 0 else len(prot)
        d = next((i for i in range(n) if i >= len(ref_prot) or prot[i] != ref_prot[i]), None)
        L = self.protein_length or max(0, len(self.cds_seq) // 3 - 1)
        cds_end_new = len(self.cds_seq) + dl if c_hi <= len(self.cds_seq) else c_lo - 1 + len(a)
        utr = self.cdna_ok
        return {"first_altered": k0 + d + 1 if d is not None else None, "stop": stop,
                "stop_in_cds": stop is not None and stop * 3 <= cds_end_new,
                "ext_codons": stop - (L + 1) if stop is not None and stop >= L + 1 else None,
                "nsd": False if stop is not None else (True if (utr and self.utr3_seq) else None),
                "length_change": dl, "utr_read": utr}

    # -- in-frame indels and sequence repeats -------------------------------------------------------
    def inframe_change(self, pos, ref, alt):
        """Protein and repeat geometry of an insertion, deletion or deletion-insertion in the CDS.

        Returns None when there is no CDS sequence, the allele is malformed or the reference allele does not match,
        else a dict:
          within_exon     the change starts and ends inside the CDS of one exon and its length change is a multiple
                          of 3 (False also when it reaches outside the CDS or across an intron; the other fields are
                          then None)
          first_res, last_res  reference residues altered or deleted (protein-level difference, placed 3'-most as in
                          HGVS); for a pure insertion (including a duplication) the two flanking residues
          aa_delta        net change in protein length (amino acids; to the first stop codon of the new sequence)
          length_change   inserted minus deleted bases
          repeat_unit     for a pure insertion or deletion: the minimal repeat unit (1-6 nt, transcript orientation) of
                          the inserted/deleted bases, when the reference holds at least one copy of it at the site; a
                          unit whose length is a multiple of 3 is given in codon phase
          repeat_copies   whole copies of that unit in the reference tract at the site (0 if not a repeat-unit change)
          repeat_gstart, repeat_gend  genomic span (plus strand, inclusive) of the maximal reference tract with that
                          period around the site, searched along the cDNA if available (else the CDS); the tract may
                          include partial copies at either end
        """
        x = self._apply(pos, ref, alt, ext=True)
        if isinstance(x, str):
            if x != "outside":
                return None
            return {"within_exon": False, "first_res": None, "last_res": None, "aa_delta": None, "length_change": None,
                    "repeat_unit": None, "repeat_copies": 0, "repeat_gstart": None, "repeat_gend": None}
        c_lo, c_hi, a, seq = x
        ncds = len(self.cds_seq)
        dl = len(a) - (c_hi - c_lo + 1)
        in_cds = (1 <= c_lo and c_hi <= ncds) if c_hi >= c_lo else (2 <= c_lo <= ncds)
        out = {"within_exon": bool(in_cds and dl % 3 == 0), "first_res": None, "last_res": None, "aa_delta": None,
               "length_change": dl}
        if in_cds and dl % 3 == 0:
            out.update(self._protein_diff(c_lo, c_hi, a, seq, dl))
        out.update(self._repeat(c_lo, c_hi, a, seq))
        return out

    def _protein_diff(self, c_lo, c_hi, a, seq, dl):
        """Residue range and length change of an in-frame change of frame bases c_lo..c_hi to a."""
        ref_p = self.protein                       # includes the terminal '*'
        k0, k_end = (c_lo - 1) // 3, -(-c_hi // 3)  # reference codons k0 .. k_end - 1 are touched
        new = seq[:c_lo - 1] + a + seq[c_hi:]
        mid = translate(new[k0 * 3:k_end * 3 + dl])
        if "*" in mid:
            # stop codon created: the protein ends there. The residue range is the changed site (as HGVS names it,
            # e.g. p.Tyr599_Glu600delinsTer), not everything lost downstream; aa_delta is the net length change.
            loc, rl = mid[:mid.index("*") + 1], ref_p[k0:k_end]
            new_p = ref_p[:k0] + loc
            pre = len(os.path.commonprefix([rl, loc]))
            m = min(len(rl), len(loc)) - pre
            suf = len(os.path.commonprefix([rl[::-1][:m], loc[::-1][:m]]))   # e.g. the native stop codon re-formed
            first, last = k0 + pre + 1, k_end - suf
            if last < first:
                first, last = k0 + pre, k0 + pre + 1
            return {"first_res": first, "last_res": last, "aa_delta": len(new_p) - len(ref_p)}
        if k_end * 3 > len(self.cds_seq) - 3:    # the native stop codon was changed: read on (into the 3' UTR)
            new_p = ref_p[:k0] + _translate_to_stop(new, k0)
        else:
            new_p = ref_p[:k0] + mid + ref_p[k_end:]
        if new_p == ref_p:
            return {"aa_delta": 0}
        pre = len(os.path.commonprefix([ref_p, new_p]))
        m = min(len(ref_p), len(new_p)) - pre
        suf = len(os.path.commonprefix([ref_p[::-1][:m], new_p[::-1][:m]]))
        first, last = pre + 1, len(ref_p) - suf
        if last < first:                           # pure insertion: the two flanking residues
            first, last = pre, pre + 1
        aa_delta = (len(new_p) - len(ref_p)) if new_p.endswith("*") else None
        return {"first_res": first, "last_res": last, "aa_delta": aa_delta}

    def _repeat(self, c_lo, c_hi, a, seq):
        """Simple sequence repeat at a pure insertion or deletion (frame coordinates c_lo..c_hi, inserted bases a)."""
        none = {"repeat_unit": None, "repeat_copies": 0, "repeat_gstart": None, "repeat_gend": None}
        dele = seq[c_lo - 1:c_hi]
        if (a and dele) or not (a or dele):
            return none
        s = a or dele
        p = next(k for k in range(1, len(s) + 1) if len(s) % k == 0 and s == s[:k] * (len(s) // k))
        if p > 6:
            return none
        # search the whole cDNA when available, else the CDS; off = index of frame position 1 in that sequence
        if self.cdna_ok:
            S, off = self.cdna_seq, self.cds_start_tx - 1
        else:
            S, off = self.cds_seq, 0
        if dele:
            lo, hi = off + c_lo - 1, off + c_hi            # deleted bases S[lo:hi]
        else:
            i = off + c_lo - 1                             # insertion between S[i - 1] and S[i]
            if S[i:i + p] == s[:p]:
                lo, hi = i, i + p
            elif i >= p and S[i - p:i] == s[-p:]:
                lo, hi = i - p, i
            else:
                return none                                # the reference has no copy of the unit at the site
        while lo > 0 and S[lo - 1] == S[lo - 1 + p]:
            lo -= 1
        while hi < len(S) and S[hi] == S[hi - p]:
            hi += 1
        ph = lo
        if p % 3 == 0:                                     # codon phase: start at the first codon boundary in the tract
            ph = lo + (off - lo) % 3
        # whole copies in that phase; at least the copy found at the site (or the deleted copies themselves)
        copies = max((hi - ph) // p, 1, len(s) // p if dele else 1)
        u = S[lo:lo + p]
        r = (ph - lo) % p
        unit = u[r:] + u[:r]
        t_lo, t_hi = (lo + 1, hi) if self.cdna_ok else (self.cds_start_tx + lo, self.cds_start_tx + hi - 1)
        g1, g2 = self.tx2g(t_lo), self.tx2g(t_hi)
        gs = [g for g in (g1, g2) if g is not None]
        return {"repeat_unit": unit, "repeat_copies": int(copies),
                "repeat_gstart": min(gs) if gs else None, "repeat_gend": max(gs) if gs else None}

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
