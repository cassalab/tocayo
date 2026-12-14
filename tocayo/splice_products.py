"""Predicted splice product of a variant from SpliceAI's per-event scores and positions.

SpliceAI reports, for each of acceptor gain (AG), acceptor loss (AL), donor gain (DG) and donor loss (DL), a delta
score DS and a delta position DP. Convention (checked against Ensembl VEP SpliceAI output on both strands):

  * DP is a genomic offset on the plus strand from the VCF position, whatever the gene strand: the site is pos + DP.
  * An acceptor is placed on the first exon base (the base after the intronic AG); a donor on the last exon base
    (the base before the intronic GT). Annotated acceptor losses land on the first base of the exon and donor losses
    on its last base.

predict_product() turns those events into the most likely altered transcript of the canonical model:

  exon_skip         a native site is lost and no same-type site is gained: the exon is skipped
                    (GeneModel.skip_exon_consequence)
  cryptic_acceptor  a gained acceptor replaces the lost native acceptor of the same exon: exonic bases are lost
                    (gain inside the exon) or intronic bases are gained (gain upstream, in the intron)
  cryptic_donor     the same for donors (gain inside the exon: exonic bases lost; downstream in the intron: gained)
  pseudoexon        an acceptor gain and a donor gain in the same intron define a new exon, with no native loss
  ambiguous         a site gained near a native site of the same type that is not lost: the native and the cryptic
                    products are both possible (the fields describe the cryptic one), or conflicting events
  none              no event reaches the score threshold
  not_modelled      an event that cannot be modelled cleanly (a lone gain deep in an intron whose partner site lies
                    outside SpliceAI's window, a site in the first or last exon without a native partner, ...)

The variant allele is applied to the new transcript when it lies in a retained or gained segment. Intronic sequence
comes from seq_fn(chrom, start, end) -> plus-strand genomic sequence (1-based, inclusive), e.g. a wrapper around
Ensembl /sequence/region; without it the frame follows from the length and the stop codon is unknown.
"""
from .genes import revcomp, translate

KINDS = ("exon_skip", "cryptic_acceptor", "cryptic_donor", "pseudoexon", "ambiguous", "none", "not_modelled")
MIN_INTRON = 40          # shortest new intron accepted when a site moves into an intron
MAX_INTRON_GAIN = 250    # a lone intronic gain further than this from the native site is not paired with it
SITE_TOLERANCE = 3       # a loss within this many nt of an annotated site (alternative NAGNAG-type annotation)


def _blank():
    return {"kind": None, "exon": None, "site": None, "native_site": None, "new_site": None, "score": None,
            "mrna_delta_nt": None, "frame": None, "ptc_cds": None, "ptc_exon": None, "ptc_in_new_sequence": None,
            "nmd": None, "removed_fraction": None, "aa_first": None, "aa_last": None, "aa_inserted": None,
            "rna": None, "alternatives": [], "why": ""}


def _num(x):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    return None if x != x else x


def _events(detail):
    """(site, change, score, delta) for the four SpliceAI events, or None when the record is incomplete."""
    if not isinstance(detail, dict):
        return None
    out = []
    for site, change, ds, dp in (("acceptor", "gain", "DS_AG", "DP_AG"), ("acceptor", "loss", "DS_AL", "DP_AL"),
                                 ("donor", "gain", "DS_DG", "DP_DG"), ("donor", "loss", "DS_DL", "DP_DL")):
        s, p = _num(detail.get(ds)), _num(detail.get(dp))
        if s is None:
            return None
        out.append((site, change, s, None if p is None else int(p)))
    return out


class _Geometry:
    """Transcript-direction helpers on a GeneModel: u(g) = g * strand increases along the transcript."""

    def __init__(self, gm):
        self.gm = gm
        st = gm.strand
        self.st = st
        self.start5 = [s if st == 1 else e for s, e in gm.exons]   # first exon base (acceptor side)
        self.end3 = [e if st == 1 else s for s, e in gm.exons]     # last exon base (donor side)

    def u(self, g):
        return g * self.st

    def native_acceptor(self, g, tol=SITE_TOLERANCE):
        """1-based exon whose first base is g (exons 2..n), allowing a small offset; (exon, offset) or None."""
        best = None
        for i in range(1, self.gm.n_exons):
            o = self.u(g) - self.u(self.start5[i])
            if abs(o) <= tol and (best is None or abs(o) < abs(best[1])):
                best = (i + 1, o)
        return best

    def native_donor(self, g, tol=SITE_TOLERANCE):
        best = None
        for i in range(self.gm.n_exons - 1):
            o = self.u(g) - self.u(self.end3[i])
            if abs(o) <= tol and (best is None or abs(o) < abs(best[1])):
                best = (i + 1, o)
        return best

    def acceptor_partner(self, g):
        """Exon k whose acceptor a gained acceptor at g would replace: u(end of exon k-1) < u(g) <= u(end of exon k).
        Returns (k, 'exon'|'intron', n) with n the exonic bases lost or intronic bases gained, or None."""
        n = self.gm.n_exons
        for i in range(1, n):
            if self.u(self.end3[i - 1]) < self.u(g) <= self.u(self.end3[i]):
                d = self.u(g) - self.u(self.start5[i])
                return (i + 1, "exon", d) if d >= 0 else (i + 1, "intron", -d)
        return None

    def donor_partner(self, g):
        """Exon k whose donor a gained donor at g would replace: u(start of exon k) <= u(g) < u(start of exon k+1)."""
        n = self.gm.n_exons
        for i in range(n - 1):
            if self.u(self.start5[i]) <= self.u(g) < self.u(self.start5[i + 1]):
                d = self.u(self.end3[i]) - self.u(g)
                return (i + 1, "exon", d) if d >= 0 else (i + 1, "intron", -d)
        return None

    def intron_of(self, g):
        """Intron k (between exon k and k+1) holding g, else None."""
        for i in range(self.gm.n_exons - 1):
            if self.u(self.end3[i]) < self.u(g) < self.u(self.start5[i + 1]):
                return i + 1
        return None

    def exon_len(self, k):
        s, e = self.gm.exons[k - 1]
        return e - s + 1


def _minimal_change(pos, ref, alt):
    """Trim the shared prefix and suffix of a VCF allele: (lo, r, a) on the plus strand."""
    ref, alt = ref.upper(), alt.upper()
    k = 0
    while k < min(len(ref), len(alt)) and ref[k] == alt[k]:
        k += 1
    r, a, lo = ref[k:], alt[k:], pos + k
    j = 0
    while j < min(len(r), len(a)) and r[len(r) - 1 - j] == a[len(a) - 1 - j]:
        j += 1
    return lo, r[:len(r) - j], a[:len(a) - j]


class _Product:
    """The new transcript as edits on the reference: one removed transcript interval, or one inserted segment of
    genomic sequence after a transcript position, plus the variant allele where it lies in kept sequence."""

    def __init__(self, gm, geo, pos, ref, alt):
        self.gm, self.geo = gm, geo
        self.lo, self.r, self.a = _minimal_change(pos, ref, alt)

    # -- variant in kept exonic sequence --------------------------------------------------------------------
    def _variant_cds_edit(self, removed):
        """(c_lo, c_hi, bases, length change) replacing CDS bases c_lo..c_hi (transcript orientation) when the changed
        bases lie in kept CDS sequence; 'skip' when they lie only in introns, UTRs or the removed interval; None when
        they straddle an exon edge or the removed interval."""
        gm, lo, r, a = self.gm, self.lo, self.r, self.a
        if not r and not a:
            return "skip"
        gs = [lo + i for i in range(len(r))] if r else [lo - 1, lo]   # an insertion needs both flanking bases
        ts = [gm.g2tx(g) for g in gs]
        ex = [t for t in ts if t is not None]
        if not ex:
            return "skip"                     # intronic: handled with the inserted segment, if any
        if removed is not None:
            # exonic bases inside the removed interval are lost with it (intronic ones are spliced out anyway)
            inside = [removed[0] <= t <= removed[1] for t in ex]
            if all(inside):
                return "skip"
            if any(inside):
                return None
        if len(ex) != len(ts):
            return None                       # straddles an exon edge of kept sequence
        cs = [gm.g2cds(g) for g in gs]
        if all(c is None for c in cs):
            return "skip"                     # UTR
        if any(c is None for c in cs) or max(cs) - min(cs) + 1 != len(cs):
            return None
        bases = a if gm.strand == 1 else revcomp(a)
        if r:
            return min(cs), max(cs), bases, len(a) - len(r)
        return min(cs) + 1, min(cs), bases, len(a)     # empty span: insertion after min(cs)

    def _apply_to_segment(self, seq, s_lo, s_hi):
        """Apply the allele to plus-strand sequence of genomic [s_lo, s_hi] when it lies inside; None if it straddles."""
        lo, r, a = self.lo, self.r, self.a
        if r:
            hi = lo + len(r) - 1
            if hi < s_lo or lo > s_hi:
                return seq, False
            if lo < s_lo or hi > s_hi:
                return None, False
            i = lo - s_lo
            if seq[i:i + len(r)] != r:
                return None, False
            return seq[:i] + a + seq[i + len(r):], True
        if not a:
            return seq, False
        if s_lo < lo <= s_hi:
            i = lo - s_lo
            return seq[:i] + a + seq[i:], True
        return seq, False

    # -- consequence ------------------------------------------------------------------------------------------
    def consequence(self, removed=None, insert_after=None, insert_g=None, seq_fn=None, new_exons=None):
        """removed: transcript interval (t_lo, t_hi) dropped from the mRNA; insert_after: transcript position after
        which genomic interval insert_g = (g_lo, g_hi) (plus strand) is inserted. new_exons: list of
        (label, length) for the new transcript, for the NMD rule. Returns a partial result dict."""
        gm = self.gm
        res = {}
        s, e = gm.cds_start_tx, gm.cds_end_tx
        L = e - s + 1
        if removed is not None:
            t_lo, t_hi = removed
            n_change = -(t_hi - t_lo + 1)
            res["mrna_delta_nt"] = n_change
            res["rna"] = self._rna_del(t_lo, t_hi)
            if t_hi < s or t_lo > e:
                res.update(frame="non_coding", nmd=None, removed_fraction=0.0)
                return res
            if t_lo <= s + 2 and t_hi >= s:
                res.update(frame="start_loss", removed_fraction=None)
                return res
            c_lo, c_hi = max(t_lo, s) - s + 1, t_hi - s + 1      # c_hi may run past the stop codon into the 3' UTR
            ins_seq, ins_at = "", None
        else:
            t0 = insert_after
            g_lo, g_hi = insert_g
            n = g_hi - g_lo + 1
            res["mrna_delta_nt"] = n
            res["rna"] = self._rna_ins(t0, g_lo, g_hi)
            if t0 < s or t0 >= e:
                res.update(frame="non_coding", nmd=None, removed_fraction=0.0)
                return res
            if t0 < s + 2:
                res.update(frame="start_loss", removed_fraction=None)
                return res
            c0 = t0 - s + 1                                         # inserted after CDS base c0
            ins_seq, why_none = None, "no intronic sequence: stop codon not searched"
            if seq_fn is not None:
                try:
                    raw = seq_fn(gm.chrom, g_lo, g_hi)
                except Exception:
                    raw = None
                if isinstance(raw, str) and len(raw) == n:
                    raw, _ = self._apply_to_segment(raw.upper(), g_lo, g_hi)
                    if raw is not None:
                        ins_seq = raw if gm.strand == 1 else revcomp(raw)
                    else:
                        why_none = "variant overlaps the edge of the gained segment: stop codon not searched"
            c_lo, c_hi = c0 + 1, c0                                  # empty span: pure insertion
            n_change = n if ins_seq is None else len(ins_seq)
            res["mrna_delta_nt"] = n_change
            if ins_seq is None:
                frame = "in_frame" if n % 3 == 0 else "out_of_frame"
                res.update(frame=frame, ptc_cds=None, nmd=None, aa_first=c0 // 3 + 1,
                           aa_last=(gm.protein_length or L // 3 - 1) if frame == "out_of_frame" else None,
                           removed_fraction=1 - c0 / L if frame == "out_of_frame" else None,
                           note=why_none)
                return res
            ins_at = c0
        if not gm.cds_seq:
            frame = "in_frame" if n_change % 3 == 0 else "out_of_frame"
            res.update(frame=frame, nmd=None, note="no CDS sequence")
            return res
        # extended reference: CDS plus 3' UTR when the model has it (read-through after a frameshift)
        utr3 = getattr(gm, "utr3_seq", None)
        X = gm.cds_seq + (utr3.upper() if isinstance(utr3, str) else "")
        var = self._variant_cds_edit(removed)
        if var is None:
            res.update(frame=None, why_extra="variant straddles the edited segment")
            return res
        # build the new sequence; keep coordinates of the reference X
        edits = []
        if removed is not None:
            edits.append((c_lo, min(c_hi, len(X)), ""))
        else:
            edits.append((ins_at + 1, ins_at, ins_seq))
        var_dlen = 0
        if var != "skip":
            edits.append(var[:3])
            var_dlen = var[3]
        edits.sort(key=lambda x: (x[0], x[1]))
        for i in range(1, len(edits)):
            if edits[i][0] <= edits[i - 1][1]:
                res.update(frame=None, why_extra="overlapping edits")
                return res
        new, last = [], 0
        for a_, b_, sq in edits:
            new.append(X[last:a_ - 1])
            new.append(sq)
            last = max(last, b_)
        new.append(X[last:])
        new = "".join(new)
        first_changed = edits[0][0]
        delta = n_change + var_dlen                              # net change of the coding sequence
        # translate from the first changed codon
        k0 = (first_changed - 1) // 3
        prot = translate(new[k0 * 3:])
        k = prot.find("*")
        ptc = None if k < 0 else k0 * 3 + k * 3 + 1
        native_stop_new = (L - 2) + delta                        # where the native stop codon now starts
        stop_intact = (c_hi < L - 2) if removed is not None else (ins_at <= L - 3)
        if delta % 3 != 0:
            frame = "out_of_frame"
        elif stop_intact and ptc is not None and ptc < native_stop_new:
            frame = "in_frame_stop"
        else:
            frame, ptc = "in_frame", None
            if not stop_intact:
                res["note"] = "native stop codon removed: C-terminal extension"
        res["frame"] = frame
        ref_prot = gm.protein.rstrip("*") if gm.protein else ""
        new_prot = translate(new)
        stop_at = new_prot.find("*")
        new_prot = new_prot if stop_at < 0 else new_prot[:stop_at]
        a = 0
        while a < min(len(ref_prot), len(new_prot)) and ref_prot[a] == new_prot[a]:
            a += 1
        res["aa_first"] = a + 1
        if frame == "in_frame":
            b = 0
            while b < min(len(ref_prot), len(new_prot)) - a and ref_prot[-1 - b] == new_prot[-1 - b]:
                b += 1
            res["aa_last"] = len(ref_prot) - b
            res["aa_inserted"] = max(0, len(new_prot) - a - b)
            cds_removed = 0 if removed is None else max(0, min(c_hi, L) - c_lo + 1)
            res["removed_fraction"] = cds_removed / L
            res.update(ptc_cds=None, nmd=False)
            return res
        res["aa_last"] = len(ref_prot)
        res["removed_fraction"] = 1 - (first_changed - 1) / L
        res["ptc_cds"] = ptc
        if ptc is None:
            res.update(nmd=False, note="no stop codon before the end of the known sequence")
            return res
        # stop codon overlapping inserted intronic sequence (CDS positions ins_at+1 .. ins_at+len in the new numbering)
        res["ptc_in_new_sequence"] = (removed is None and ptc + 2 > ins_at and ptc <= ins_at + len(ins_seq))
        # NMD: same rule as GeneModel.nmd_for_ptc_cds, applied to the new exon structure. The rule measures the
        # distance from the stop codon to the last exon-exon junction; moving the stop codon by the shift of that
        # junction gives the same distance in reference coordinates.
        ptc_tx_new = s + ptc - 1
        if new_exons is not None and len(new_exons) >= 2:
            new_last_junction = sum(x[1] for x in new_exons[:-1])
            shift = new_last_junction - gm.last_junction_tx
            res["nmd"] = gm.nmd_for_ptc_cds(ptc - shift)
            cum = 0
            for lab, ln in new_exons:      # exon of the stop codon's first base, original numbering
                if cum < ptc_tx_new <= cum + ln:
                    res["ptc_exon"] = lab if isinstance(lab, int) else None
                    break
                cum += ln
        else:
            res["nmd"] = False if new_exons is not None else None
        return res

    # -- r. descriptions (c. numbering; deletions shifted 3' within the CDS) ---------------------------------
    def _c(self, t):
        return _c_label(self.gm, t)

    def _rna_del(self, t_lo, t_hi):
        gm = self.gm
        if not gm.coding:
            return None
        s = gm.cds_start_tx
        seq = gm.cds_seq
        if seq:
            # 3' rule: shift while the first deleted base equals the base after the deletion (both in the CDS)
            while t_lo >= s and t_hi + 1 - s < len(seq) and seq[t_lo - s] == seq[t_hi + 1 - s]:
                t_lo, t_hi = t_lo + 1, t_hi + 1
        return f"r.{self._c(t_lo)}del" if t_lo == t_hi else f"r.{self._c(t_lo)}_{self._c(t_hi)}del"

    def _intronic_label(self, g):
        geo = self.geo
        k = geo.intron_of(g)
        if k is None:
            return "?"
        up, down = geo.u(geo.end3[k - 1]), geo.u(geo.start5[k])
        ug = geo.u(g)
        if ug - up <= down - ug:
            t = self.gm.tx_cum[k]
            return f"{self._c(t)}+{ug - up}"
        t = self.gm.tx_cum[k] + 1
        return f"{self._c(t)}-{down - ug}"

    def _rna_ins(self, t0, g_lo, g_hi):
        if not self.gm.coding:
            return None
        a, b = (g_lo, g_hi) if self.gm.strand == 1 else (g_hi, g_lo)
        return f"r.{self._c(t0)}_{self._c(t0 + 1)}ins{self._intronic_label(a)}_{self._intronic_label(b)}"


def _exons_lengths(geo):
    return [[k + 1, geo.exon_len(k + 1)] for k in range(geo.gm.n_exons)]


def _cryptic(gm, geo, prod, site, k, where, n, g_new, seq_fn):
    """Consequence of exon k using a new site g_new of type `site` (where='exon': n exonic bases lost;
    'intron': n intronic bases gained)."""
    st = gm.strand
    exl = _exons_lengths(geo)
    t_first, t_last = gm.tx_cum[k - 1] + 1, gm.tx_cum[k]
    if where == "exon":
        if site == "acceptor":
            removed = (t_first, t_first + n - 1)
        else:
            removed = (t_last - n + 1, t_last)
        exl[k - 1][1] -= n
        return prod.consequence(removed=removed, new_exons=[tuple(x) for x in exl])
    # intronic gain
    if site == "acceptor":
        native = geo.start5[k - 1]
        g_lo, g_hi = (g_new, native - 1) if st == 1 else (native + 1, g_new)
        insert_after = gm.tx_cum[k - 1]
    else:
        native = geo.end3[k - 1]
        g_lo, g_hi = (native + 1, g_new) if st == 1 else (g_new, native - 1)
        insert_after = gm.tx_cum[k]
    exl[k - 1][1] += n
    return prod.consequence(insert_after=insert_after, insert_g=(g_lo, g_hi), seq_fn=seq_fn,
                            new_exons=[tuple(x) for x in exl])


def _new_intron_ok(geo, site, k, g_new):
    """Shortest-intron check when a site moves into an intron (the intron on the far side shrinks)."""
    if site == "acceptor":
        return geo.u(g_new) - geo.u(geo.end3[k - 2]) - 1 >= MIN_INTRON
    return geo.u(geo.start5[k]) - geo.u(g_new) - 1 >= MIN_INTRON


def _skip(gm, geo, k):
    sk = gm.skip_exon_consequence(k)
    out = {"mrna_delta_nt": -geo.exon_len(k)}
    if sk is None:
        return out
    out.update(frame=sk.get("frame"), nmd=sk.get("nmd"), ptc_cds=sk.get("ptc_cds"),
               removed_fraction=sk.get("removed_fraction"))
    s = gm.cds_start_tx
    t_first, t_last = gm.tx_cum[k - 1] + 1, gm.tx_cum[k]
    out["rna"] = (f"r.{_c_label(gm, t_first)}_{_c_label(gm, t_last)}del" if gm.coding else None)
    nb = sk.get("coding_bases_removed") or 0
    if gm.coding and nb > 0 and sk.get("frame") not in ("start_loss", "non_coding"):
        c_lo = max(t_first, s) - s + 1
        out["aa_first"] = (c_lo - 1) // 3 + 1
        plen = len(gm.protein.rstrip("*")) if gm.protein else gm.protein_length
        if sk.get("frame") == "in_frame":
            out["aa_last"] = (c_lo + nb - 2) // 3 + 1
        else:
            out["aa_last"] = plen
        ptc = sk.get("ptc_cds")
        if ptc is not None:
            out["ptc_exon"] = gm.exon_of_cds(ptc) if ptc < c_lo else gm.exon_of_cds(ptc + nb)
            out["ptc_in_new_sequence"] = False
    return out


def _c_label(gm, t):
    s, e = gm.cds_start_tx, gm.cds_end_tx
    if t < s:
        return f"-{s - t}"
    if t > e:
        return f"*{t - e}"
    return str(t - s + 1)


def predict_product(gm, pos, ref, alt, detail, seq_fn=None, likely=0.2):
    """Most likely altered transcript for a variant, from SpliceAI's per-event scores (see module docstring).

    gm: GeneModel; pos/ref/alt: VCF allele (GRCh38, plus strand); detail: dict with DS_AG, DS_AL, DS_DG, DS_DL and
    DP_AG, DP_AL, DP_DG, DP_DL; seq_fn(chrom, start, end) -> plus-strand genomic sequence (optional); likely: score
    at which an event is taken as real.

    Returns a dict: kind, exon (affected exon, 1-based, transcript order; for a pseudoexon the intron it sits in),
    site, native_site / new_site (genomic), score, mrna_delta_nt (negative: exonic bases lost; positive: intronic
    bases gained), frame ('in_frame' | 'in_frame_stop' | 'out_of_frame' | 'start_loss' | 'non_coding'), ptc_cds (CDS coordinate of the new stop codon in
    the new transcript), ptc_exon (original exon numbering), ptc_in_new_sequence, nmd (True/False/None, by the
    GeneModel rule), removed_fraction (as in GeneModel.skip_exon_consequence), aa_first / aa_last (altered residues
    of the reference protein), aa_inserted, rna (r. description in c. numbering), alternatives, why.
    """
    res = _blank()
    if gm is None or not getattr(gm, "coding", False):
        res.update(kind="not_modelled", why="no coding gene model")
        return res
    ev = _events(detail)
    try:
        pos = int(pos)
    except (TypeError, ValueError):
        ev = None
    if ev is None or not isinstance(ref, str) or not isinstance(alt, str):
        res.update(kind="not_modelled", why="SpliceAI scores or allele missing")
        return res
    top = max(x[2] for x in ev)
    res["score"] = top
    if top < likely:
        res.update(kind="none", why=f"all SpliceAI events < {likely:g} (max {top:.2f})")
        return res
    geo = _Geometry(gm)
    prod = _Product(gm, geo, pos, ref, alt)
    strong = {(x[0], x[1]): x for x in ev if x[2] >= likely and x[3] is not None}

    # native losses
    losses = {}
    for site in ("acceptor", "donor"):
        x = strong.get((site, "loss"))
        if x is None:
            continue
        g = pos + x[3]
        hit = geo.native_acceptor(g) if site == "acceptor" else geo.native_donor(g)
        losses[site] = (hit[0], hit[1], x[2], g) if hit else (None, None, x[2], g)

    # gains and their partner exon
    gains = {}
    for site in ("acceptor", "donor"):
        x = strong.get((site, "gain"))
        if x is None:
            continue
        g = pos + x[3]
        part = geo.acceptor_partner(g) if site == "acceptor" else geo.donor_partner(g)
        gains[site] = (part, x[2], g)

    # 1. a gain replacing the lost native site of the same type
    pairs = []
    for site in ("acceptor", "donor"):
        if site in losses and site in gains and losses[site][0] is not None and gains[site][0] is not None:
            k_loss = losses[site][0]
            (k, where, n), ds_gain, g_new = gains[site]
            if k == k_loss and n > 0:
                pairs.append((min(ds_gain, losses[site][2]), site, k, where, n, g_new))
    if pairs:
        pairs.sort(reverse=True)
        sc, site, k, where, n, g_new = pairs[0]
        if where == "intron" and not _new_intron_ok(geo, site, k, g_new):
            res.update(kind="not_modelled", exon=k, site=site, new_site=g_new,
                       why=f"gained {site} would leave an intron shorter than {MIN_INTRON} nt")
            return res
        c = _cryptic(gm, geo, prod, site, k, where, n, g_new, seq_fn)
        res.update(c)
        res.update(kind=f"cryptic_{site}", exon=k, site=site, new_site=g_new, score=sc,
                   native_site=geo.start5[k - 1] if site == "acceptor" else geo.end3[k - 1])
        moved = f"{n} exonic nt lost" if where == "exon" else f"{n} intronic nt gained"
        res["why"] = (f"{site} gain (DS {gains[site][1]:.2f}) replaces the lost native {site} of exon {k} "
                      f"(DS {losses[site][2]:.2f}): {moved}; {res.get('frame')}"
                      + (f", stop at c.{res['ptc_cds']} (new numbering)" if res.get("ptc_cds") else "")
                      + (f", NMD {res['nmd']}" if res.get("nmd") is not None else ""))
        if len(pairs) > 1:
            res["alternatives"].append({"kind": f"cryptic_{pairs[1][1]}", "exon": pairs[1][2], "score": pairs[1][0]})
        skip = _skip(gm, geo, k)
        res["alternatives"].append(dict(kind="exon_skip", exon=k, frame=skip.get("frame"), nmd=skip.get("nmd")))
        _finish(res, c)
        return res

    # 2. native loss without a same-type gain: exon skipping
    mapped = {s_: v for s_, v in losses.items() if v[0] is not None}
    if mapped:
        exons = {v[0] for v in mapped.values()}
        site, v = max(mapped.items(), key=lambda kv: kv[1][2])
        k = v[0]
        note = ""
        if len(exons) > 1:
            other = [s_ for s_ in mapped if s_ != site][0]
            note = f"; {other} loss maps to exon {mapped[other][0]} (weaker)"
        if v[1]:
            note += f"; lost site {v[1]:+d} nt from the annotated {site}"
        if gains:
            note += "; unpaired " + ", ".join(f"{s_} gain DS {g_[1]:.2f}" for s_, g_ in gains.items())
        sk = _skip(gm, geo, k)
        res.update(sk)
        res.update(kind="exon_skip", exon=k, site=site, native_site=v[3], score=v[2])
        res["why"] = (f"{site} loss (DS {v[2]:.2f}) at exon {k} without a same-type gain: exon {k} skipped "
                      f"({-sk['mrna_delta_nt']} nt); {sk.get('frame')}"
                      + (f", NMD {sk['nmd']}" if sk.get("nmd") is not None else "") + note)
        if len(exons) > 1:
            res["alternatives"].append({"kind": "exon_skip", "exon": mapped[other][0]})
        _finish(res, sk)
        return res
    if losses:
        site, v = max(losses.items(), key=lambda kv: kv[1][2])
        if not gains:
            res.update(kind="not_modelled", site=site, native_site=v[3], score=v[2],
                       why=f"{site} loss (DS {v[2]:.2f}) at {v[3]} is not a site of the canonical transcript")
            return res

    # 3. gains without a native loss
    acc, don = gains.get("acceptor"), gains.get("donor")
    if acc and don:
        ka, kd = geo.intron_of(acc[2]), geo.intron_of(don[2])
        if ka is not None and ka == kd and geo.u(don[2]) >= geo.u(acc[2]):
            k = ka
            a_g, d_g = acc[2], don[2]
            g_lo, g_hi = (a_g, d_g) if gm.strand == 1 else (d_g, a_g)
            up_intron = geo.u(a_g) - geo.u(geo.end3[k - 1]) - 1
            down_intron = geo.u(geo.start5[k]) - geo.u(d_g) - 1
            if min(up_intron, down_intron) < MIN_INTRON:
                res.update(kind="not_modelled", exon=k,
                           why=f"acceptor and donor gains in intron {k} would leave an intron < {MIN_INTRON} nt")
                return res
            exl = [tuple(x) for x in _exons_lengths(geo)]
            new_exons = exl[:k] + [("pseudoexon", g_hi - g_lo + 1)] + exl[k:]
            c = prod.consequence(insert_after=gm.tx_cum[k], insert_g=(g_lo, g_hi), seq_fn=seq_fn, new_exons=new_exons)
            res.update(c)
            sc = min(acc[1], don[1])
            res.update(kind="pseudoexon", exon=k, site="intron", new_site=(a_g, d_g), score=sc)
            res["why"] = (f"acceptor gain (DS {acc[1]:.2f}) and donor gain (DS {don[1]:.2f}) define a "
                          f"{g_hi - g_lo + 1}-nt pseudoexon in intron {k}; {res.get('frame')}"
                          + (f", NMD {res['nmd']}" if res.get("nmd") is not None else ""))
            _finish(res, c)
            return res
    cands = []
    for site, g_ in gains.items():
        part, ds, g_new = g_
        if part is None:
            continue
        k, where, n = part
        if n <= 0:
            continue                          # the gain is the native site itself: nothing changes
        if where == "intron" and (n > MAX_INTRON_GAIN or not _new_intron_ok(geo, site, k, g_new)):
            continue
        cands.append((ds, site, k, where, n, g_new))
    if not cands:
        best = max(gains.items(), key=lambda kv: kv[1][1]) if gains else None
        if best is None:
            res.update(kind="not_modelled", why="events do not map to the canonical transcript")
            return res
        if all(g_[0] is not None and g_[0][2] == 0 for g_ in gains.values()):
            site, (part, ds, g_new) = best
            res.update(kind="none", site=site, new_site=g_new, score=ds,
                       why=f"{site} gain (DS {ds:.2f}) falls on the native {site} of exon {part[0]}: native product")
            return res
        site, (part, ds, g_new) = best
        where = (f"in the {'first' if site == 'acceptor' else 'last'} exon or beyond, with no native {site} to replace"
                 if part is None else f"{part[2]} nt from the native {site} of exon {part[0]}")
        res.update(kind="not_modelled", site=site, new_site=g_new, score=ds,
                   why=f"lone {site} gain (DS {ds:.2f}) {where}; partner site for a new exon not in SpliceAI's window")
        return res
    cands.sort(reverse=True)
    ds, site, k, where, n, g_new = cands[0]
    c = _cryptic(gm, geo, prod, site, k, where, n, g_new, seq_fn)
    res.update(c)
    res.update(kind="ambiguous", exon=k, site=site, new_site=g_new, score=ds,
               native_site=geo.start5[k - 1] if site == "acceptor" else geo.end3[k - 1])
    moved = f"{n} exonic nt lost" if where == "exon" else f"{n} intronic nt gained"
    res["why"] = (f"{site} gain (DS {ds:.2f}) near exon {k} without loss of the native {site}: native and cryptic "
                  f"products both possible; cryptic product: {moved}, {res.get('frame')}"
                  + (f", NMD {res['nmd']}" if res.get("nmd") is not None else ""))
    res["alternatives"].append({"kind": "native", "exon": k})
    if len(cands) > 1:
        res["alternatives"].append({"kind": f"cryptic_{cands[1][1]}", "exon": cands[1][2], "score": cands[1][0]})
    _finish(res, c)
    return res


class EnsemblSequence:
    """seq_fn for predict_product: plus-strand GRCh38 sequence from Ensembl /sequence/region, fetched in aligned
    blocks and kept in the tocayo SQLite cache (namespace 'genome_block') when one is given."""

    def __init__(self, cache=None, block=4000, log=None):
        self.cache, self.block, self.log, self.mem = cache, block, log, {}

    def _block(self, chrom, b):
        key = f"{chrom}:{b * self.block + 1}..{(b + 1) * self.block}"
        if key in self.mem:
            return self.mem[key]
        seq = None
        if self.cache is not None:
            seq = (self.cache.get_many("genome_block", [key]).get(key) or {}).get("seq")
        if seq is None:
            from . import rest
            r = rest.request("/sequence/region/human", {"regions": [key + ":1"]}, log=self.log)
            if not isinstance(r, list) or not r or not r[0].get("seq"):
                return None
            seq = r[0]["seq"].upper()
            if self.cache is not None:
                self.cache.put_many("genome_block", {key: {"seq": seq}})
        self.mem[key] = seq
        return seq

    def __call__(self, chrom, start, end):
        b0, b1 = (start - 1) // self.block, (end - 1) // self.block
        parts = [self._block(chrom, b) for b in range(b0, b1 + 1)]
        if any(p is None for p in parts):
            return None
        off = start - (b0 * self.block + 1)
        seq = "".join(parts)[off:off + end - start + 1]
        return seq if len(seq) == end - start + 1 else None


def _finish(res, c):
    extra = [c.get(k) for k in ("note", "why_extra") if c.get(k)]
    for k in ("note", "why_extra"):
        res.pop(k, None)
    if extra:
        res["why"] += "; " + "; ".join(extra)
