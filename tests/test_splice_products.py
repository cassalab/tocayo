"""Offline tests for tocayo.splice_products (no network). Run: python -m pytest tests/  or  python tests/test_splice_products.py

The toy gene is built on a synthetic genome so every product can be checked against an independent oracle that
splices the mutant genome, translates it and applies the 50-nt NMD rule. The minus-strand copy is the exact
mirror image of the plus-strand one and must give the same products.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from tocayo import splice_products
from tocayo.genes import GeneModel, translate
from tocayo.splice_products import predict_product

MIRROR = 1001          # minus-strand copy: genomic position p -> MIRROR - p
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
EXONS = [(101, 160), (301, 362), (501, 620), (761, 900)]   # plus strand, transcript order
# transcript: exon 1 = 30 nt 5' UTR + c.1-30; exon 2 = c.31-92; exon 3 = c.93-212; exon 4 = c.213-258 + 3' UTR
# last exon-exon junction at transcript position 242; the CDS starts at transcript position 31


def _plus_genome():
    codons = ["GCC"] * 86                   # GCC repeats: no stop codon in any frame
    codons[0] = "ATG"
    codons[30] = "TAC"                      # c.91-93
    codons[31] = "GCG"                      # c.94-96 (c.95C>A makes an AG at c.95-96)
    codons[32] = "CCC"                      # c.97-99
    codons[44], codons[45] = "GTA", "AGC"   # c.133-138: TAA in the frame read after losing 1 (or 4) nt
    codons[49], codons[50] = "GCT", "GAA"   # c.148-153: TGA in the frame read after gaining 1 (or 7) nt
    codons[85] = "TAA"
    cds = "".join(codons)
    filler = "CATTCAACCATCCTTCTCCAC"        # intronic filler without AG or GT
    g = ["N"] + [filler[i % len(filler)] for i in range(1, 1001)]
    tx = "CCCACCCTCACCCACCCTCACCCACCCACC" + cds + "CAC" * 40
    i = 0
    for s, e in EXONS:
        for p in range(s, e + 1):
            g[p] = tx[i]
            i += 1
        g[e + 1], g[e + 2] = "G", "T"
        g[s - 2], g[s - 1] = "A", "G"
    for j, b in enumerate("GTCCGCAGT"):     # intron 2 starts GTCCGCA|GT: a second donor 7 nt downstream
        g[363 + j] = b
    g[678], g[679], g[702], g[703] = "A", "G", "G", "T"   # possible 22-nt exon 680-701 in intron 3
    return "".join(g), cds


GENOME, CDS = _plus_genome()


def toy(strand):
    """(GeneModel, seq_fn, position map, base map) for the plus-strand gene or its mirror image."""
    d = {"gene": "TOY", "gene_id": "G", "chrom": "1", "canonical": "T1", "protein_length": 85, "cds_seq": CDS}
    if strand == 1:
        d.update(strand=1, exons=[list(x) for x in EXONS], tl_start=131, tl_end=806)
        genome = GENOME
        return GeneModel(d), (lambda c, s, e: genome[s:e + 1]), (lambda p: p), (lambda b: b)
    d.update(strand=-1, exons=[[MIRROR - e, MIRROR - s] for s, e in EXONS], tl_start=MIRROR - 806, tl_end=MIRROR - 131)
    genome = "N" + "".join(COMP[GENOME[MIRROR - p]] for p in range(1, 1001))
    return GeneModel(d), (lambda c, s, e: genome[s:e + 1]), (lambda p: MIRROR - p), (lambda b: COMP[b])


def detail(strand, **kw):
    """SpliceAI record; DP values are given for the plus-strand gene and mirrored for the minus-strand one."""
    out = {k: 0 for k in ("DS_AG", "DS_AL", "DS_DG", "DS_DL", "DP_AG", "DP_AL", "DP_DG", "DP_DL")}
    out.update(kw)
    return {k: (v * strand if k.startswith("DP") else v) for k, v in out.items()}


def oracle(new_exons_plus, pos, alt):
    """Splice the mutant plus-strand genome with the given exons, translate from the native start codon, and
    return (ptc_cds, nmd) by the 50-nt rule. Independent of the module's coordinate arithmetic."""
    g = GENOME[:pos] + alt + GENOME[pos + 1:]
    mrna = "".join(g[s:e + 1] for s, e in new_exons_plus)
    prot = translate(mrna[30:])
    k = prot.find("*")
    ptc = 3 * k + 1
    last_junction = sum(e - s + 1 for s, e in new_exons_plus[:-1])
    return ptc, last_junction - (30 + ptc) >= 50


def test_toy_reference():
    gm, _, _, _ = toy(1)
    assert gm.cds_start_tx == 31 and gm.last_junction_tx == 242 and gm.protein == translate(CDS)
    assert translate(CDS).find("*") == 85


def test_no_event():
    for strand in (1, -1):
        gm, seq, P, B = toy(strand)
        r = predict_product(gm, P(503), B("C"), B("A"), detail(strand, DS_AG=0.1, DP_AG=2))
        assert r["kind"] == "none" and r["frame"] is None


def test_exon_skip_reuses_gene_model():
    # intron 2 +1 G>C: donor of exon 2 lost (pos + DP_DL = last base of exon 2), no gain -> exon 2 skipped
    for strand in (1, -1):
        gm, seq, P, B = toy(strand)
        r = predict_product(gm, P(363), B("G"), B("C"), detail(strand, DS_DL=0.9, DP_DL=-1), seq_fn=seq)
        sk = gm.skip_exon_consequence(2)
        assert r["kind"] == "exon_skip" and r["exon"] == 2 and r["mrna_delta_nt"] == -62
        assert (r["frame"], r["nmd"], r["ptc_cds"]) == (sk["frame"], sk["nmd"], sk["ptc_cds"]) == ("out_of_frame", True, 88)
        assert r["ptc_exon"] == 3 and r["aa_first"] == 11 and r["rna"] == "r.31_92del"
        assert (r["ptc_cds"], r["nmd"]) == oracle([EXONS[0], EXONS[2], EXONS[3]], 363, "C")


def test_exonic_cryptic_acceptor():
    # c.95C>A creates an AG at c.95-96: the new acceptor (first exon base c.97) replaces the native one of exon 3,
    # removing c.93-96 (4 nt, written 3'-shifted as r.94_97del); the -1 frame meets TAA at c.134 -> c.130 in the
    # new transcript, 78 nt before the last junction -> NMD
    for strand in (1, -1):
        gm, seq, P, B = toy(strand)
        d = detail(strand, DS_AG=0.8, DP_AG=2, DS_AL=0.5, DP_AL=-2)
        r = predict_product(gm, P(503), B("C"), B("A"), d)
        assert r["kind"] == "cryptic_acceptor" and r["exon"] == 3
        assert r["new_site"] == P(505) and r["native_site"] == P(501)
        assert r["mrna_delta_nt"] == -4 and r["frame"] == "out_of_frame" and r["rna"] == "r.94_97del"
        assert r["ptc_cds"] == 130 and r["ptc_exon"] == 3 and r["nmd"] is True
        assert r["aa_first"] == 32 and r["aa_last"] == 85
        assert (r["ptc_cds"], r["nmd"]) == oracle([EXONS[0], EXONS[1], (505, 620), EXONS[3]], 503, "A")
        assert any(a["kind"] == "exon_skip" and a["exon"] == 3 for a in r["alternatives"])


def test_intronic_cryptic_donor_with_sequence():
    # intron 2 +1 G>C loses the donor of exon 2; a donor 7 nt downstream (GT at +8/+9) is used: 7 intronic nt
    # gained. The variant lies in the gained segment and must be applied: with the reference G the first new
    # codon would be TAG (stop at c.91); with C it is TAC and the +1 frame stops at TGA c.150 -> c.157, NMD.
    for strand in (1, -1):
        gm, seq, P, B = toy(strand)
        d = detail(strand, DS_DG=0.7, DP_DG=6, DS_DL=0.9, DP_DL=-1)
        r = predict_product(gm, P(363), B("G"), B("C"), d, seq_fn=seq)
        assert r["kind"] == "cryptic_donor" and r["exon"] == 2 and r["new_site"] == P(369)
        assert r["mrna_delta_nt"] == 7 and r["frame"] == "out_of_frame" and r["rna"] == "r.92_93ins92+1_92+7"
        assert r["ptc_cds"] == 157 and r["ptc_exon"] == 3 and r["nmd"] is True and r["ptc_in_new_sequence"] is False
        assert (r["ptc_cds"], r["nmd"]) == oracle([EXONS[0], (301, 369), EXONS[2], EXONS[3]], 363, "C")
        assert oracle([EXONS[0], (301, 369), EXONS[2], EXONS[3]], 363, "G")[0] == 91   # allele not applied
        # without sequence: frame from the length only, stop codon and NMD unknown
        r0 = predict_product(gm, P(363), B("G"), B("C"), d)
        assert r0["kind"] == "cryptic_donor" and r0["frame"] == "out_of_frame"
        assert r0["ptc_cds"] is None and r0["nmd"] is None and r0["mrna_delta_nt"] == 7


def test_ambiguous_gain_without_native_loss():
    for strand in (1, -1):
        gm, seq, P, B = toy(strand)
        r = predict_product(gm, P(503), B("C"), B("A"), detail(strand, DS_AG=0.6, DP_AG=2, DS_AL=0.05, DP_AL=-2))
        assert r["kind"] == "ambiguous" and r["site"] == "acceptor" and r["exon"] == 3
        assert r["mrna_delta_nt"] == -4 and r["frame"] == "out_of_frame" and r["nmd"] is True
        assert {"kind": "native", "exon": 3} in r["alternatives"]


def test_pseudoexon_and_lone_deep_gain():
    for strand in (1, -1):
        gm, seq, P, B = toy(strand)
        ref = GENOME[690]
        alt = "A" if ref != "A" else "C"
        d = detail(strand, DS_AG=0.6, DP_AG=-10, DS_DG=0.7, DP_DG=11)
        r = predict_product(gm, P(690), B(ref), B(alt), d, seq_fn=seq)
        assert r["kind"] == "pseudoexon" and r["exon"] == 3 and r["mrna_delta_nt"] == 22
        assert r["frame"] == "out_of_frame" and r["rna"] == "r.212_213ins212+60_213-60"
        # a lone donor gain 81 nt into intron 3: an extension of exon 3 that competes with the intact native donor
        r1 = predict_product(gm, P(690), B(ref), B(alt), detail(strand, DS_DG=0.7, DP_DG=11), seq_fn=seq)
        assert r1["kind"] == "ambiguous" and r1["exon"] == 3 and r1["mrna_delta_nt"] == 81
        # the same gain beyond the pairing distance has no partner site in SpliceAI's window -> not modelled
        old = splice_products.MAX_INTRON_GAIN
        splice_products.MAX_INTRON_GAIN = 50
        try:
            r2 = predict_product(gm, P(690), B(ref), B(alt), detail(strand, DS_DG=0.7, DP_DG=11), seq_fn=seq)
        finally:
            splice_products.MAX_INTRON_GAIN = old
        assert r2["kind"] == "not_modelled"


def test_deletion_over_acceptor_and_gain_on_native_site():
    gm, seq, P, B = toy(1)
    # deletion of the acceptor AG and the first exon base (g.499-501); the new acceptor at c.97 is used. The deleted
    # exonic base lies in the removed part of the exon, so the product is the same as for the SNV above.
    ref = GENOME[498:502]
    r = predict_product(gm, 498, ref, ref[0], detail(1, DS_AG=0.9, DP_AG=7, DS_AL=0.9, DP_AL=3), seq_fn=seq)
    assert r["kind"] == "cryptic_acceptor" and r["mrna_delta_nt"] == -4 and r["ptc_cds"] == 130 and r["nmd"] is True
    # a gain scored on the native acceptor itself leaves the native product
    r2 = predict_product(gm, 503, "C", "A", detail(1, DS_AG=0.5, DP_AG=-2))
    assert r2["kind"] == "none"


def test_sequence_blocks_from_cache():
    class FakeCache:   # stands in for rest.Cache: blocks of 100 nt, no network
        def __init__(self):
            self.d = {f"1:{b * 100 + 1}..{(b + 1) * 100}": {"seq": GENOME[b * 100 + 1:(b + 1) * 100 + 1]} for b in range(10)}

        def get_many(self, ns, keys):
            return {k: self.d[k] for k in keys if k in self.d}

        def put_many(self, ns, items):
            self.d.update(items)

    sq = splice_products.EnsemblSequence(cache=FakeCache(), block=100)
    assert sq("1", 95, 310) == GENOME[95:311]
    gm, seq, P, B = toy(1)
    d = detail(1, DS_DG=0.7, DP_DG=6, DS_DL=0.9, DP_DL=-1)
    assert predict_product(gm, 363, "G", "C", d, seq_fn=sq)["ptc_cds"] == 157


def test_in_frame_exon_skip_and_cryptic_in_utr():
    gm, seq, P, B = toy(1)
    # exon 3 (c.93-212, 120 nt) skipped in frame: codons 31 (c.91-93) to 71 (c.211-213) are touched
    r = predict_product(gm, 499, "A", "G", detail(1, DS_AL=0.95, DP_AL=2))
    assert r["kind"] == "exon_skip" and r["exon"] == 3 and r["frame"] == "in_frame" and r["nmd"] is False
    assert (r["aa_first"], r["aa_last"]) == (31, 71)
    # a donor gain in the 3' UTR of the last exon has no native donor to replace
    r2 = predict_product(gm, 850, GENOME[850], "T" if GENOME[850] != "T" else "A", detail(1, DS_DG=0.5, DP_DG=5))
    assert r2["kind"] == "not_modelled"


if __name__ == "__main__":
    n = 0
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            f()
            n += 1
    print(f"{n} tests passed")
