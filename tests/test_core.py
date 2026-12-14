"""Offline unit tests (no network). Run: python -m pytest tests/  or  python tests/test_core.py"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from tocayo import clinvar_kb, context, inputs
from tocayo.aa import grantham
from tocayo.evidence import acmg_svi
from tocayo.genes import GeneModel, translate


def toy_model():
    """Plus-strand gene, exons 100-159 (60 nt), 200-239 (40), 300-329 (30), 400-499 (100).
    CDS starts at 130 (transcript position 31) and is 126 nt (ATG + 40 Ala + stop), ending at 425 in exon 4."""
    cds = "ATG" + "GCT" * 40 + "TAA"
    d = {"gene": "TOY", "gene_id": "G", "chrom": "1", "strand": 1, "canonical": "T1",
         "exons": [[100, 159], [200, 239], [300, 329], [400, 499]], "tl_start": 130, "tl_end": 425,
         "protein_length": 41, "cds_seq": cds,
         "pc_cds": [[[130, 159], [200, 239], [300, 329], [400, 425]], [[130, 159], [300, 329], [400, 425]]]}
    return GeneModel(d)


def test_translate():
    assert translate("ATGGCTTAA") == "MA*"


def test_grantham():
    assert grantham("Leu", "Ile") == 5 and grantham("Cys", "Trp") == 215 and grantham("Ala", "Ala") == 0


def test_left_align():
    # reference ...GATTTTTG...: deleting one T anywhere in the run normalises to the leftmost position
    seq, start = "GGATTTTTGC", 100
    assert inputs._left_align(106, "TT", "T", seq, start) == (102, "AT", "A")
    # duplication of a G after GG -> anchored before the run
    assert inputs._left_align(101, "G", "GG", "AGGGT", 100) == (100, "A", "AG")


def test_resolve_genomic_forms():
    out = inputs.resolve(["chr17:43057062:T:C", "17-43057062-T-C", "17:g.43057062T>C"], cache=None, normalize_indels=False)
    assert {o[1] for o in out} == {"17-43057062-T-C"}


def test_hgvs_parse():
    df = pd.DataFrame({"Name": ["NM_007294.4(BRCA1):c.5266dup (p.Gln1756fs)", "NM_000314.8(PTEN):c.333G>C (p.Trp111Cys)",
                                "NM_000546.6(TP53):c.376-2A>C", "NM_000251.3(MSH2):c.1A>G (p.Met1Val)",
                                "NM_000059.4(BRCA2):c.2143G>T (p.Gly715Ter)", "NM_000527.5(LDLR):c.90C>T (p.Asn30=)"],
                       "GeneSymbol": ["BRCA1", "PTEN", "TP53", "MSH2", "BRCA2", "LDLR"]})
    out = clinvar_kb.parse_hgvs(df)
    assert list(out["consequence"]) == ["frameshift", "missense", "canonical_splice", "start_lost", "nonsense", "synonymous"]
    assert out.loc[1, "protein_position"] == 111 and out.loc[1, "alt_aa"] == "Cys"


def test_nmd_rule():
    gm = toy_model()
    # last exon junction = end of exon 3 in transcript coordinates = 60 + 40 + 30 = 130
    assert gm.last_junction_tx == 130
    # CDS starts at tx 31 (genomic 130). Codon 2 starts at tx 34: 130 - 34 >= 50 -> NMD
    assert gm.nmd_for_codon(2) is True
    # codon 30 starts at tx 31 + 87 = 118: 130 - 118 < 50 -> no NMD
    assert gm.nmd_for_codon(30) is False


def test_splice_site_and_skip():
    gm = toy_model()
    assert gm.splice_site(160) == (1, "donor", 1)
    assert gm.splice_site(199) == (2, "acceptor", -1)
    sk = gm.skip_exon_consequence(2)  # 40 coding bases: out of frame
    assert sk["frame"] == "out_of_frame"
    sk3 = gm.skip_exon_consequence(3)  # 30 coding bases: in frame
    assert sk3["frame"] == "in_frame" and sk3["removed_aa"] == 10


def test_pvs1_nonsense_nmd():
    r = {"consequence": "nonsense", "gene": "G", "nmd_predicted": True, "ptc_residue": 10, "removed_fraction": 0.9,
         "g_isoform_frac": 1.0, "annotated": False}
    gt = pd.DataFrame({"hi_score": [3]}, index=["G"])
    ev = acmg_svi.evaluate(r, acmg_svi.DEFAULTS, {"gene_table": gt})
    assert any(e.code == "PVS1" and e.applied and e.points == 8 for e in ev)


def test_pvs1_requires_mechanism():
    r = {"consequence": "nonsense", "gene": "G", "nmd_predicted": True, "ptc_residue": 10, "annotated": False}
    gt = pd.DataFrame({"hi_score": [None], "lof_plp": [0], "lof_blb": [5], "lof_vus": [5], "lof_plp_share": [0.0]}, index=["G"])
    ev = acmg_svi.evaluate(r, acmg_svi.DEFAULTS, {"gene_table": gt})
    assert not any(e.code.startswith("PVS1") and e.applied for e in ev)


def test_ps1_pm5_and_pp3():
    nb_p = {"nb_id": "x", "cls": "P", "stars": 2, "variation_id": "1", "hgvs_p": "p.Arg10Trp", "nb_alt_aa": "Trp", "spliceai": 0.0}
    nb_lp = {"nb_id": "y", "cls": "LP", "stars": 1, "variation_id": "2", "hgvs_p": "p.Arg10Gln", "nb_alt_aa": "Gln", "spliceai": 0.0}
    base = {"consequence": "missense", "gene": "G", "annotated": True, "vep_in_gnomad": False, "vep_revel": 0.95, "vep_spliceai_max": 0.0}
    ev = acmg_svi.evaluate(dict(base, nb_same_aa=[nb_p], nb_diff_aa=[]), acmg_svi.DEFAULTS, {})
    codes = {e.code for e in ev if e.applied}
    assert {"PS1", "PP3_Strong", "PM2_Supporting"} <= codes
    ev = acmg_svi.evaluate(dict(base, nb_same_aa=[], nb_diff_aa=[nb_lp]), acmg_svi.DEFAULTS, {})
    assert "PM5_Supporting" in {e.code for e in ev if e.applied}
    # partner acting through splicing is not used
    ev = acmg_svi.evaluate(dict(base, nb_same_aa=[dict(nb_p, spliceai=0.8)], nb_diff_aa=[]), acmg_svi.DEFAULTS, {})
    assert not any(e.code.startswith("PS1") and e.applied for e in ev)


def test_combine_classes():
    from tocayo.evidence import Evidence
    c = acmg_svi.combine([Evidence("PVS1", True, 8, ""), Evidence("PM2_Supporting", True, 1, ""), Evidence("PP3", True, 1, "")], {})
    assert c["class"] == "Pathogenic" and c["points"] == 10
    c = acmg_svi.combine([Evidence("BA1", True, -99, "")], {})
    assert c["class"] == "Benign"


def test_left_align_window_exhausted():
    # repeat runs to the start of the fetched window: keep the input rather than emit an empty allele
    assert inputs._left_align(103, "AA", "A", "AAAAAC", 100) is None


def test_deletion_over_acceptor_is_splice():
    # deletion of 191-199 (anchor 190) removes acceptor -2/-1 of exon 2
    df = pd.DataFrame({"gene": ["TOY"], "chrom": ["1"], "pos": [190], "ref": ["CAAAAAAAAG"], "alt": ["C"]})
    out = context.add_geometry(df, {"TOY": toy_model()})
    assert out.loc[0, "g_splice_type"] == "acceptor" and out.loc[0, "g_splice_exon"] == 2


def test_skip_start_codon_exon_is_start_loss():
    sk = toy_model().skip_exon_consequence(1)
    assert sk["frame"] == "start_loss"
    r = {"consequence": "canonical_splice", "gene": "G", "annotated": False, "skip": sk, "g_splice_type": "donor",
         "next_met": None, "plp_before_next_met": None, "g_isoform_frac": 1.0}
    ev = acmg_svi.evaluate(r, acmg_svi.DEFAULTS, {"gene_table": pd.DataFrame({"hi_score": [3]}, index=["G"])})
    pv = [e for e in ev if e.code.startswith("PVS1")][0]
    assert pv.code == "PVS1_Supporting" and "start codon" in pv.reason


def test_inframe_skip_with_junction_stop():
    gm = toy_model()
    s = list(gm.cds_seq)
    s[69], s[100], s[101] = "T", "A", "A"  # last base of exon 2 + first two of exon 4 spell TAA once exon 3 is skipped
    gm.cds_seq = "".join(s)
    sk = gm.skip_exon_consequence(3)
    assert sk["frame"] == "in_frame_stop" and sk["ptc_cds"] == 70


FS_CDS = "ATG" "GCA" "GCA" "GCT" "AAG" "CAG" "CAG" "CAG" "CAG" "CAG" "CTT" "AAC" "CAG" "CAG" "TGA"  # MAAAKQQQQQLNQQ*


def fs_model(strand=1):
    """Two-exon gene with a 45 nt CDS: 24 nt in exon 1, 21 nt in exon 2. Plus strand: exons 100-129, 200-259,
    CDS g.106-129 + g.200-220. The minus-strand model is the mirror image (g -> 301 - g) with the same CDS."""
    if strand == 1:
        d = {"exons": [[100, 129], [200, 259]], "tl_start": 106, "tl_end": 220}
    else:
        d = {"exons": [[172, 201], [42, 101]], "tl_start": 81, "tl_end": 195}
    return GeneModel(dict(d, gene="FS", gene_id="G", chrom="1", strand=strand, canonical="T1", protein_length=14, cds_seq=FS_CDS))


def test_frameshift_ptc_plus_strand():
    gm = fs_model(1)
    # c.3_4insT: ATG T GCA GCA GCT AAG -> Cys2, stop codon TAA at codon 5 (p.Ala2CysfsTer4)
    assert gm.frameshift_ptc(108, "G", "GT") == (2, 5, 1)
    # c.5_6del: ATG GGC AGC TAA -> Gly2, stop at codon 4
    assert gm.frameshift_ptc(109, "GCA", "G") == (2, 4, -2)
    # c.27_28insA in exon 2: ... ACA GCT TAA -> Thr10, stop at codon 12 (p.Gln10ThrfsTer3)
    assert gm.frameshift_ptc(202, "G", "GA") == (10, 12, 1)
    # c.23_24del, the last two bases of exon 1: CCA GCA GCT TAA -> Pro8, stop at codon 11
    assert gm.frameshift_ptc(127, "CAG", "C") == (8, 11, -2)


def test_frameshift_ptc_minus_strand():
    gm = fs_model(-1)
    assert gm.g2cds(195) == 1 and gm.g2cds(81) == 45
    # same c.3_4insT: anchor is the genomic base of c.4 (complement C); the inserted T is read as A on the plus strand
    assert gm.frameshift_ptc(192, "C", "CA") == (2, 5, 1)
    # c.4_5del (genomic 191-192): ATG AGC AGC TAA
    assert gm.frameshift_ptc(190, "TGC", "T") == (2, 4, -2)
    # c.27_28insA: anchor = c.28 (genomic 98)
    assert gm.frameshift_ptc(98, "G", "GT") == (10, 12, 1)


def test_frameshift_ptc_readthrough():
    # c.5del: the new frame (GAG CAG CTA AGC ... TTA ACC AGC AGT GA) has no stop before the native CDS end
    assert fs_model(1).frameshift_ptc(109, "GC", "G") == (2, None, -1)
    assert fs_model(-1).frameshift_ptc(190, "TG", "T") == (2, None, -1)


def test_frameshift_ptc_exon_edge_repeat():
    # duplication of c.25 (first base of exon 2, C) written with an intronic anchor: same as c.25_26insC
    # -> CCA GCA GCT TAA: Pro9, stop at codon 12
    assert fs_model(1).frameshift_ptc(199, "T", "TC") == (9, 12, 1)
    # minus strand mirror: the left-aligned insertion lies between c.25 (g.101) and the intron (g.102)
    assert fs_model(-1).frameshift_ptc(101, "G", "GG") == (9, 12, 1)


def test_frameshift_ptc_outside_cds():
    gm = fs_model(1)
    assert gm.frameshift_ptc(103, "C", "CA") is None        # 5' UTR
    assert gm.frameshift_ptc(129, "G", "GA") is None        # insertion between the last exon base and the intron
    assert gm.frameshift_ptc(128, "AGT", "A") is None       # deletion runs from the exon into the intron
    assert gm.frameshift_ptc(108, "C", "CT") is None        # reference allele does not match the CDS
    gm.cds_seq = ""
    assert gm.frameshift_ptc(108, "G", "GT") is None        # no sequence


def test_query_frameshift_stop_from_sequence():
    """Without a VEP stop offset the stop codon is read from the sequence; read-through leaves it unknown."""
    q = pd.DataFrame({"gene": ["FS", "FS"], "chrom": ["1", "1"], "pos": [202, 109], "ref": ["G", "GC"], "alt": ["GA", "G"],
                      "consequence": ["frameshift", "frameshift"], "vep_protein_start": [None, None],
                      "vep_fs_ter_offset": [None, None], "vep_fs_start": [None, None], "cv_protein_position": [10, 2]})
    out = context.add_query_geometry(q, {"FS": fs_model(1)})
    assert out.loc[0, "ptc_residue"] == 12 and out.loc[0, "fs_first_altered"] == 10 and out.loc[0, "fs_ptc_exon"] == 2
    assert not out.loc[0, "fs_readthrough"] and out.loc[0, "nmd_predicted"] is False
    assert pd.isna(out.loc[1, "ptc_residue"]) and out.loc[1, "fs_readthrough"] and out.loc[1, "nmd_predicted"] is None


def test_start_codon_hits():
    # toy_model: start codon at g.130-132 (plus strand)
    df = pd.DataFrame({"gene": ["TOY"] * 5, "pos": [131, 133, 128, 129, 130],
                       "ref": ["T", "G", "AAG", "A", "A"], "alt": ["C", "A", "A", "AT", "AT"]})
    assert list(context.start_codon_hits(df, {"TOY": toy_model()})) == [True, False, True, False, True]


def test_gene_config_mechanism():
    r = {"consequence": "nonsense", "gene": "G", "nmd_predicted": True, "ptc_residue": 10, "annotated": False}
    gt = pd.DataFrame({"hi_score": [None], "lof_plp": [0], "lof_blb": [5], "lof_vus": [5], "lof_plp_share": [0.0]}, index=["G"])
    ev = acmg_svi.evaluate(r, acmg_svi.DEFAULTS, {"gene_table": gt, "gene_config": {"G": {"lof_mechanism": "established"}}})
    assert any(e.code == "PVS1" and e.applied for e in ev)


if __name__ == "__main__":
    n = 0
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            f()
            n += 1
    print(f"{n} tests passed")


def test_exons_within_deletion():
    gm = toy_model()
    # deletion g.190-245 (anchor at 189) removes exon 2 (200-239) entirely; exons 1 and 3 untouched
    ref = "N" * (245 - 189 + 1)
    assert context.exons_within(gm, 189, ref, "N") == [2]
    assert context.exons_within(gm, 189, "NN", "N") == []          # 1 bp deletion
    assert context.exons_within(gm, 150, "N" * 200, "N") == [2, 3]  # g.151-349: exons 2 and 3
    assert context.exons_within(gm, 150, "N", "NA") == []           # insertion
    sk = gm.skip_exon_consequence(2)
    if sk.get("ptc_cds") is not None:
        e = context._skip_ptc_exon(gm, sk)
        assert e != e or 3 <= e <= gm.n_exons                       # new stop lies downstream of the removed exon


# ------------------------------------------------------------------------------------------------
# full transcript sequence: read-through into the 3' UTR, stop-lost, in-frame indels and repeats
# ------------------------------------------------------------------------------------------------
UTR5 = "GGCACC"
# 3' UTR of fs_model (39 nt). Frame -1 relative to the CDS meets TAA at the 3rd codon; the native frame meets TAG at
# the 5th codon past the stop codon.
UTR3 = "CAACTAAGCGGCTAG" + "A" * 24


def fs_cdna_model(strand=1, utr3=UTR3, **extra):
    gm = fs_model(strand)
    return GeneModel(dict(gm.d, cdna_seq=UTR5 + FS_CDS + utr3, **extra))


def _mirror(g):
    return 301 - g  # fs_model(-1) is fs_model(1) mirrored


def _vcf_del(gm, c_lo, c_hi):
    """VCF allele deleting frame bases c_lo..c_hi (transcript orientation), anchored on the base to the left."""
    seq, n = gm._frame(True)
    lo, hi = sorted(gm.tx2g(gm.cds_start_tx + c - 1) for c in (c_lo, c_hi))
    ref = "".join(gm._frame_base(g, seq, n) for g in range(lo - 1, hi + 1))
    return lo - 1, ref, ref[0]


def _vcf_ins(gm, c, ins):
    """VCF allele inserting bases ins (transcript orientation) between frame bases c and c + 1."""
    seq, n = gm._frame(True)
    from tocayo.genes import revcomp
    if gm.strand == 1:
        g = gm.tx2g(gm.cds_start_tx + c - 1)
        b = gm._frame_base(g, seq, n)
        return g, b, b + ins
    g = gm.tx2g(gm.cds_start_tx + c)       # left genomic base is frame base c + 1
    b = gm._frame_base(g, seq, n)
    return g, b, b + revcomp(ins)


def test_cdna_validation():
    for st in (1, -1):
        gm = fs_cdna_model(st)
        assert gm.cdna_ok and gm.cdna_note is None and gm.utr3_seq == UTR3
    assert not fs_model(1).cdna_ok and fs_model(1).utr3_seq == ""
    bad_len = GeneModel(dict(fs_model(1).d, cdna_seq=UTR5 + FS_CDS + UTR3 + "A"))
    assert not bad_len.cdna_ok and bad_len.cdna_note.startswith("length differs") and bad_len.utr3_seq == ""
    bad_cds = GeneModel(dict(fs_model(1).d, cdna_seq="A" + UTR5[1:] + FS_CDS[:-1] + "C" + UTR3))
    assert not bad_cds.cdna_ok and bad_cds.cdna_note.startswith("CDS mismatch")
    bad_ver = fs_cdna_model(1, canonical_version="3", cdna_version=4)
    assert not bad_ver.cdna_ok and "version" in bad_ver.cdna_note
    assert fs_cdna_model(1, canonical_version="4", cdna_version=4).cdna_ok


def test_read_frame_readthrough():
    # c.5del: the new frame has no stop codon in the CDS (see test_frameshift_ptc_readthrough); in the 3' UTR it meets
    # GAC AAC TAA -> stop codon at residue 17, two codons past the native stop codon (residue 15)
    for st, allele in ((1, (109, "GC", "G")), (-1, (190, "TG", "T"))):
        gm = fs_cdna_model(st)
        assert gm.frameshift_ptc(*allele) == (2, None, -1)            # unchanged: CDS only
        x = gm.read_frame(*allele)
        assert (x["first_altered"], x["stop"], x["ext_codons"], x["nsd"], x["stop_in_cds"]) == (2, 17, 2, False, False)
        # poly(A) 3' UTR without a stop codon in that frame: non-stop decay
        x = fs_cdna_model(st, utr3="C" + "A" * 38).read_frame(*allele)
        assert x["stop"] is None and x["nsd"] is True and x["ext_codons"] is None
        # no cDNA: unknown
        x = fs_model(st).read_frame(*allele)
        assert x["stop"] is None and x["nsd"] is None and not x["utr_read"]
    # transcript annotated without a 3' UTR (ends at the stop codon): the mRNA end is unknown, so no NSD call
    gm = GeneModel(dict(fs_model(1).d, exons=[[100, 129], [200, 220]], cdna_seq=UTR5 + FS_CDS))
    assert gm.cdna_ok and gm.utr3_seq == ""
    x = gm.read_frame(109, "GC", "G")
    assert x["stop"] is None and x["nsd"] is None
    # a stop codon inside the CDS is read the same way as frameshift_ptc
    x = fs_cdna_model(1).read_frame(108, "G", "GT")
    assert (x["first_altered"], x["stop"], x["stop_in_cds"], x["ext_codons"], x["nsd"]) == (2, 5, True, None, False)


def test_read_frame_stop_lost():
    for st in (1, -1):
        gm = fs_cdna_model(st)
        g45 = gm.tx2g(gm.cds_start_tx + 44)                          # c.45, last base of the TGA stop codon
        ref = "A" if st == 1 else "T"
        alt = "G" if st == 1 else "C"
        # c.45A>G: TGA -> TGG (Trp), then CAA CTA AGC GGC TAG: 5 amino acids added, stop codon at residue 20
        x = gm.read_frame(g45, ref, alt)
        assert (x["first_altered"], x["stop"], x["ext_codons"], x["nsd"]) == (15, 20, 5, False)
        # in-frame deletion of the stop codon (c.43_45del): CAA CTA AGC GGC TAG -> 4 added, stop at residue 19
        x = gm.read_frame(*_vcf_del(gm, 43, 45))
        assert (x["first_altered"], x["stop"], x["ext_codons"], x["nsd"]) == (15, 19, 4, False)
        x = fs_cdna_model(st, utr3="C" + "A" * 38).read_frame(g45, ref, alt)
        assert x["stop"] is None and x["nsd"] is True
    assert fs_cdna_model(1).read_frame(220, "C", "G") is None          # reference mismatch


def test_inframe_change_repeat_both_strands():
    # FS_CDS c.13-33: AAG CAG CAG CAG CAG CAG CTT (Lys5, Gln6-10, Leu11); the CAG tract crosses the exon 1/2 junction
    # (c.24|c.25). Its maximal period-3 run is c.14-31 (AGC x 6 = CAG x 5 in codon phase).
    for st in (1, -1):
        for gm in (fs_cdna_model(st), fs_model(st)):                  # with and without the cDNA
            span = tuple(sorted(gm.tx2g(gm.cds_start_tx + c - 1) for c in (14, 31)))
            assert span == ((119, 206) if st == 1 else (_mirror(206), _mirror(119)))
            for allele in (_vcf_del(gm, 14, 16), _vcf_del(gm, 28, 30), _vcf_del(gm, 19, 21)):
                x = gm.inframe_change(*allele)
                assert (x["first_res"], x["last_res"], x["aa_delta"], x["within_exon"]) == (10, 10, -1, True)   # 3'-most Gln
                assert (x["repeat_unit"], x["repeat_copies"], (x["repeat_gstart"], x["repeat_gend"])) == ("CAG", 5, span)
            x = gm.inframe_change(*_vcf_ins(gm, 15, "CAG"))            # duplication of one CAG
            assert (x["first_res"], x["last_res"], x["aa_delta"], x["repeat_unit"], x["repeat_copies"]) == (10, 11, 1, "CAG", 5)
            x = gm.inframe_change(*_vcf_del(gm, 16, 21))               # two copies deleted
            assert (x["first_res"], x["last_res"], x["aa_delta"], x["repeat_copies"]) == (9, 10, -2, 5)


def test_inframe_change_other_cases():
    for st in (1, -1):
        gm = fs_cdna_model(st)
        # c.5_7del (CAG) in GCA GCA: Ala4 (3'-most Ala) deleted; tract c.4-11, GCA x 2
        x = gm.inframe_change(*_vcf_del(gm, 5, 7))
        assert (x["first_res"], x["last_res"], x["aa_delta"], x["repeat_unit"], x["repeat_copies"]) == (4, 4, -1, "GCA", 2)
        # GGG inserted between c.6 and c.7: Gly between Ala2 and Ala3; next to a single G (c.7)
        x = gm.inframe_change(*_vcf_ins(gm, 6, "GGG"))
        assert (x["first_res"], x["last_res"], x["aa_delta"], x["repeat_unit"], x["repeat_copies"]) == (2, 3, 1, "G", 1)
        # TCT inserted between c.33 and c.34 (CTT|AAC): no copy of the unit at the site
        x = gm.inframe_change(*_vcf_ins(gm, 33, "TCT"))
        assert (x["first_res"], x["last_res"], x["aa_delta"], x["repeat_unit"], x["repeat_copies"]) == (11, 12, 1, None, 0)
        # frameshift: not in frame
        x = gm.inframe_change(*_vcf_del(gm, 5, 5))
        assert not x["within_exon"] and x["first_res"] is None
    gm = fs_cdna_model(1)
    # c.5_6delinsTT: GCA -> GTT, Ala2Val, no length change
    x = gm.inframe_change(110, "CA", "TT")
    assert (x["first_res"], x["last_res"], x["aa_delta"], x["within_exon"], x["repeat_copies"]) == (2, 2, 0, True, 0)
    # deletion running from the last bases of exon 1 into the intron
    x = gm.inframe_change(127, "CAGGT", "C")
    assert x["within_exon"] is False and x["first_res"] is None
    # c.32_34del removes TTA: CTT AAC -> CAC (His); Leu11 and Asn12 replaced by His
    x = gm.inframe_change(*_vcf_del(gm, 32, 34))
    assert (x["first_res"], x["last_res"], x["aa_delta"]) == (11, 12, -1)
    # CAG inserted at the start of exon 2 with an intronic anchor: moved inside the exon, same as a CAG duplication
    for g, st, ref, alt in ((199, 1, "T", "TCAG"), (101, -1, "G", "GCTG")):
        x = fs_cdna_model(st).inframe_change(g, ref, alt)
        assert (x["within_exon"], x["first_res"], x["last_res"], x["aa_delta"], x["repeat_unit"], x["repeat_copies"]) == \
            (True, 10, 11, 1, "CAG", 5)
    assert gm.inframe_change(108, "C", "CTTT") is None                  # reference mismatch
    # stop codon created: the range is the changed site, aa_delta the net change in protein length (14 aa -> 10)
    x = gm.inframe_change(*_vcf_ins(gm, 30, "TAA"))                    # p.Gln10_Leu11insTer
    assert (x["first_res"], x["last_res"], x["aa_delta"]) == (10, 11, -4)
    x = gm.inframe_change(206, "CTTA", "TAGA")                          # c.31_33delinsTAG: p.Leu11Ter
    assert (x["first_res"], x["last_res"], x["aa_delta"]) == (11, 11, -4)


def test_parse_hgvs_inframe_and_ext():
    assert context.parse_p_inframe("p.Ile305_Ser362del") == (305, 362, -58)
    assert context.parse_p_inframe("p.Pro80del") == (80, 80, -1)
    assert context.parse_p_inframe("p.Gly12_Ala13insSer") == (12, 13, 1)
    assert context.parse_p_inframe("p.(Gly12_Ala13insSerGly)") == (12, 13, 2)
    assert context.parse_p_inframe("p.Lys5dup") == (5, 6, 1)
    assert context.parse_p_inframe("p.Ala10_Ala12dup") == (12, 13, 3)
    assert context.parse_p_inframe("p.Cys28_Lys29delinsTrp") == (28, 29, -1)
    assert context.parse_p_inframe("p.Ser811_Leu812insTer") == (811, 812, None)
    assert context.parse_p_inframe("p.Arg4fs") is None and context.parse_p_inframe("p.Arg4Trp") is None
    assert context.parse_p_ext("p.*480Glnext*33") == 33 and context.parse_p_ext("p.Ter480GlnextTer33") == 33
    assert context.parse_p_ext("p.Ter480GlnextTer?") is None and context.parse_p_ext("p.Ter480Gln") is None


def _query(rows, models):
    q = pd.DataFrame(rows, columns=["variant_id", "gene", "pos", "ref", "alt", "consequence", "hgvs_p"])
    q["chrom"] = "1"
    for c in ("vep_protein_start", "vep_fs_ter_offset", "vep_fs_start", "cv_protein_position"):
        q[c] = None
    q["ref_aa"] = q["alt_aa"] = None
    return context.add_query_geometry(q, models)


def test_query_geometry_new_columns():
    gm = fs_cdna_model(1)
    rows = [("1-109-GC-G", "FS", 109, "GC", "G", "frameshift", None),           # read-through, stop in the 3' UTR
            ("1-108-G-GT", "FS", 108, "G", "GT", "frameshift", None),           # stop codon in the CDS
            ("1-220-A-G", "FS", 220, "A", "G", "stop_lost", None),
            ("x", "FS", *_vcf_del(gm, 28, 30), "inframe_indel", None),
            ("1-150-A-G", "FS", 150, "A", "G", "intronic", None)]
    q = _query(rows, {"FS": gm})
    assert q.loc[0, "ptc_residue"] == 17 and q.loc[0, "fs_readthrough"] and q.loc[0, "fs_ext_codons"] == 2
    assert q.loc[0, "nsd_predicted"] is False and q.loc[0, "removed_fraction"] == 0 and q.loc[0, "fs_ptc_exon"] == 2
    assert q.loc[1, "ptc_residue"] == 5 and pd.isna(q.loc[1, "fs_ext_codons"]) and q.loc[1, "nsd_predicted"] is False
    assert q.loc[2, "stoplost_ext_codons"] == 5 and q.loc[2, "nsd_predicted"] is False and pd.isna(q.loc[2, "ptc_residue"])
    assert (q.loc[3, "if_first_res"], q.loc[3, "if_last_res"], q.loc[3, "if_aa_delta"]) == (10, 10, -1)
    assert q.loc[3, "if_within_exon"] is True and q.loc[3, "if_repeat_unit"] == "CAG" and q.loc[3, "if_repeat_copies"] == 5
    assert (q.loc[3, "if_repeat_gstart"], q.loc[3, "if_repeat_gend"]) == (119, 206)
    assert q.loc[4, "nsd_predicted"] is None and pd.isna(q.loc[4, "if_first_res"]) and q.loc[4, "if_repeat_copies"] is None
    # without the cDNA the read-through stop is unknown, as before
    q = _query(rows[:1], {"FS": fs_model(1)})
    assert pd.isna(q.loc[0, "ptc_residue"]) and q.loc[0, "nsd_predicted"] is None and pd.isna(q.loc[0, "fs_ext_codons"])
    # poly(A) 3' UTR: non-stop decay, no stop residue
    q = _query(rows[:1] + rows[2:3], {"FS": fs_cdna_model(1, utr3="C" + "A" * 38)})
    assert q["nsd_predicted"].tolist() == [True, True] and q["ptc_residue"].isna().all() and q["stoplost_ext_codons"].isna().all()


def test_neighbours_stop_lost_and_inframe():
    gm = fs_cdna_model(1)
    models = {"FS": gm}
    d1 = _vcf_del(gm, 28, 30)          # Gln10del
    d2 = _vcf_del(gm, 31, 33)          # Leu11del: adjacent to Gln10
    kb = pd.DataFrame([
        ("1-220-A-G", 220, "A", "G", "stop_lost", "p.Ter15Trp", "VUS"),
        ("1-219-G-C", 219, "G", "C", "stop_lost", "p.Ter15Ser", "P"),           # TGA -> TCA: Ser, same extension
        ("1-900-A-G", 900, "A", "G", "stop_lost", "p.Ter15GlnextTer7", "LP"),   # allele off the model: HGVS fallback
        ("q", *d1, "inframe_indel", "p.Gln10del", "VUS"),
        ("n1", *d2, "inframe_indel", "p.Leu11del", "LB"),
        ("n2", 900, "A", "AT", "inframe_indel", "p.Ala2_Ala3insGly", "P"),     # HGVS fallback, not near Gln10
        ("n3", 901, "A", "AT", "inframe_indel", "p.Gln9_Gln10dup", "P"),       # HGVS fallback: insertion after 10
        ("n4", *_vcf_del(gm, 31, 31), "inframe_indel", "p.Leu11_Asn12insTer", "P"),  # placed, 1 nt: not in frame
    ], columns=["variant_id", "pos", "ref", "alt", "consequence", "hgvs_p", "cls"])
    kb = kb.assign(chrom="1", gene="FS", variation_id=range(len(kb)), hgvs_c=None, ref_aa=None, protein_position=None,
                   alt_aa=None, stars=1)
    kb_sub = context.kb_frame_for_rules(kb, ["FS"], models)
    q = _query([("1-220-A-G", "FS", 220, "A", "G", "stop_lost", "p.Ter15Trp"),
                ("q", "FS", *d1, "inframe_indel", "p.Gln10del")], models)
    q = context.add_neighbours(q, kb_sub, models)
    sl = {n["nb_id"]: n for n in q.loc[0, "nb_stop_lost"]}
    assert set(sl) == {"1-219-G-C", "1-900-A-G"}
    assert sl["1-219-G-C"]["nb_ext_codons"] == 5 and sl["1-219-G-C"]["nb_nsd"] is False and sl["1-219-G-C"]["cls"] == "P"
    assert sl["1-900-A-G"]["nb_ext_codons"] == 7 and sl["1-900-A-G"]["nb_nsd"] is None
    assert all(k in sl["1-219-G-C"] for k in context.NB_TRUNC)
    inf = {n["nb_id"]: n for n in q.loc[1, "nb_inframe"]}
    assert set(inf) == {"n1", "n3"}
    assert (inf["n1"]["nb_first_res"], inf["n1"]["nb_last_res"], inf["n1"]["nb_aa_delta"]) == (11, 11, -1)
    assert (inf["n3"]["nb_first_res"], inf["n3"]["nb_last_res"], inf["n3"]["nb_aa_delta"]) == (10, 11, 2)
    assert q.loc[0, "nb_inframe"] == [] and q.loc[1, "nb_stop_lost"] == []


def test_backfill_cdna_offline():
    import tempfile
    from tocayo import genes, rest
    calls = []

    def fake(path, payload=None, **kw):
        calls.append((path, list(payload["ids"]), payload["type"]))
        return [{"query": i, "id": i, "version": 1, "seq": UTR5 + FS_CDS + UTR3 if i != "T_BAD" else "ACGT"} for i in payload["ids"]]

    base = dict(fs_model(1).d, canonical_version="1")
    models = {f"G{i}": dict(base, gene=f"G{i}", canonical=f"T{i}") for i in range(120)}
    models["GBAD"] = dict(base, gene="GBAD", canonical="T_BAD")
    models["NC"] = {"gene": "NC", "canonical": "T_NC", "exons": [[1, 10]], "strand": 1, "chrom": "1"}   # non-coding
    models["GMISS"] = {"_missing": 1}
    old = rest.request
    rest.request = fake
    try:
        with tempfile.TemporaryDirectory() as d:
            cache = rest.Cache(os.path.join(d, "c.sqlite"))
            cache.put_many("gene_models", models)
            assert set(cache.keys("gene_models")) == set(models)
            res = genes.backfill_cdna(cache)
            assert res["candidates"] == 121 and res["filled"] == 121 and res["valid"] == 120 and res["not_returned"] == 0
            assert res["invalid"] == {"length differs": 1}
            assert all(len(ids) <= 50 and kind == "cdna" for _, ids, kind in calls) and len(calls) == 3
            got = cache.get_many("gene_models", ["G7", "NC"])
            assert GeneModel(got["G7"]).utr3_seq == UTR3 and "cdna_seq" not in got["NC"]
            calls.clear()
            assert genes.backfill_cdna(cache)["candidates"] == 0 and not calls      # nothing left to fill
    finally:
        rest.request = old


def test_parse_params_plain_words_and_json():
    from tocayo.pipeline import _parse_params
    d = {"a": 1, "b": "x", "c": None, "d": [], "e": 0.5, "f": "", "g": True}
    cfg = _parse_params(d, {"a": "3", "b": "none", "c": "null", "d": "[1, 2]", "e": "-0.25", "f": "../rel/path.tsv",
                            "g": "false"})
    assert cfg == {"a": 3, "b": "none", "c": None, "d": [1, 2], "e": -0.25, "f": "../rel/path.tsv", "g": False}
    for word in ("full", "total", "nmd", "true_ish", "", "/abs/path.parquet", ".hidden"):
        assert _parse_params(d, {"b": word})["b"] == word
    assert _parse_params(d, {"b": 2})["b"] == 2            # non-string values pass through
    import pytest
    with pytest.raises(SystemExit):
        _parse_params(d, {"zz": "1"})
