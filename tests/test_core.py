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
