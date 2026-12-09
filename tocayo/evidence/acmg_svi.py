"""ACMG/AMP 2015 criteria with the published ClinGen SVI refinements, scored with Bayesian points.

Only criteria that can be evaluated from a variant's sequence context, population data, in silico
predictions and ClinVar neighbours are automated. Case-level and experimental criteria (PS2, PS3,
PS4, PM3, PM6, PP1, PP4, BS2, BS3, BS4, BP2, BP5) need data this pipeline does not see; they are
listed as "not evaluated" and can be supplied with --extra-evidence.

Sources (all published):
  Richards et al. 2015, Genet Med 17:405 (PMID 25741868)            ACMG/AMP criteria
  Tavtigian et al. 2018, Genet Med 20:1054 (PMID 29300386);
    Tavtigian et al. 2020, Hum Mutat 41:1734 (PMID 32720330)        Bayesian points and class thresholds
  Abou Tayoun et al. 2018, Hum Mutat 39:1517 (PMID 30192042)        PVS1 decision tree
  Pejaver et al. 2022, AJHG 109:2163 (PMID 36413997)                PP3/BP4 REVEL thresholds
  Walker et al. 2023, AJHG 110:1046 (PMID 37352859)                 SpliceAI for PP3/BP4/BP7, PS1 splicing caveat
  ClinGen SVI 2020 PM2 recommendation (PM2_Supporting)
  Ghosh et al. 2018, Hum Mutat 39:1525                              BA1 at 5% (stand-alone)
  Whiffin et al. 2017, Genet Med 19:1151 (PMID 28518168)            maximum credible allele frequency for BS1
  Bhat et al. 2023, Genet Med (PMC10223563)                         tocayo: PS1/PM5/PVS1 evidence from ClinVar
"""
import math
import re

import pandas as pd

from . import Evidence, POINTS
from ..context import PLP, BLB, lof_mechanism

NAME = "acmg_svi"

DEFAULTS = {
    # ClinVar neighbours used as PS1/PM5 evidence
    "neighbour_min_stars": 1,          # tocayo filter: P/LP partner has at least one review star
    "neighbour_max_spliceai": 0.2,     # Walker 2023: partner must act through the amino acid, not splicing
    "pm5_block_if_blb_at_residue": True,   # tocayo rule: no B/LB missense at the codon
    "pm5_with_ps1": False,             # do not stack PM5 on PS1 for the same residue
    # PP3/BP4 missense: REVEL (Pejaver 2022, Table 2)
    "revel_pp3": [(0.932, "Strong"), (0.773, "Moderate"), (0.644, "Supporting")],
    "revel_bp4": [(0.016, "Strong"), (0.183, "Moderate"), (0.290, "Supporting")],
    # SpliceAI (Walker 2023)
    "spliceai_pp3": 0.2,
    "spliceai_bp4": 0.1,
    # population (frequencies are gnomAD v4 group maximum allele frequencies from Ensembl VEP)
    "ba1_af": 0.05,
    "bs1_af": None,                    # gene-specific; set per gene with --gene-config, or globally here
    "pm2_max_af": 0.0,                 # PM2_Supporting only when absent from gnomAD exomes and genomes
    # PVS1
    "pvs1_mechanism_levels": ["established", "likely"],
    "pvs1_min_plp_for_clinvar_rule": 3,
    "pvs1_min_isoform_frac": 0.5,      # below this, the exon is flagged as possibly not biologically relevant
    "pvs1_critical_region_min_plp": 2,  # >= this many P/LP (>=1 star) missense/in-frame downstream of the PTC
    "pvs1_removed_fraction_strong": 0.10,
}

NOT_EVALUATED = ["PS2", "PS3", "PS4", "PM1", "PM3", "PM6", "PP1", "PP2", "PP4", "BS2", "BS3", "BS4", "BP1", "BP2",
                 "BP3", "BP5"]


def _pts(strength, benign=False):
    return -POINTS[strength] if benign else POINTS[strength]


def _code(base, strength, default):
    return base if strength == default else f"{base}_{strength}"


def _nb_ok(nb, cfg):
    sa = nb.get("spliceai")
    return nb.get("stars", 0) >= cfg["neighbour_min_stars"] and (sa is None or sa < cfg["neighbour_max_spliceai"])


def _fmt_nb(nb):
    s = nb.get("hgvs_p") or nb.get("hgvs_c") or nb["nb_id"]
    sa = nb.get("spliceai")
    return f"{s} [{nb['cls']}, {int(nb.get('stars', 0))}*, VCV{nb.get('variation_id')}" + (f", SpliceAI {sa:.2f}" if sa is not None else "") + "]"


def _num(x):
    try:
        x = float(x)
        return None if math.isnan(x) else x
    except (TypeError, ValueError):
        return None


def _intron_offset(hgvs_c):
    m = re.search(r"c\.[-*]?\d+([+-]\d+)", hgvs_c or "")
    return int(m.group(1)) if m else None


def evaluate(r, cfg, ctx):
    ev = []
    cons = r.get("consequence")
    gene = r.get("gene")
    revel = _num(r.get("vep_revel"))
    sai = _num(r.get("vep_spliceai_max"))
    af = _num(r.get("vep_gnomad_grpmax_af"))
    annotated = bool(r.get("annotated"))
    gcfg = ctx.get("gene_config", {}).get(gene, {})

    # ---------------- population ----------------
    if annotated:
        bs1 = gcfg.get("bs1_af", cfg["bs1_af"])
        if af is not None and af > cfg["ba1_af"]:
            ev.append(Evidence("BA1", True, -99, f"gnomAD group-max AF {af:.3g} > {cfg['ba1_af']} (stand-alone benign)"))
        elif bs1 is not None and af is not None and af > float(bs1):
            ev.append(Evidence("BS1", True, -4, f"gnomAD group-max AF {af:.3g} > gene threshold {bs1}"))
        else:
            ev.append(Evidence("BS1", False, 0, "no gene-specific BS1 threshold configured" if bs1 is None else f"AF {af if af is not None else 0:.3g} <= {bs1}"))
        absent = (not r.get("vep_in_gnomad")) or (af is not None and af <= cfg["pm2_max_af"])
        ev.append(Evidence("PM2_Supporting", bool(absent), 1 if absent else 0,
                           ("absent from gnomAD exomes and genomes (coverage not checked)" if not r.get("vep_in_gnomad") else f"gnomAD group-max AF {af:.3g} <= {cfg['pm2_max_af']}")
                           if absent else (f"present in gnomAD (group-max AF {af:.3g})" if af else "present in gnomAD")))
    else:
        ev.append(Evidence("PM2_Supporting", False, 0, "not annotated (no gnomAD data)"))

    # ---------------- PVS1 (Abou Tayoun 2018) ----------------
    pvs1 = None
    if cons in ("nonsense", "frameshift", "canonical_splice", "start_lost"):
        if gcfg.get("lof_mechanism"):
            level, why = gcfg["lof_mechanism"].strip().lower(), "gene config"
        else:
            level, why = lof_mechanism(gene, ctx.get("gene_table"), cfg["pvs1_min_plp_for_clinvar_rule"])
        detail = {"lof_mechanism": level, "mechanism_basis": why}
        if level not in cfg["pvs1_mechanism_levels"]:
            ev.append(Evidence("PVS1", False, 0, f"LoF mechanism {level} for {gene} ({why})", detail))
        else:
            pvs1 = _pvs1(r, cfg, detail)
            pvs1.reason += f"; LoF mechanism {level} ({why})"
            ev.append(pvs1)
        if r.get("vep_loftee"):
            detail["loftee"] = r.get("vep_loftee") + (f" ({r.get('vep_loftee_filter')})" if r.get("vep_loftee_filter") else "")

    # ---------------- PS1 / PM5 (ClinVar neighbours) ----------------
    ps1_applied = False
    if cons == "missense":
        same = [n for n in r.get("nb_same_aa") or [] if n["cls"] in PLP]
        ok = [n for n in same if _nb_ok(n, cfg)]
        p = [n for n in ok if n["cls"] == "P"]
        if p:
            ev.append(Evidence("PS1", True, 4, "same amino acid change as Pathogenic " + "; ".join(map(_fmt_nb, p[:5]))))
            ps1_applied = True
        elif ok:
            ev.append(Evidence("PS1_Moderate", True, 2, "same amino acid change as Likely pathogenic " + "; ".join(map(_fmt_nb, ok[:5]))))
            ps1_applied = True
        else:
            why = ("P/LP partners fail filters: " + "; ".join(map(_fmt_nb, same[:5]))) if same else "no P/LP variant with the same amino acid change"
            ev.append(Evidence("PS1", False, 0, why))
        diff = r.get("nb_diff_aa") or []
        dplp = [n for n in diff if n["cls"] in PLP and n.get("nb_alt_aa") != "Ter"]
        dblb = [n for n in diff if n["cls"] in BLB and n.get("nb_alt_aa") != "Ter"]
        ok = [n for n in dplp if _nb_ok(n, cfg)]
        p = [n for n in ok if n["cls"] == "P"]
        if ps1_applied and not cfg["pm5_with_ps1"]:
            ev.append(Evidence("PM5", False, 0, "not combined with PS1 at the same residue" if ok else "no P/LP missense at this residue"))
        elif ok and dblb and cfg["pm5_block_if_blb_at_residue"]:
            ev.append(Evidence("PM5", False, 0, "B/LB missense also reported at this residue: " + "; ".join(map(_fmt_nb, dblb[:3]))))
        elif p:
            ev.append(Evidence("PM5", True, 2, "different missense at the same residue is Pathogenic: " + "; ".join(map(_fmt_nb, p[:5]))))
        elif ok:
            ev.append(Evidence("PM5_Supporting", True, 1, "different missense at the same residue is Likely pathogenic: " + "; ".join(map(_fmt_nb, ok[:5]))))
        else:
            ev.append(Evidence("PM5", False, 0, ("P/LP partners fail filters: " + "; ".join(map(_fmt_nb, dplp[:5]))) if dplp else "no P/LP missense at this residue"))

    # ---------------- PM4 ----------------
    if cons in ("inframe_indel", "stop_lost"):
        ev.append(Evidence("PM4", pvs1 is None or not pvs1.applied, 2,
                           f"{cons.replace('_', ' ')} changes protein length (repeat regions not checked; BP3 not evaluated)"))

    # ---------------- PP3 / BP4 / BP7 ----------------
    pvs1_on = pvs1 is not None and pvs1.applied
    if cons == "missense":
        pp3_aa = next(((t, s) for t, s in cfg["revel_pp3"] if revel is not None and revel >= t), None)
        bp4_aa = next(((t, s) for t, s in cfg["revel_bp4"] if revel is not None and revel <= t), None)
        sp_pp3 = sai is not None and sai >= cfg["spliceai_pp3"]
        if pp3_aa:
            ev.append(Evidence(_code("PP3", pp3_aa[1], "Supporting"), True, _pts(pp3_aa[1]), f"REVEL {revel:.3f} >= {pp3_aa[0]}"
                               + (f"; SpliceAI {sai:.2f} also predicts a splice effect (not added)" if sp_pp3 else "")))
        elif sp_pp3:
            ev.append(Evidence("PP3", True, 1, f"SpliceAI {sai:.2f} >= {cfg['spliceai_pp3']} (splice effect)"))
        elif bp4_aa and (sai is not None and sai <= cfg["spliceai_bp4"]):
            ev.append(Evidence(_code("BP4", bp4_aa[1], "Supporting"), True, _pts(bp4_aa[1], True), f"REVEL {revel:.3f} <= {bp4_aa[0]} and SpliceAI {sai:.2f} <= {cfg['spliceai_bp4']}"))
        elif bp4_aa:
            ev.append(Evidence("BP4", False, 0, f"REVEL {revel:.3f} <= {bp4_aa[0]} but SpliceAI "
                               + ("missing" if sai is None else f"{sai:.2f} > {cfg['spliceai_bp4']}") + " (splice effect not excluded)"))
        else:
            ev.append(Evidence("PP3/BP4", False, 0, "no REVEL score" if revel is None else f"REVEL {revel:.3f} in the indeterminate range"
                               + ("" if sai is None else f"; SpliceAI {sai:.2f}")))
    elif cons in ("synonymous", "intronic") and sai is not None:
        off = _intron_offset(r.get("hgvs_c"))
        deep = off is not None and (off >= 7 or off <= -21)
        if sai >= cfg["spliceai_pp3"]:
            ev.append(Evidence("PP3", True, 1, f"SpliceAI {sai:.2f} >= {cfg['spliceai_pp3']}"))
        elif sai <= cfg["spliceai_bp4"] and (cons == "synonymous" or deep):
            ev.append(Evidence("BP7", True, -1, f"{cons} variant{'' if cons == 'synonymous' else f' at intron offset {off:+d}'}, SpliceAI {sai:.2f} <= {cfg['spliceai_bp4']} (conservation not checked)"))
        elif sai <= cfg["spliceai_bp4"]:
            ev.append(Evidence("BP4", True, -1, f"SpliceAI {sai:.2f} <= {cfg['spliceai_bp4']}"))
        else:
            ev.append(Evidence("PP3/BP4", False, 0, f"SpliceAI {sai:.2f} in the indeterminate range"))
    elif cons in ("canonical_splice", "nonsense", "frameshift"):
        ev.append(Evidence("PP3", False, 0, "not used with PVS1-type variants" if pvs1_on else
                           (f"SpliceAI {sai:.2f}" if sai is not None else "no SpliceAI score")))

    # ---------------- user-supplied evidence (functional, case data, ...) ----------------
    for code, pts, why in ctx.get("extra", {}).get(r.get("variant_id"), []):
        ev.append(Evidence(code, True, pts, why or "user-supplied evidence"))
    return ev


def _pvs1(r, cfg, detail):
    cons = r["consequence"]
    iso = _num(r.get("g_isoform_frac"))
    iso_note = "" if iso is None else f"; exon in {iso:.0%} of Ensembl protein-coding isoforms"
    caution = iso is not None and iso < cfg["pvs1_min_isoform_frac"]
    if caution:
        iso_note += " (check biological relevance of this exon)"
    sk = r.get("skip")
    if cons == "start_lost" or (cons == "canonical_splice" and isinstance(sk, dict) and sk.get("frame") == "start_loss"):
        pre = "start loss" if cons == "start_lost" else f"{r.get('g_splice_type')} of exon {sk['exon']}/{sk['n_exons']}; skipping removes the start codon"
        met, up = r.get("next_met"), r.get("plp_before_next_met")
        met, up = (int(met) if met else None), (int(up) if up else 0)
        if met and up:
            return Evidence("PVS1_Moderate", True, 2, f"{pre}; next in-frame Met at p.{met}; {up} P/LP variant(s) between p.2 and p.{met}", detail)
        return Evidence("PVS1_Supporting", True, 1, f"{pre}; next in-frame Met at p.{met}; no P/LP variants upstream of it" if met else f"{pre}; no downstream Met found", detail)

    if cons in ("nonsense", "frameshift"):
        nmd = r.get("nmd_predicted")
        ptc = _num(r.get("ptc_residue"))
        rf = _num(r.get("removed_fraction"))
        where = f"PTC at p.{int(ptc)}" + (" (from VEP fsTer)" if r.get("ptc_from_vep") else " (variant codon)" if cons == "frameshift" else "") if ptc else "PTC position unknown"
        if nmd is None:
            return Evidence("PVS1", False, 0, f"{where}; no gene model, NMD not assessed", detail)
        if nmd:
            if caution:
                return Evidence("PVS1_Strong", True, 4, f"{where}; NMD predicted (>= 50 nt before the last exon junction){iso_note}; downgraded one level", detail)
            return Evidence("PVS1", True, 8, f"{where}; NMD predicted (>= 50 nt before the last exon junction){iso_note}", detail)
        return _no_nmd(r, cfg, detail, where + "; NMD not predicted", rf, iso_note)

    # canonical splice: assume skipping of the disrupted exon (Abou Tayoun 2018)
    sai = _num(r.get("vep_spliceai_max"))
    sai_note = "" if sai is None else f"; SpliceAI {sai:.2f}"
    if not sk:
        return Evidence("PVS1", False, 0, "canonical splice site not on the canonical transcript", detail)
    site = f"{r.get('g_splice_type')} of exon {sk['exon']}/{sk['n_exons']}"
    detail["exon_skip"] = sk
    if sk["frame"] == "non_coding":
        return Evidence("PVS1", False, 0, f"{site}; skipped exon is non-coding", detail)
    if sk["frame"] in ("out_of_frame", "in_frame_stop") and sk.get("nmd"):
        code, pts = ("PVS1_Strong", 4) if caution else ("PVS1", 8)
        how = "out of frame" if sk["frame"] == "out_of_frame" else "in frame but creates a stop codon at the new junction"
        return Evidence(code, True, pts, f"{site}; exon skipping is {how}, new PTC at c.{sk.get('ptc_cds')} predicted to trigger NMD{sai_note}{iso_note}", detail)
    what = {"out_of_frame": "out of frame, NMD not predicted",
            "in_frame_stop": "in frame with a stop codon at the new junction, NMD not predicted"}.get(sk["frame"], f"in frame, removes {sk.get('removed_aa')} aa")
    rf = sk.get("removed_fraction")
    return _no_nmd(r, cfg, detail, f"{site}; exon skipping {what}{sai_note}", rf, iso_note, in_frame=sk["frame"] == "in_frame")


def _no_nmd(r, cfg, detail, prefix, removed_fraction, iso_note, in_frame=False):
    crit = r.get("plp_downstream_missense") if not in_frame else None
    if crit is not None and crit >= cfg["pvs1_critical_region_min_plp"]:
        return Evidence("PVS1_Strong", True, 4, f"{prefix}; truncated region holds {int(crit)} P/LP (>=1*) missense/in-frame variants (critical region proxy){iso_note}", detail)
    if removed_fraction is not None and removed_fraction > cfg["pvs1_removed_fraction_strong"]:
        return Evidence("PVS1_Strong", True, 4, f"{prefix}; removes {removed_fraction:.0%} of the protein (> 10%){iso_note}", detail)
    if removed_fraction is not None:
        return Evidence("PVS1_Moderate", True, 2, f"{prefix}; removes {removed_fraction:.0%} of the protein (<= 10%){iso_note}", detail)
    return Evidence("PVS1_Moderate", True, 2, f"{prefix}; extent of truncation unknown{iso_note}", detail)


# Tavtigian 2020 class thresholds on summed points
CLASSES = [(10, "Pathogenic"), (6, "Likely pathogenic"), (0, "Uncertain significance"), (-6, "Likely benign")]


def combine(ev, cfg):
    applied = [e for e in ev if e.applied]
    if any(e.code == "BA1" for e in applied):
        return {"points": None, "class": "Benign", "codes": "BA1", "basis": "BA1 is stand-alone"}
    pts = sum(e.points for e in applied)
    cls = next((c for t, c in CLASSES if pts >= t), "Benign")
    return {"points": pts, "class": cls, "codes": ",".join(e.code for e in applied),
            "basis": "Tavtigian 2020 points: P >= 10, LP 6 to 9, VUS 0 to 5, LB -1 to -6, B <= -7"}
