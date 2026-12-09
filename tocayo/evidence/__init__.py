"""Evidence rule profiles.

A profile is a module with:
    NAME            short name used on the command line
    DEFAULTS        dict of parameters (overridable with --param key=value)
    evaluate(row, cfg, ctx) -> list[Evidence]   (all codes considered, applied or not)
    combine(evidence, cfg) -> dict              (points, class, notes)

Built-in: acmg_svi (published ACMG/AMP 2015 criteria with ClinGen SVI refinements, Bayesian points).
Extra profiles can be loaded from a file path with --profile path/to/profile.py.
"""
import importlib
import importlib.util
import os
from dataclasses import dataclass, field

POINTS = {"VeryStrong": 8, "Strong": 4, "Moderate": 2, "Supporting": 1}


@dataclass
class Evidence:
    code: str                 # e.g. "PS1", "PVS1_Strong", "BP4_Moderate"
    applied: bool
    points: float             # signed; 0 when not applied
    reason: str               # one-line, human-readable
    detail: dict = field(default_factory=dict)

    def as_dict(self):
        return {"code": self.code, "applied": self.applied, "points": self.points, "reason": self.reason, **({"detail": self.detail} if self.detail else {})}


def load_profile(name_or_path):
    if os.path.exists(name_or_path):
        spec = importlib.util.spec_from_file_location("tocayo_profile_" + os.path.basename(name_or_path).replace(".py", ""), name_or_path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    return importlib.import_module(f"tocayo.evidence.{name_or_path}")
