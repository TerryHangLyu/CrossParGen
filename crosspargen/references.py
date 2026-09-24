from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class ReferencePaths:
    project_root: Path

    @property
    def ps_dvb(self) -> Path:
        return self.project_root / "ps_dvb_crosslink_20260713"

    @property
    def regression_20260702(self) -> Path:
        return self.project_root / "regression_20260702_generalized_20260713"

    @property
    def cleanup_50(self) -> Path:
        return self.project_root / "xlink50_pushout_intermol_20260711"

    @property
    def chem_input(self) -> Path:
        return self.project_root / "chem_input_rules_20260715"

    @property
    def pe_foyer(self) -> Path:
        return self.project_root / "pe_foyer_crosslink_20260717"

    @property
    def original_20260702(self) -> Path:
        return self.project_root / "20260702"


def default_project_root(start: Path | None = None) -> Path:
    here = (start or Path.cwd()).resolve()
    for candidate in [here, *here.parents]:
        if (candidate / "goal_20260713_1.md").exists() and (candidate / "20260702").exists():
            return candidate
    return here
