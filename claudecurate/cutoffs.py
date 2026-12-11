"""Score cut-offs used to apply evidence, and the colour each value gets on screen and in the report.

Defaults are the lab's own; a VCEP rule set that quotes its own number for a criterion replaces the default
for that criterion. Every cut-off carries where it came from, so the page and the report can say so.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass

# Lab defaults
REVEL_PP3 = 0.64          # REVEL at or above: PP3 (Supporting; higher calibrated tiers still apply)
SPLICEAI_PP3 = 0.20       # SpliceAI max delta at or above: PP3 (splicing)
MIS_Z = 2.0               # missense Z above: missense-constrained gene (PP2 to consider)
PLI_MAX = 0.10            # pLI at or below: LoF-tolerant gene (check the mechanism before PVS1)
REVEL_BP4 = 0.290         # REVEL at or below: BP4 (Pejaver 2022 Supporting)
SPLICEAI_BP4 = 0.10       # SpliceAI max delta at or below: no splicing impact

# Colours (light backgrounds that keep black text readable), by what the value means for the evidence
PATHOGENIC, BENIGN, CAUTION, NEUTRAL = "pathogenic", "benign", "caution", "neutral"
HEX = {PATHOGENIC: "F8D0CC", BENIGN: "CDEBD3", CAUTION: "FCE8C3", NEUTRAL: "EDEDED"}
ST_COLOUR = {PATHOGENIC: "red", BENIGN: "green", CAUTION: "orange", NEUTRAL: "gray"}


@dataclass
class Cutoff:
    name: str
    value: float
    rule: str           # ">=", ">", "<="
    meaning: str        # what passing the cut-off means, e.g. "PP3"
    kind: str           # colour when passed (PATHOGENIC / BENIGN / CAUTION)
    source: str = "lab default"

    def passes(self, x: float | None) -> bool | None:
        if x is None:
            return None
        return {">=": x >= self.value, ">": x > self.value, "<=": x <= self.value}[self.rule]

    def colour(self, x: float | None) -> str:
        return self.kind if self.passes(x) else NEUTRAL

    @property
    def text(self) -> str:
        sym = {">=": "≥", ">": ">", "<=": "≤"}[self.rule]
        return f"{self.name} {sym}{self.value:g} → {self.meaning} ({self.source})"


@dataclass
class Cutoffs:
    revel: Cutoff
    spliceai: Cutoff
    mis_z: Cutoff
    pli: Cutoff
    revel_bp4: Cutoff
    spliceai_bp4: Cutoff

    def all(self) -> list[Cutoff]:
        return [self.revel, self.revel_bp4, self.spliceai, self.spliceai_bp4, self.mis_z, self.pli]

    @staticmethod
    def tone(x: float | None, up: Cutoff, down: Cutoff | None = None) -> tuple[str, str]:
        """(colour, note) for a value against a pathogenic cut-off and an optional benign one."""
        if x is None:
            return NEUTRAL, up.text
        if up.passes(x):
            return up.kind, up.text
        if down and down.passes(x):
            return down.kind, down.text
        return NEUTRAL, "not met: " + up.text + (f"; {down.text}" if down else "")

    def revel_tone(self, x):
        return self.tone(x, self.revel, self.revel_bp4)

    def spliceai_tone(self, x):
        return self.tone(x, self.spliceai, self.spliceai_bp4)


def _quoted(text: str, label: str, direction: str) -> float | None:
    """A number a VCEP quotes next to a score name, e.g. 'REVEL score ≥0.75' or 'missense Z-score > 3.09'."""
    if not text or not re.search(label, text, re.I):
        return None
    ops = r"(?:≥|>=|>|of|above|greater than|at least)" if direction == "up" else r"(?:≤|<=|<|below|less than)"
    m = re.search(label + r"[^.|]{0,60}?" + ops + r"\s*(\d*\.?\d+)", text, re.I)
    return float(m.group(1)) if m else None


def for_vcep(vcep) -> Cutoffs:
    """The cut-offs to use: lab defaults, each replaced by the VCEP's own number where it quotes one."""
    from .acmg import _vcep_text  # local import: acmg imports this module

    name = f"{vcep.svi_id} VCEP" if vcep else ""
    pp3, bp4, pp2, pvs1 = (_vcep_text(vcep, c) for c in ("PP3", "BP4", "PP2", "PVS1"))

    def pick(default: float, text: str, label: str, direction: str) -> tuple[float, str]:
        v = _quoted(text, label, direction)
        return (v, name) if v is not None and not math.isnan(v) else (default, "lab default")

    r, rs = pick(REVEL_PP3, pp3, r"REVEL", "up")
    s, ss = pick(SPLICEAI_PP3, pp3, r"SpliceAI", "up")
    z, zs = pick(MIS_Z, pp2, r"(?:missense\s*)?Z[- ]?score|missense Z", "up")
    p, ps = pick(PLI_MAX, pvs1, r"pLI", "down")
    rb, rbs = pick(REVEL_BP4, bp4, r"REVEL", "down")
    sb, sbs = pick(SPLICEAI_BP4, bp4, r"SpliceAI", "down")
    return Cutoffs(
        revel=Cutoff("REVEL", r, ">=", "PP3", PATHOGENIC, rs),
        spliceai=Cutoff("SpliceAI", s, ">=", "PP3 (splicing)", PATHOGENIC, ss),
        mis_z=Cutoff("Missense Z", z, ">", "missense-constrained (PP2)", PATHOGENIC, zs),
        pli=Cutoff("pLI", p, "<=", "LoF-tolerant: check mechanism before PVS1", CAUTION, ps),
        revel_bp4=Cutoff("REVEL", rb, "<=", "BP4", BENIGN, rbs),
        spliceai_bp4=Cutoff("SpliceAI", sb, "<=", "no splicing impact (BP4)", BENIGN, sbs),
    )


def tile_html(label: str, value: str, colour: str, note: str) -> str:
    """A small coloured tile for the web page; the colour says whether the value passes its cut-off."""
    import html
    return (f'<div style="background:#{HEX[colour]};border-radius:6px;padding:8px 12px;margin-bottom:8px">'
            f'<div style="font-size:0.8rem;color:#3d3d3d">{html.escape(label)}</div>'
            f'<div style="font-size:1.5rem;font-weight:600;color:#191919">{html.escape(value)}</div>'
            f'<div style="font-size:0.72rem;color:#3d3d3d">{html.escape(note)}</div></div>')


def decimal(x: float | None, sig: int = 3) -> str:
    """A frequency as a plain decimal with `sig` significant figures: 0.0000123, never 1.23e-05."""
    if x is None:
        return "n/a"
    if x == 0:
        return "0"
    places = max(sig - 1 - math.floor(math.log10(abs(x))), 0)
    return f"{x:.{places}f}"
