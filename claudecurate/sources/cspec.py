"""Step 4: ClinGen Criteria Specification (CSpec) registry: find VCEP rule sets that cover the gene."""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from ..http import get_json

API = "https://cspec.genome.network/cspec/api"
STRENGTHS = ["Stand Alone", "Very Strong", "Strong", "Moderate", "Supporting"]


@dataclass
class CriterionSpec:
    code: str
    description: str
    # strength label -> (applicability, VCEP-specific text)
    strengths: dict[str, tuple[str, str]] = field(default_factory=dict)

    @property
    def applicable_strengths(self) -> list[str]:
        return [s for s, (a, _) in self.strengths.items() if a and not a.lower().startswith("not applicable")]

    @property
    def not_applicable(self) -> bool:
        return bool(self.strengths) and not self.applicable_strengths

    def text(self) -> str:
        parts = []
        for s, (a, d) in self.strengths.items():
            if a and not a.lower().startswith("not applicable"):
                parts.append(f"{s}: {a}" + (f": {d}" if d else ""))
        return " | ".join(parts)


@dataclass
class VCEPSpec:
    svi_id: str
    vcep: str
    status: str
    version: str
    url: str
    ruleset_id: str
    genes: list[str]
    diseases: list[dict]  # {"mondo": ..., "moi": [...]}
    criteria: dict[str, CriterionSpec] = field(default_factory=dict)

    def frequency_thresholds(self) -> dict[str, float]:
        """Best-effort numbers for BA1 / BS1 / PM2 from the VCEP wording, for the user to confirm."""
        out = {}
        for code in ("BA1", "BS1", "PM2"):
            c = self.criteria.get(code)
            if not c:
                continue
            blob = " ".join(d for _, d in c.strengths.values()) or c.description
            v = _first_frequency(blob)
            if v is not None:
                out[code] = v
        return out


def find_vceps(symbol: str) -> list[VCEPSpec]:
    data = get_json(f"{API}/svis", params={"detail": "high"}, ttl=86400)
    out = []
    for s in data.get("data", []):
        for rs in s.get("ruleSets", []):
            genes = [g.get("label") or g["@id"].split("=")[-1] for g in rs.get("genes", [])]
            if symbol.upper() not in (g.upper() for g in genes):
                continue
            diseases = []
            for g in rs.get("genes", []):
                if (g.get("label") or "").upper() != symbol.upper():
                    continue
                for d in g.get("diseases", []):
                    diseases.append({
                        "mondo": d.get("label", ""),
                        "moi": [m.get("@label", "") for m in d.get("modeOfInheritance", [])],
                    })
            out.append(VCEPSpec(
                svi_id=s["@id"].rsplit("/", 1)[-1],
                vcep=s["affiliation"]["label"],
                status=s.get("status", ""),
                version=s.get("version", ""),
                url=s.get("url", ""),
                ruleset_id=rs["@id"].rsplit("/", 1)[-1],
                genes=genes,
                diseases=diseases,
            ))
    return out


def load_criteria(spec: VCEPSpec) -> VCEPSpec:
    data = get_json(f"{API}/RuleSet/id/{spec.ruleset_id}", params={"detail": "high"}, ttl=86400)
    data = data.get("data", data)
    for cc in data.get("criteriaCodes", []):
        c = CriterionSpec(code=cc.get("label", ""), description=cc.get("description", ""))
        for st in cc.get("evidenceStrengths", []):
            c.strengths[st.get("label", "")] = (st.get("applicability", ""), st.get("description", "") or "")
        spec.criteria[c.code] = c
    return spec


_FREQ = re.compile(r"(?:≥|>=|>|≤|<=|<|of|than|exceeds?|above|below)\s*(\d*\.?\d+(?:[eE]-?\d+)?)\s*(%)?")


def _first_frequency(text: str) -> float | None:
    for num, pct in _FREQ.findall(text or ""):
        try:
            v = float(num)
        except ValueError:
            continue
        if pct:
            v /= 100
        if 0 < v < 1:
            return v
    return None
