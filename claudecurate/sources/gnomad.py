"""Step 6: gnomAD v4 allele frequencies, grpmax FAF, QC flags and gene constraint."""

from __future__ import annotations

from dataclasses import dataclass, field

from ..http import SourceError, post_json

API = "https://gnomad.broadinstitute.org/api"
REGION_PAD = 25   # bp either side of the variant in the gnomAD link-out

_SEQ_FIELDS = """ac an af homozygote_count hemizygote_count filters
  faf95 { popmax popmax_population }
  populations { id ac an homozygote_count hemizygote_count }"""

QUERY = f"""
query ClaudeCurate($vid: String!, $gene: String!, $dataset: DatasetId!) {{
  variant(variantId: $vid, dataset: $dataset) {{
    variant_id caid rsids flags
    exome {{ {_SEQ_FIELDS} }}
    genome {{ {_SEQ_FIELDS} }}
    joint {{ ac an homozygote_count hemizygote_count filters faf95 {{ popmax popmax_population }}
             populations {{ id ac an homozygote_count }} }}
  }}
  gene(gene_symbol: $gene, reference_genome: GRCh38) {{
    gene_id
    gnomad_constraint {{ pli oe_lof oe_lof_lower oe_lof_upper oe_mis oe_mis_lower oe_mis_upper
                         mis_z lof_z syn_z exp_lof obs_lof exp_mis obs_mis flags }}
  }}
}}"""

GROUP_NAMES = {
    "afr": "African/African American", "amr": "Admixed American", "asj": "Ashkenazi Jewish",
    "eas": "East Asian", "fin": "Finnish", "mid": "Middle Eastern", "nfe": "Non-Finnish European",
    "sas": "South Asian", "remaining": "Remaining", "ami": "Amish",
}


@dataclass
class Frequencies:
    ac: int = 0
    an: int = 0
    homozygotes: int = 0
    hemizygotes: int = 0
    filters: list[str] = field(default_factory=list)
    faf95_grpmax: float | None = None
    faf95_grpmax_group: str | None = None
    groups: list[dict] = field(default_factory=list)  # genetic ancestry groups only

    @property
    def af(self) -> float:
        return self.ac / self.an if self.an else 0.0

    @property
    def grpmax_af(self) -> tuple[float, str | None]:
        """Highest allele frequency among ancestry groups, as gnomAD's grpmax: leaves out the bottlenecked
        groups (Amish, Ashkenazi Jewish, Finnish, Middle Eastern) and 'remaining'."""
        best, name = 0.0, None
        for g in self.groups:
            if g["id"] in ("remaining", "ami", "asj", "fin", "mid") or not g["an"]:
                continue
            f = g["ac"] / g["an"]
            if f > best:
                best, name = f, g["id"]
        return best, name


@dataclass
class GnomadResult:
    variant_id: str
    found: bool
    caid: str | None = None
    rsids: list[str] = field(default_factory=list)
    flags: list[str] = field(default_factory=list)
    exome: Frequencies | None = None
    genome: Frequencies | None = None
    joint: Frequencies | None = None
    constraint: dict = field(default_factory=dict)

    @property
    def url(self) -> str:
        """The gnomAD region ±25 bp around the variant, so differently normalised or named entries show too."""
        return f"https://gnomad.broadinstitute.org/region/{self.region}?dataset=gnomad_r4"

    @property
    def region(self) -> str:
        chrom, pos, ref = self.variant_id.split("-")[:3]
        start = int(pos)
        end = start + max(len(ref), 1) - 1
        return f"{chrom}-{max(start - REGION_PAD, 1)}-{end + REGION_PAD}"

    @property
    def variant_url(self) -> str:
        return f"https://gnomad.broadinstitute.org/variant/{self.variant_id}?dataset=gnomad_r4"

    @property
    def best(self) -> Frequencies | None:
        """Joint (exome + genome) where available, otherwise whichever exists."""
        return self.joint or self.exome or self.genome

    @property
    def qc_flags(self) -> list[str]:
        out = list(self.flags)
        for label, f in (("exome", self.exome), ("genome", self.genome)):
            if f and f.filters:
                out += [f"{label}: {x}" for x in f.filters]
        return out


def _freq(d: dict | None) -> Frequencies | None:
    if not d:
        return None
    faf = d.get("faf95") or {}
    groups = [p for p in d.get("populations") or [] if "_" not in p["id"] and ":" not in p["id"]
              and p["id"] not in ("XX", "XY")]
    return Frequencies(
        ac=d.get("ac") or 0, an=d.get("an") or 0,
        homozygotes=d.get("homozygote_count") or 0, hemizygotes=d.get("hemizygote_count") or 0,
        filters=d.get("filters") or [],
        faf95_grpmax=faf.get("popmax"), faf95_grpmax_group=faf.get("popmax_population"),
        groups=groups,
    )


def lookup(variant_id: str, gene: str, dataset: str = "gnomad_r4") -> GnomadResult:
    body = {"query": QUERY, "variables": {"vid": variant_id, "gene": gene.upper(), "dataset": dataset}}
    data = post_json(API, body, timeout=90)
    errors = [e.get("message", "") for e in data.get("errors") or []]
    payload = data.get("data") or {}
    gene_d = payload.get("gene") or {}
    v = payload.get("variant")
    if errors and not v and not any("not found" in e.lower() for e in errors):
        raise SourceError("gnomAD: " + "; ".join(errors))
    res = GnomadResult(variant_id=variant_id, found=bool(v), constraint=gene_d.get("gnomad_constraint") or {})
    if v:
        res.caid = v.get("caid")
        res.rsids = v.get("rsids") or []
        res.flags = v.get("flags") or []
        res.exome = _freq(v.get("exome"))
        res.genome = _freq(v.get("genome"))
        res.joint = _freq(v.get("joint"))
    return res
