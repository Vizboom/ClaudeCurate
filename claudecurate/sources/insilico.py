"""Step 7: consequence, HGVS and in-silico predictions (REVEL, AlphaMissense, SpliceAI) from Ensembl VEP.

One VEP REST call returns all three predictors plus CADD, BayesDel and the MANE Select annotation.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from ..http import SourceError, get_json
from ..variant import Variant

ENSEMBL = "https://rest.ensembl.org"

AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly",
       "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser",
       "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "Ter", "X": "Ter"}


@dataclass
class Annotation:
    gene: str
    transcript: str
    mane: bool
    hgvsc: str
    hgvsp: str
    consequences: list[str]
    impact: str
    exon: str | None
    intron: str | None
    protein_pos: int | None
    ref_aa: str | None
    alt_aa: str | None
    revel: float | None
    alphamissense: float | None
    alphamissense_class: str | None
    spliceai: dict = field(default_factory=dict)
    cadd_phred: float | None = None
    bayesdel: float | None = None
    rsids: list[str] = field(default_factory=list)
    existing_clinsig: list[str] = field(default_factory=list)

    @property
    def spliceai_max(self) -> float | None:
        vals = [self.spliceai.get(k) for k in ("DS_AG", "DS_AL", "DS_DG", "DS_DL")]
        vals = [v for v in vals if isinstance(v, (int, float))]
        return max(vals) if vals else None

    @property
    def spliceai_summary(self) -> str:
        if not self.spliceai:
            return "not available"
        s = self.spliceai
        return ", ".join(f"{k} {s.get(k)} ({s.get('DP_' + k[3:])} bp)" for k in ("DS_AG", "DS_AL", "DS_DG", "DS_DL"))

    @property
    def is_missense(self) -> bool:
        return "missense_variant" in self.consequences

    @property
    def is_null(self) -> bool:
        null = {"stop_gained", "frameshift_variant", "splice_acceptor_variant", "splice_donor_variant",
                "start_lost", "transcript_ablation"}
        return bool(null & set(self.consequences))

    @property
    def protein_short(self) -> str | None:
        """e.g. R614 (used for same-codon ClinVar searches)."""
        if self.ref_aa and self.protein_pos:
            return f"{self.ref_aa}{self.protein_pos}"
        return None

    @property
    def exon_number(self) -> tuple[int, int] | None:
        if self.exon and "/" in self.exon:
            a, b = self.exon.split("/")
            try:
                return int(a.split("-")[0]), int(b)
            except ValueError:
                return None
        return None


def _num(v) -> float | None:
    """VEP dbNSFP fields come back as '.,0.927,.' per-transcript lists; take the max numeric value."""
    if v is None:
        return None
    if isinstance(v, (int, float)):
        return float(v)
    vals = []
    for part in str(v).split(","):
        try:
            vals.append(float(part))
        except ValueError:
            pass
    return max(vals) if vals else None


def annotate(variant: Variant, gene: str | None = None) -> Annotation:
    region = f"{variant.chrom}:{variant.pos}-{variant.pos + len(variant.ref) - 1}:1/{variant.alt}"
    if not variant.is_snv:
        # VEP region notation for indels: use the VCF-style HGVS-free endpoint via a VCF line instead.
        return _annotate_vcf(variant, gene)
    params = _params()
    data = get_json(f"{ENSEMBL}/vep/human/region/{region}", params=params, ttl=30 * 86400, timeout=120)
    return _pick(data, gene)


def _params() -> dict:
    return {
        "REVEL": 1, "AlphaMissense": 1, "SpliceAI": 2, "CADD": 1, "mane": 1, "hgvs": 1, "numbers": 1,
        "refseq": 1, "canonical": 1, "dbNSFP": "REVEL_score,BayesDel_addAF_score",
    }


def _annotate_vcf(variant: Variant, gene: str | None) -> Annotation:
    from ..http import post_json
    line = f"{variant.chrom} {variant.pos} . {variant.ref} {variant.alt} . . ."
    data = post_json(f"{ENSEMBL}/vep/human/region", {"variants": [line], **_params()}, ttl=30 * 86400, timeout=120)
    return _pick(data, gene)


def _pick(data, gene: str | None) -> Annotation:
    if not data or isinstance(data, dict):
        raise SourceError(f"Ensembl VEP returned no annotation: {data}")
    v = data[0]
    tcs = v.get("transcript_consequences") or []
    if gene:
        tcs_g = [t for t in tcs if (t.get("gene_symbol") or "").upper() == gene.upper()]
        tcs = tcs_g or tcs
    if not tcs:
        raise SourceError("VEP found no transcript consequence for this variant (intergenic?)")

    def rank(t):  # MANE Select RefSeq first, then MANE Ensembl, then canonical
        return (
            not t.get("mane_select"),
            not (t.get("transcript_id") or "").startswith("NM_"),
            not t.get("canonical"),
        )

    t = sorted(tcs, key=rank)[0]
    # REVEL / AlphaMissense live on Ensembl transcripts; borrow from the matching ENST if missing on NM_.
    siblings = [x for x in tcs if x.get("mane_select") == t.get("mane_select") and x is not t]
    def first(key):
        for x in [t] + siblings:
            if x.get(key) not in (None, ""):
                return x.get(key)
        return None

    aa = (t.get("amino_acids") or "").split("/")
    am = first("alphamissense") or {}
    colocated = v.get("colocated_variants") or []
    return Annotation(
        gene=t.get("gene_symbol", ""),
        transcript=t.get("transcript_id", ""),
        mane=bool(t.get("mane_select")),
        hgvsc=t.get("hgvsc") or "",
        hgvsp=(t.get("hgvsp") or "").replace("%3D", "="),
        consequences=t.get("consequence_terms") or [],
        impact=t.get("impact", ""),
        exon=t.get("exon"),
        intron=t.get("intron"),
        protein_pos=t.get("protein_start"),
        ref_aa=aa[0] if aa and aa[0] else None,
        alt_aa=aa[1] if len(aa) > 1 else None,
        revel=_num(first("revel_score") or first("revel")),
        alphamissense=_num(am.get("am_pathogenicity")),
        alphamissense_class=am.get("am_class"),
        spliceai=first("spliceai") or {},
        cadd_phred=_num(first("cadd_phred")),
        bayesdel=_num(first("bayesdel_addaf_score")),
        rsids=[c["id"] for c in colocated if str(c.get("id", "")).startswith("rs")],
        existing_clinsig=sorted({s for c in colocated for s in c.get("clin_sig") or []}),
    )


# --- Calibrated thresholds (ClinGen SVI) ---------------------------------------------------------
# REVEL: Pejaver et al. 2022, Am J Hum Genet, PMID 36413997.
REVEL_PP3 = [(0.932, "Strong"), (0.773, "Moderate"), (0.644, "Supporting")]
REVEL_BP4 = [(0.016, "Strong"), (0.183, "Moderate"), (0.290, "Supporting")]
# SpliceAI: Walker et al. 2023, Am J Hum Genet, PMID 37536282 (ClinGen SVI Splicing Subgroup).
SPLICEAI_PP3 = 0.20
SPLICEAI_BP4 = 0.10


def revel_strength(score: float | None) -> tuple[str | None, str | None]:
    """Return (PP3 strength, BP4 strength) for a REVEL score; at most one is set."""
    if score is None:
        return None, None
    for cut, s in REVEL_PP3:
        if score >= cut:
            return s, None
    for cut, s in REVEL_BP4:
        if score <= cut:
            return None, s
    return None, None
