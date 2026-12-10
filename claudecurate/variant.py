"""Parsing of the user's variant input into a normalised GRCh38 VCF-style variant."""

from __future__ import annotations

import re
from dataclasses import dataclass

from .http import SourceError, get_json

ENSEMBL = "https://rest.ensembl.org"

_COORD = re.compile(
    r"""^\s*(?:chr)?(?P<chrom>[0-9]{1,2}|X|Y|MT?)       # chromosome
        \s*[-:_\s]\s*(?:g\.)?(?P<pos>[0-9][0-9,]*)          # position
        \s*[-:_\s]?\s*(?P<ref>[ACGTN]+)                     # ref
        \s*(?:>|-|/|_|\s)\s*(?P<alt>[ACGTN]+)\s*$""",
    re.IGNORECASE | re.VERBOSE,
)
_HGVS = re.compile(r"^\s*(?:N[MRC]_|ENST|LRG_)\S*:[cgnm]\.\S+\s*$")


@dataclass
class Variant:
    chrom: str
    pos: int
    ref: str
    alt: str
    assembly: str = "GRCh38"
    input_text: str = ""
    lifted_from: str | None = None  # e.g. "GRCh37 19:38948185" if we lifted the input over

    @property
    def gnomad_id(self) -> str:
        return f"{self.chrom}-{self.pos}-{self.ref}-{self.alt}"

    @property
    def label(self) -> str:
        return f"chr{self.chrom}:{self.pos} {self.ref}>{self.alt} ({self.assembly})"

    @property
    def is_snv(self) -> bool:
        return len(self.ref) == 1 and len(self.alt) == 1


def parse_variant(text: str, assembly: str = "GRCh38") -> Variant:
    """Accept ``19-38457545-C-T``, ``chr19:38457545 C>T``, ``19:g.38457545C>T`` or a transcript HGVS.

    GRCh37 coordinates are lifted to GRCh38 with the Ensembl REST mapping service, because gnomAD v4,
    the ClinVar chrpos38 index and the VEP plugins used downstream are all GRCh38.
    """
    text = text.strip()
    m = _COORD.match(text)
    if m:
        v = Variant(
            chrom="MT" if m["chrom"].upper() in ("M", "MT") else m["chrom"].upper(),
            pos=int(m["pos"].replace(",", "")),
            ref=m["ref"].upper(),
            alt=m["alt"].upper(),
            assembly=assembly,
            input_text=text,
        )
        if assembly.upper() in ("GRCH37", "HG19"):
            v = _lift_to_38(v)
        return v
    if _HGVS.match(text):
        return _from_hgvs(text)
    raise ValueError(
        f"Could not read variant '{text}'. Use chrom-pos-ref-alt (e.g. 19-38457545-C-T), "
        "chr19:38457545 C>T, or a transcript HGVS such as NM_000540.3:c.1840C>T."
    )


def _lift_to_38(v: Variant) -> Variant:
    end = v.pos + len(v.ref) - 1
    data = get_json(f"{ENSEMBL}/map/human/GRCh37/{v.chrom}:{v.pos}..{end}:1/GRCh38", ttl=30 * 86400)
    maps = data.get("mappings") or []
    if len(maps) != 1:
        raise SourceError(f"GRCh37 position {v.chrom}:{v.pos} did not map uniquely to GRCh38 ({len(maps)} mappings)")
    mapped = maps[0]["mapped"]
    ref, alt = v.ref, v.alt
    if mapped["strand"] == -1:
        ref, alt = _revcomp(ref), _revcomp(alt)
    return Variant(mapped["seq_region_name"], mapped["start"], ref, alt, "GRCh38", v.input_text,
                   lifted_from=f"GRCh37 {v.chrom}:{v.pos}")


def _from_hgvs(text: str) -> Variant:
    """Resolve a transcript HGVS to genomic coordinates using VEP's VCF-string output."""
    data = get_json(f"{ENSEMBL}/vep/human/hgvs/{text}", params={"vcf_string": 1}, ttl=30 * 86400)
    if not data:
        raise SourceError(f"Ensembl could not resolve {text}")
    vcf = data[0].get("vcf_string")
    if not vcf:
        raise SourceError(f"Ensembl returned no genomic position for {text}")
    chrom, pos, ref, alt = vcf.split("-")
    return Variant(chrom, int(pos), ref, alt, "GRCh38", text)


def _revcomp(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
