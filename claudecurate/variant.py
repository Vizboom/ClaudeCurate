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
_HGVS = re.compile(r"^\s*(?:N[MRCP]_|ENS[TP]|LRG_|[A-Z0-9][A-Z0-9-]*)\S*:[cgnmp]\.\S+\s*$", re.IGNORECASE)
_BARE_HGVS = re.compile(r"^\s*[cnp]\.\S+\s*$", re.IGNORECASE)          # c.1840C>T or p.Arg614Cys
_RSID = re.compile(r"^\s*rs[0-9]+\s*$", re.IGNORECASE)
_PROTEIN_SHORT = re.compile(r"^\s*(?:p\.)?([A-Z])([0-9]+)([A-Z*])\s*$")   # R614C


def _clean(text: str) -> str:
    """Tidy forms copied from ClinVar or papers: NM_000540.3(RYR1):c.1840C>T (p.Arg614Cys) -> NM_000540.3:c.1840C>T."""
    text = text.strip().replace("\u2009", " ").replace("\u00a0", " ")
    text = re.sub(r"\s*\((?:p\.)?[A-Za-z*?=0-9_]+\)\s*$", "", text)   # trailing (p.Arg614Cys)
    text = re.sub(r"\(([A-Za-z0-9-]+)\):", ":", text)                    # transcript(GENE):
    return text.strip()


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


def parse_variant(text: str, assembly: str = "GRCh38", gene: str | None = None) -> Variant:
    """Read the variant the way curators write it.

    Accepted: ``19-38457545-C-T``, ``chr19:38457545 C>T``, ``19:g.38457545C>T``, a transcript or gene HGVS
    (``NM_000540.3:c.1840C>T``, ``RYR1:c.1840C>T``, ``RYR1:p.Arg614Cys``), a ClinVar-style name
    (``NM_000540.3(RYR1):c.1840C>T (p.Arg614Cys)``), a bare ``c.1840C>T`` / ``p.Arg614Cys`` / ``R614C`` (read
    against the gene entered), or an rsID.

    GRCh37 coordinates are lifted to GRCh38 with the Ensembl REST mapping service, because gnomAD v4,
    the ClinVar chrpos38 index and the VEP plugins used downstream are all GRCh38. Coordinates are checked
    against the reference genome, so a position given on the wrong build is caught here rather than
    silently giving empty gnomAD, ClinVar and in-silico results.
    """
    text = _clean(text)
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
        _check_reference(v, given_as=assembly)
        return normalise(v)
    if _RSID.match(text):
        return _from_rsid(text.strip().lower())
    short = _PROTEIN_SHORT.match(text)
    if short and gene:
        return _from_hgvs(f"{gene}:p.{short[1]}{short[2]}{short[3]}", text)
    if _BARE_HGVS.match(text):
        if not gene:
            raise ValueError(f"'{text}' needs a gene or transcript, e.g. RYR1:{text}")
        return _from_hgvs(f"{gene}:{text}", text)
    if _HGVS.match(text):
        return _from_hgvs(text, text)
    raise ValueError(
        f"Could not read variant '{text}'. Use chrom-pos-ref-alt (e.g. 19-38457545-C-T), chr19:38457545 C>T, "
        "an HGVS such as NM_000540.3:c.1840C>T or RYR1:p.Arg614Cys, or an rsID."
    )


def _check_reference(v: Variant, given_as: str) -> None:
    """Make sure the reference allele is really at that GRCh38 position; suggest the other build if not."""
    if v.chrom == "MT" or not v.ref or set(v.ref) - set("ACGT"):
        return
    end = v.pos + len(v.ref) - 1
    try:
        seq = (get_json(f"{ENSEMBL}/sequence/region/human/{v.chrom}:{v.pos}..{end}:1", allow_400=True)
               or {}).get("seq", "").upper()
    except SourceError:
        return  # Ensembl unreachable: don't block the curation over a check
    if not seq or seq == v.ref:
        return
    hint = ""
    if given_as.upper() == "GRCH38":
        try:
            as37 = _lift_to_38(Variant(v.chrom, v.pos, v.ref, v.alt, "GRCh37"))
            seq37 = (get_json(f"{ENSEMBL}/sequence/region/human/{as37.chrom}:{as37.pos}..{as37.pos + len(as37.ref) - 1}:1")
                     or {}).get("seq", "").upper()
            if seq37 == as37.ref:
                hint = " It does match GRCh37: choose GRCh37 under Coordinates and start again."
        except Exception:
            pass
    where = f"GRCh38 chr{v.chrom}:{v.pos}" + (f" (lifted from {v.lifted_from})" if v.lifted_from else "")
    raise ValueError(f"The reference sequence at {where} is {seq}, not {v.ref}. Check the position, the alleles "
                     f"and the genome build.{hint}")


def _from_rsid(rsid: str) -> Variant:
    data = get_json(f"{ENSEMBL}/variant_recoder/human/{rsid}", params={"vcf_string": 1}) or []
    options = sorted({s for item in data for allele in item.values() if isinstance(allele, dict)
                      for s in allele.get("vcf_string", []) if not s.startswith("LRG")})
    if not options:
        raise ValueError(f"Ensembl does not know {rsid}.")
    if len(options) > 1:
        raise ValueError(f"{rsid} has more than one alternative allele. Enter the one you mean: " + ", ".join(options))
    chrom, pos, ref, alt = options[0].split("-")
    return normalise(Variant(chrom, int(pos), ref, alt, "GRCh38", rsid))


def _lift_to_38(v: Variant) -> Variant:
    end = v.pos + len(v.ref) - 1
    data = get_json(f"{ENSEMBL}/map/human/GRCh37/{v.chrom}:{v.pos}..{end}:1/GRCh38")
    maps = data.get("mappings") or []
    if len(maps) != 1:
        raise SourceError(f"GRCh37 position {v.chrom}:{v.pos} did not map uniquely to GRCh38 ({len(maps)} mappings)")
    mapped = maps[0]["mapped"]
    ref, alt = v.ref, v.alt
    if mapped["strand"] == -1:
        ref, alt = _revcomp(ref), _revcomp(alt)
    return Variant(mapped["seq_region_name"], mapped["start"], ref, alt, "GRCh38", v.input_text,
                   lifted_from=f"GRCh37 {v.chrom}:{v.pos}")


def _from_hgvs(hgvs: str, original: str) -> Variant:
    """Resolve an HGVS to GRCh38 coordinates using VEP's VCF-string output."""
    try:
        data = get_json(f"{ENSEMBL}/vep/human/hgvs/{hgvs}", params={"vcf_string": 1}, allow_400=True)
    except SourceError:
        raise
    if not data or isinstance(data, dict):
        raise ValueError(f"Ensembl could not read '{original}'. Check the transcript version and the notation.")
    options = sorted({d.get("vcf_string") for d in data if d.get("vcf_string")})
    if not options:
        raise ValueError(f"Ensembl returned no genomic position for '{original}'.")
    if len(options) > 1:
        raise ValueError(f"'{original}' matches more than one genomic change: {', '.join(options)}. "
                         "Enter the genomic coordinates or a c. HGVS instead.")
    chrom, pos, ref, alt = options[0].split("-")
    return normalise(Variant(chrom, int(pos), ref, alt, "GRCh38", original))


def normalise(v: Variant, window: int = 150) -> Variant:
    """Left-align and trim an indel the way gnomAD and ClinVar store it (vt/bcftools normalisation).

    Ensembl's VCF strings can sit an indel at its right-most position in a repeat (CFTR p.Phe508del comes back
    as 7-117559591-TCTT-T, gnomAD has 7-117559590-ATCT-A), which would make gnomAD and the ClinVar position
    search miss it.
    """
    if v.is_snv or v.chrom == "MT":
        return v
    try:
        lo = max(1, v.pos - window)
        up = (get_json(f"{ENSEMBL}/sequence/region/human/{v.chrom}:{lo}..{v.pos - 1}:1") or {}).get("seq", "").upper()
    except SourceError:
        return v
    pos, ref, alt = v.pos, v.ref, v.alt
    while True:
        changed = False
        if ref and alt and ref[-1] == alt[-1]:
            ref, alt, changed = ref[:-1], alt[:-1], True
        if not ref or not alt:
            idx = pos - 1 - lo  # index of the base before pos in `up`
            if idx < 0:
                return v  # ran past the fetched window; keep Ensembl's representation
            base = up[idx]
            ref, alt, pos, changed = base + ref, base + alt, pos - 1, True
        if not changed:
            break
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    if (pos, ref, alt) == (v.pos, v.ref, v.alt):
        return v
    return Variant(v.chrom, pos, ref, alt, v.assembly, v.input_text, v.lifted_from)


def _revcomp(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
