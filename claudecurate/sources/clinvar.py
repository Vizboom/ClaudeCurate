"""Step 9a: ClinVar submissions for the variant, and other variants at the same codon (PS1 / PM5)."""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from collections import Counter
from dataclasses import dataclass, field

from ..http import get_json, get_text
from ..variant import Variant
from .ncbi import EUTILS, esearch

ACMG_CODE = re.compile(r"\b(PVS1|PS[1-4]|PM[1-6]|PP[1-5]|BA1|BS[1-4]|BP[1-7])(?:[_ ]?(?:Very ?Strong|Strong|Moderate|Supporting|VS|S|M|P|Sup|Mod|Str))?\b", re.I)


@dataclass
class Submission:
    scv: str
    submitter: str
    classification: str
    review_status: str
    last_evaluated: str
    submitted: str
    condition: str
    moi: str
    origin: str
    affected_status: str
    method: str
    criteria: list[str]
    comment: str
    pmids: list[str]


@dataclass
class ClinVarRecord:
    variation_id: str
    title: str
    aggregate: str
    review_status: str
    last_evaluated: str
    conditions: list[str]
    submissions: list[Submission] = field(default_factory=list)

    @property
    def url(self) -> str:
        return f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{self.variation_id}/"

    @property
    def by_classification(self) -> Counter:
        return Counter(s.classification for s in self.submissions)

    @property
    def all_pmids(self) -> list[str]:
        return list(dict.fromkeys(p for s in self.submissions for p in s.pmids))


@dataclass
class CodonVariant:
    variation_id: str
    title: str
    protein_change: str
    classification: str
    review_status: str
    same_aa_change: bool


def _t(e: ET.Element | None, path: str = "") -> str:
    x = e.find(path) if (e is not None and path) else e
    return re.sub(r"\s+", " ", "".join(x.itertext())).strip() if x is not None else ""


def records_for(variant: Variant) -> list[ClinVarRecord]:
    """ClinVar records whose GRCh38 position and alleles exactly match the variant."""
    end = variant.pos + max(len(variant.ref), 1) - 1
    _, ids = esearch("clinvar", f"{variant.chrom}[chr] AND {variant.pos}:{end}[chrpos38]", retmax=50)
    out = []
    for vid in ids:
        rec = _vcv(vid, variant)
        if rec:
            out.append(rec)
    return out


def _vcv(vid: str, variant: Variant) -> ClinVarRecord | None:
    xml = get_text(f"{EUTILS}/efetch.fcgi", {"db": "clinvar", "id": vid, "rettype": "vcv", "is_variationid": "true"}, timeout=90)
    root = ET.fromstring(xml)
    va = root.find(".//VariationArchive")
    if va is None:
        return None
    # Confirm alleles match (the position search also returns other alleles at the same base).
    loc = va.find(".//SimpleAllele/Location/SequenceLocation[@Assembly='GRCh38']")
    if loc is not None and loc.get("referenceAlleleVCF") and loc.get("alternateAlleleVCF"):
        if (loc.get("referenceAlleleVCF"), loc.get("alternateAlleleVCF")) != (variant.ref, variant.alt) or \
                int(loc.get("positionVCF", variant.pos)) != variant.pos:
            return None
    agg = va.find(".//Classifications/GermlineClassification")
    rec = ClinVarRecord(
        variation_id=vid,
        title=va.get("VariationName", ""),
        aggregate=_t(agg, "Description") if agg is not None else "",
        review_status=_t(agg, "ReviewStatus") if agg is not None else "",
        last_evaluated=(agg.get("DateLastEvaluated", "") if agg is not None else ""),
        conditions=sorted({_t(n) for n in va.findall(".//RCVList//ClassifiedCondition")}),
    )
    for ca in va.findall(".//ClinicalAssertion"):
        acc = ca.find("ClinVarAccession")
        cls = ca.find("Classification")
        comments = " ".join(_t(c) for c in ca.findall(".//Comment"))
        traits = [_t(e) for e in ca.findall("TraitSet/Trait/Name/ElementValue[@Type='Preferred']")]
        samples = ca.findall("ObservedInList/ObservedIn")
        affected = sorted({_t(s, "Sample/AffectedStatus") for s in samples if _t(s, "Sample/AffectedStatus")})
        origins = sorted({_t(s, "Sample/Origin") for s in samples if _t(s, "Sample/Origin")})
        methods = sorted({_t(s, "Method/MethodType") for s in samples if _t(s, "Method/MethodType")})
        obs_desc = " ".join(_t(a) for s in samples for a in s.findall("ObservedData/Attribute[@Type='Description']")
                            if _t(a) and _t(a) != "not provided")
        text = " ".join(x for x in (comments, obs_desc) if x)
        pmids = [i.text for c in ca.iter("Citation") for i in c.findall("ID") if i.get("Source") == "PubMed" and i.text]
        rec.submissions.append(Submission(
            scv=f"{acc.get('Accession')}.{acc.get('Version')}" if acc is not None else "",
            submitter=acc.get("SubmitterName", "") if acc is not None else "",
            classification=(_t(cls, "GermlineClassification") or _t(cls, "Description")) if cls is not None else "",
            review_status=_t(cls, "ReviewStatus") if cls is not None else "",
            last_evaluated=cls.get("DateLastEvaluated", "") if cls is not None else "",
            submitted=ca.get("SubmissionDate", ""),
            condition="; ".join(traits),
            moi=_t(ca.find("AttributeSet/Attribute[@Type='ModeOfInheritance']")),
            origin=", ".join(origins),
            affected_status=", ".join(affected),
            method=", ".join(methods),
            criteria=extract_criteria(text),
            comment=text[:1500],
            pmids=list(dict.fromkeys(pmids)),
        ))
    order = {"Pathogenic": 0, "Likely pathogenic": 1, "Uncertain significance": 2, "Likely benign": 3, "Benign": 4}
    rec.submissions.sort(key=lambda s: (order.get(s.classification, 5), s.last_evaluated or ""), reverse=False)
    return rec


def extract_criteria(text: str) -> list[str]:
    """ACMG/AMP codes a submitter quoted in their free-text evidence (e.g. 'PS4_Moderate, PM2')."""
    return list(dict.fromkeys(m.group(0).upper().replace(" ", "_") for m in ACMG_CODE.finditer(text or "")))


def same_codon(gene: str, protein_short: str | None, alt_aa: str | None) -> list[CodonVariant]:
    """Other ClinVar variants at the same amino-acid residue (e.g. R614) for PS1 / PM5."""
    if not protein_short:
        return []
    _, ids = esearch("clinvar", f"{gene}[gene] AND {protein_short}[variant name]", retmax=100)
    if not ids:
        return []
    d = get_json(f"{EUTILS}/esummary.fcgi", {"db": "clinvar", "id": ",".join(ids), "retmode": "json"})
    res = d.get("result", {})
    out = []
    for uid in res.get("uids", []):
        r = res[uid]
        changes = [c.strip() for c in (r.get("protein_change") or "").split(",")]
        hit = next((c for c in changes if re.fullmatch(rf"{re.escape(protein_short)}[A-Z*]+", c)), None)
        if not hit:
            continue
        gc = r.get("germline_classification") or {}
        out.append(CodonVariant(
            variation_id=uid, title=r.get("title", ""), protein_change=hit,
            classification=gc.get("description", ""), review_status=gc.get("review_status", ""),
            same_aa_change=bool(alt_aa) and hit == f"{protein_short}{alt_aa}",
        ))
    return out


_P_TITLE = re.compile(r"^(?P<tx>[A-Z]{2}_\d+)(?:\.\d+)?\(.*?\):c\.\S+ \(p\.(?P<ref>[A-Z][a-z]{2})(?P<pos>\d+)(?P<alt>[A-Z][a-z]{2})\)$")
_CLASS_QUERIES = {
    "P/LP": "(clinsig_pathogenic[prop] OR clinsig_likely_pathogenic[prop])",
    "B/LB": "(clinsig_benign[prop] OR clinsig_likely_benign[prop])",
}


@dataclass
class MissenseMap:
    """ClinVar-classified missense variants along the protein (for domain and hotspot analysis)."""
    transcript: str
    variants: list[tuple[int, str, str]]   # (residue, change such as R614C, "P/LP" or "B/LB")
    totals: dict[str, int]                 # ClinVar counts per class before any cap
    skipped_other_transcript: int = 0
    capped: bool = False


def classified_missense(gene: str, transcript: str | None, cap: int = 1500) -> MissenseMap:
    """P/LP and B/LB missense variants in the gene, positioned on the curation's transcript.

    Positions are read from ClinVar's preferred names (NM_...(GENE):c.X (p.Arg614Cys)); a record named on
    another transcript is left out rather than risk wrong numbering.
    """
    from .insilico import AA3
    one = {v: k for k, v in AA3.items()}
    want = (transcript or "").split(".")[0]
    out, totals, skipped, capped = [], {}, 0, False
    for cls, q in _CLASS_QUERIES.items():
        n, ids = esearch("clinvar", f'{gene}[gene] AND "missense variant"[molecular consequence] AND {q}', retmax=cap)
        totals[cls] = n
        capped |= n > cap
        for i in range(0, len(ids), 300):
            chunk = ids[i:i + 300]
            res = get_json(f"{EUTILS}/esummary.fcgi", {"db": "clinvar", "id": ",".join(chunk), "retmode": "json"})
            for vid in chunk:
                m = _P_TITLE.match((res.get("result", {}).get(vid) or {}).get("title", ""))
                if not m:
                    continue
                if want and m["tx"] != want:
                    skipped += 1
                    continue
                ref, alt = one.get(m["ref"]), one.get(m["alt"])
                if ref and alt:
                    pos = int(m["pos"])
                    out.append((pos, f"{ref}{pos}{alt}", cls))
    return MissenseMap(transcript or "", sorted(set(out)), totals, skipped, capped)
