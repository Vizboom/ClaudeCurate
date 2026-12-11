"""Step 8: protein function, domains overlapping the variant, and wider PubMed context.

Domain and function data come from UniProt (DECIPHER's protein view draws on the same UniProt/Pfam
annotation, and DECIPHER's API needs an institutional key), with DECIPHER deep links for review.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from ..http import get_json
from .insilico import AA3, Annotation
from .ncbi import Article, esearch, fetch_articles

UNIPROT = "https://rest.uniprot.org/uniprotkb"
REGION_TYPES = {"Domain", "Region", "Repeat", "Topological domain", "Transmembrane", "Intramembrane",
                "Zinc finger", "Motif", "Coiled coil", "Compositional bias", "Active site", "Binding site",
                "Site", "Calcium binding", "DNA binding"}


@dataclass
class ProteinContext:
    accession: str
    length: int
    function: str
    diseases: list[dict]
    features_at_position: list[dict]
    all_regions: list[dict]
    same_residue_variants: list[dict]
    nearby_disease_variants: int
    residue_check: str
    domain_literature: list[Article] = field(default_factory=list)
    variant_literature: list[Article] = field(default_factory=list)
    variant_literature_query: str = ""
    decipher_url: str = ""
    name: str = ""
    sequence: str = field(default="", repr=False)

    @property
    def url(self) -> str:
        return f"https://www.uniprot.org/uniprotkb/{self.accession}/entry"


def protein_context(gene: str, ann: Annotation | None, window: int = 10) -> ProteinContext:
    q = f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true"
    hits = get_json(f"{UNIPROT}/search", {"query": q, "fields": "accession", "format": "json", "size": 1}).get("results", [])
    if not hits:
        raise LookupError(f"No reviewed UniProt entry for {gene}")
    acc = hits[0]["primaryAccession"]
    entry = get_json(f"{UNIPROT}/{acc}", {"format": "json"})

    function = " ".join(
        t["value"] for c in entry.get("comments", []) if c.get("commentType") == "FUNCTION" for t in c.get("texts", [])
    )
    diseases = [
        {"name": c["disease"].get("diseaseId", ""), "acronym": c["disease"].get("acronym", ""),
         "omim": c["disease"].get("diseaseCrossReference", {}).get("id", ""), "note": c["disease"].get("description", "")}
        for c in entry.get("comments", []) if c.get("commentType") == "DISEASE" and c.get("disease")
    ]
    seq = entry.get("sequence", {}).get("value", "")
    pos = ann.protein_pos if ann else None

    regions, at_pos, same, nearby = [], [], [], 0
    for f in entry.get("features", []):
        loc = f.get("location", {})
        s, e = loc.get("start", {}).get("value"), loc.get("end", {}).get("value")
        if s is None or e is None:
            continue
        item = {"type": f["type"], "start": s, "end": e, "description": f.get("description", ""),
                "pmids": [ev["id"] for ev in f.get("evidences", []) if ev.get("source") == "PubMed"]}
        if f["type"] in REGION_TYPES:
            regions.append(item)
            if pos and s <= pos <= e:
                at_pos.append(item)
        if f["type"] == "Natural variant" and pos:
            alt = f.get("alternativeSequence", {})
            item["change"] = f"{alt.get('originalSequence', '')}{s}{'/'.join(alt.get('alternativeSequences', []))}"
            item["id"] = f.get("featureId", "")
            if s == pos:
                same.append(item)
            elif abs(s - pos) <= window and "in " in item["description"]:
                nearby += 1

    check = "not applicable (no protein change)"
    if pos and ann and ann.ref_aa:
        if pos <= len(seq) and seq[pos - 1] == ann.ref_aa:
            check = f"UniProt {acc} residue {pos} is {AA3.get(ann.ref_aa, ann.ref_aa)}: numbering matches {ann.transcript}"
        else:
            got = seq[pos - 1] if pos <= len(seq) else "beyond end"
            check = (f"WARNING: UniProt {acc} residue {pos} is {got}, not {ann.ref_aa}; the canonical isoform "
                     f"differs from {ann.transcript}, so domain positions below may be offset")

    ctx = ProteinContext(
        accession=acc, length=len(seq), function=function, diseases=diseases,
        features_at_position=at_pos, all_regions=regions, same_residue_variants=same,
        nearby_disease_variants=nearby, residue_check=check,
        decipher_url=f"https://www.deciphergenomics.org/gene/{gene}/overview/protein-genomic-info",
        name=entry.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value", ""),
        sequence=seq,
    )
    ctx.domain_literature = _search(f"{gene}[tiab] AND (domain[tiab] OR structure[tiab] OR mechanism[tiab]) "
                                    f"AND (review[pt] OR structure[tiab])", 8)
    if ann:
        ctx.variant_literature_query = variant_query(gene, ann)
        ctx.variant_literature = _search(ctx.variant_literature_query, 25)
    return ctx


def variant_query(gene: str, ann: Annotation) -> str:
    """PubMed query using the c. and p. forms people actually write in abstracts."""
    terms = []
    if ann.hgvsc and ":" in ann.hgvsc:
        c = ann.hgvsc.split(":", 1)[1]
        terms += [f'"{c}"', f'"{c[2:]}"']
    if ann.ref_aa and ann.alt_aa and ann.protein_pos:
        r1, a1, p = ann.ref_aa, ann.alt_aa.replace("*", "X"), ann.protein_pos
        r3, a3 = AA3.get(ann.ref_aa, ""), AA3.get(ann.alt_aa, "")
        terms += [f'"{r1}{p}{a1}"', f'"p.{r1}{p}{a1}"', f'"{r3}{p}{a3}"', f'"p.{r3}{p}{a3}"']
        if ann.alt_aa == "*":
            terms += [f'"{r1}{p}*"', f'"{r3}{p}*"']
    terms = list(dict.fromkeys(terms))
    return f"{gene}[tiab] AND ({' OR '.join(terms)})" if terms else f"{gene}[tiab]"


def _search(term: str, n: int) -> list[Article]:
    _, ids = esearch("pubmed", term, retmax=n, sort="relevance")
    arts = fetch_articles(ids)
    return [arts[i] for i in ids if i in arts]
