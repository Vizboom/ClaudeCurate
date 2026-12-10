"""Step 10: HGMD / Mastermind input, plus categorisation of every PMID the curation turned up.

HGMD Professional has no public API and its licence does not allow automated scraping, so the
curator pastes what they see (accession, class, PMIDs). Mastermind has an API that needs a
personal token; when one is given we query it, otherwise a pasted export works the same way.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from ..http import SourceError, get_json
from .insilico import AA3, Annotation
from .ncbi import Article, fetch_articles

HGMD_CLASSES = {
    "DM": "Disease-causing mutation",
    "DM?": "Likely disease-causing (uncertain)",
    "DP": "Disease-associated polymorphism",
    "DFP": "Disease-associated polymorphism with functional evidence",
    "FP": "Functional polymorphism (in vitro/in vivo effect)",
    "R": "Retired record",
}

CATEGORIES = [
    ("Functional study", r"\bfunctional\b|in vitro|\bassay|expressed in|HEK ?293|knock-?in|electrophysiolog|patch[- ]clamp|"
                         r"calcium release|enzyme activity|minigene|RNA analysis|splicing assay|western blot|\bcells?\b.*transfect"),
    ("Animal model", r"\bmice\b|\bmouse\b|zebrafish|drosophila|\brat\b|porcine|\bpig\b|knock-?out|animal model"),
    ("Case report / series", r"\bproband|case report|\bpatients?\b|\bfamil(y|ies)\b|\bpedigree|\bkindred|\bboy\b|\bgirl\b|\bchild\b"),
    ("Segregation", r"segregat|co-?segregat|affected (relatives|family members)|LOD score|linkage"),
    ("De novo", r"de novo"),
    ("Compound het / homozygous", r"compound heterozyg|homozyg|biallelic|in trans\b"),
    ("Cohort / screening", r"\bcohort\b|screen(ed|ing)\b|\bseries of\b|\bregistry\b|exome sequencing of|panel sequencing|consecutive"),
    ("Population / frequency", r"allele frequency|population|prevalence|carrier frequency|gnomAD|ExAC|controls?\b"),
    ("Review / guideline", r"\breview\b|guideline|consensus|recommendation"),
]

# Which ACMG/AMP criteria each category can inform (for the curator; not applied automatically).
INFORMS = {
    "Functional study": "PS3 / BS3",
    "Animal model": "PS3 (supporting at most, per SVI)",
    "Case report / series": "PS4 / PM3 / PP4",
    "Segregation": "PP1 / BS4",
    "De novo": "PS2 / PM6",
    "Compound het / homozygous": "PM3 / BP2",
    "Cohort / screening": "PS4 / BS2",
    "Population / frequency": "BA1 / BS1 / PM2",
}


@dataclass
class HgmdEntry:
    accession: str
    hgmd_class: str
    phenotype: str
    pmids: list[str]


@dataclass
class LiteratureItem:
    article: Article
    sources: list[str]
    categories: list[str]
    mentions_variant: bool
    informs: list[str] = field(default_factory=list)


def parse_hgmd(text: str) -> list[HgmdEntry]:
    """Read pasted HGMD rows. Accepts free text; picks up accessions (CM910349), classes and PMIDs.

    One entry per line that contains an accession, otherwise a single entry for the whole paste.
    """
    entries = []
    lines = [l for l in (text or "").splitlines() if l.strip()]
    acc_re = re.compile(r"\b(C[MSDGIXRPEN]\d{6})\b")
    for line in lines:
        acc = acc_re.search(line)
        if not acc:
            continue
        entries.append(HgmdEntry(
            accession=acc.group(1),
            hgmd_class=_hgmd_class(line),
            phenotype=_phenotype(line, acc.group(1)),
            pmids=_pmids(line),
        ))
    if not entries and text.strip():
        entries.append(HgmdEntry(accession="", hgmd_class=_hgmd_class(text), phenotype="", pmids=_pmids(text)))
    return entries


def _hgmd_class(s: str) -> str:
    m = re.search(r"(?<![A-Za-z])(DM\?|DFP|DM|DP|FP)(?![A-Za-z])", s)
    return m.group(1) if m else ""


def _phenotype(line: str, acc: str) -> str:
    rest = line.replace(acc, " ")
    rest = re.sub(r"(?<![A-Za-z])(DM\?|DFP|DM|DP|FP)(?![A-Za-z])", " ", rest)
    rest = re.sub(r"PMID:?\s*\d+|\b\d{6,9}\b", " ", rest)
    return re.sub(r"[\t|,;]+", " ", re.sub(r"\s+", " ", rest)).strip(" -")[:200]


def _pmids(s: str) -> list[str]:
    found = re.findall(r"PMID:?\s*(\d{5,9})", s, re.I)
    if not found:
        found = re.findall(r"(?<![\d.])(\d{7,8})(?![\d.])", s)  # bare PMIDs in exports
    return list(dict.fromkeys(found))


def mastermind_articles(token: str, gene: str, ann: Annotation | None) -> list[str]:
    """PMIDs Mastermind associates with the variant (Mastermind API v2, personal token required)."""
    if not ann or not ann.protein_short or not ann.alt_aa:
        raise SourceError("Mastermind search needs a protein change (missense / nonsense)")
    var = f"{ann.protein_short}{ann.alt_aa.replace('*', 'X')}"
    data = get_json("https://mastermind.genomenon.com/api/v2/articles",
                    {"api_token": token, "gene": gene, "variant": var}, ttl=7 * 86400)
    arts = data.get("articles") if isinstance(data, dict) else data
    return [str(a.get("pmid")) for a in arts or [] if a.get("pmid")]


def variant_terms(ann: Annotation | None) -> list[str]:
    if not ann:
        return []
    terms = []
    if ann.hgvsc and ":" in ann.hgvsc:
        c = ann.hgvsc.split(":", 1)[1]
        terms += [c, c[2:]]
    if ann.ref_aa and ann.alt_aa and ann.protein_pos:
        p = ann.protein_pos
        terms += [f"{ann.ref_aa}{p}{ann.alt_aa}", f"{AA3.get(ann.ref_aa, '')}{p}{AA3.get(ann.alt_aa, '')}"]
        if ann.alt_aa == "*":
            terms += [f"{ann.ref_aa}{p}X", f"{AA3.get(ann.ref_aa, '')}{p}Ter"]
    return [t for t in dict.fromkeys(terms) if t]


AA_NAME = {"A": "alanine", "R": "arginine", "N": "asparagine", "D": "aspartate|aspartic acid", "C": "cysteine",
           "Q": "glutamine", "E": "glutamate|glutamic acid", "G": "glycine", "H": "histidine", "I": "isoleucine",
           "L": "leucine", "K": "lysine", "M": "methionine", "F": "phenylalanine", "P": "proline", "S": "serine",
           "T": "threonine", "W": "tryptophan", "Y": "tyrosine", "V": "valine", "*": "stop|termination|nonsense"}


def _names_residue_change(low: str, ann: Annotation | None) -> bool:
    """Catch prose forms such as 'cysteine for arginine 614' or 'Arg-614 to Cys'."""
    if not ann or not (ann.ref_aa and ann.alt_aa and ann.protein_pos):
        return False
    ref = "|".join(filter(None, [AA_NAME.get(ann.ref_aa), AA3.get(ann.ref_aa, "").lower()]))
    alt = "|".join(filter(None, [AA_NAME.get(ann.alt_aa), AA3.get(ann.alt_aa, "").lower()]))
    if not ref or not alt:
        return False
    at_residue = re.search(rf"\b(?:{ref})[- ]?{ann.protein_pos}\b", low)
    return bool(at_residue and re.search(rf"\b(?:{alt})\b", low))


def categorise(pmid_sources: dict[str, list[str]], ann: Annotation | None) -> list[LiteratureItem]:
    """Fetch every PMID once and tag it with evidence categories and whether it names the variant."""
    arts = fetch_articles(list(pmid_sources))
    terms = [t.lower() for t in variant_terms(ann)]
    items = []
    for pmid, sources in pmid_sources.items():
        a = arts.get(pmid)
        if not a:
            continue
        text = f"{a.title} {a.abstract}"
        cats = [name for name, rx in CATEGORIES if re.search(rx, text, re.I)]
        if any(pt in ("Review", "Systematic Review", "Practice Guideline", "Guideline") for pt in a.pub_types):
            cats = ["Review / guideline"] + [c for c in cats if c != "Review / guideline"]
        if "Case Reports" in a.pub_types and "Case report / series" not in cats:
            cats.insert(0, "Case report / series")
        if a.book:
            cats = ["Book chapter (e.g. GeneReviews)"] + cats
        low = text.lower()
        mentions = any(re.search(r"(?<![\w.])" + re.escape(t) + r"(?![\w])", low) for t in terms) \
            or _names_residue_change(low, ann)
        items.append(LiteratureItem(
            article=a, sources=sources, categories=cats or ["Other"], mentions_variant=mentions,
            informs=list(dict.fromkeys(INFORMS[c] for c in cats if c in INFORMS)),
        ))
    items.sort(key=lambda i: (not i.mentions_variant, -(int(i.article.year) if i.article.year.isdigit() else 0)))
    return items
