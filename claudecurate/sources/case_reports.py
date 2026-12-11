"""PubMed case reports for a gene, used only when nothing curated exists for it.

When a gene has no ClinGen gene-disease validity curation, no VCEP and no GeneReviews chapter, the case
literature is the main evidence that the gene causes disease. This runs one PubMed search and fetches
abstracts for the most recent papers (at most two more requests), then counts what they report: papers
matching the curation context, inheritance and de novo mentions, and papers naming the variant.
"""

from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass, field
from urllib.parse import quote

from ..sources.insilico import Annotation
from .literature import _names_residue_change, variant_terms
from .ncbi import Article, esearch, fetch_articles

MAX_READ = 200   # abstracts fetched; the total count covers every match

_MOI = {
    "Autosomal dominant": r"autosomal[- ]dominant",
    "Autosomal recessive": r"autosomal[- ]recessive",
    "Biallelic (homozygous / compound het)": r"\bhomozygous|compound[- ]heterozygous|biallelic",
    "X-linked": r"x[- ]linked|hemizygous",
    "De novo": r"de novo",
    "Mosaic": r"\bmosaic",
}
_PATIENT = r"\b(?:patients?|individuals?|probands?|famil(?:y|ies)|child(?:ren)?|boys?|girls?|infants?|siblings?|cases?|affected)\b"
_NOT_GERMLINE = r"\b(?:somatic|tumou?rs?|cancers?|carcinomas?|leuka?emias?|lymphomas?|gliomas?|metasta\w+)\b"
_NOT_HUMAN = r"\b(?:mice|mouse|murine|rats?|zebrafish|drosophila|pigs?|cattle|bovine|dogs?|canine|yeast|cell lines?)\b"
_VWORD = (r"(?:variants?|mutations?|deletions?|microdeletions?|duplications?|haploinsufficien\w*|loss[- ]of[- ]function|"
          r"truncating|missense|frameshift|nonsense|de novo|biallelic|bi-allelic|homozygous|heterozygous|hemizygous|"
          r"pathogenic|carriers?)")


def _variant_in_gene(low: str, gene: str) -> bool:
    """The text puts a variant in this gene: 'SRSF1 variants', 'de novo SRSF1', 'variants in SRSF1', '17q22 deletion
    including SRSF1'. Not 'SRSF1-mediated splicing of PAH variants'."""
    g = re.escape(gene.lower())
    near = (rf"\b{g}\b(?![-/]\w)\W+(?:\w+\W+){{0,2}}?{_VWORD}\b",          # SRSF1 (de novo) variants
            rf"\b{_VWORD}\W+(?:\w+\W+){{0,3}}?(?:in|of|within|affecting|including|encompassing|disrupting)\W+"
            rf"(?:the\W+)?{g}\b(?![-/]\w)",                                          # variants in SRSF1
            rf"\b{_VWORD}\W+{g}\b(?![-/]\w)")                                        # de novo SRSF1
    return any(re.search(rx, low) for rx in near)


_FAMILY = r"\b(?:famil(?:y|ies)|pedigree|siblings?|segregat\w+|affected (?:relatives|members))\b"


@dataclass
class CaseReport:
    article: Article
    matches_context: bool
    names_variant: bool
    is_patient_report: bool                           # describes patients with variants in the gene
    patterns: list[str] = field(default_factory=list)   # inheritance / de novo / family words found

    @property
    def url(self) -> str:
        return f"https://pubmed.ncbi.nlm.nih.gov/{self.article.pmid}/"


@dataclass
class CaseReportSummary:
    query: str
    total: int
    reports: list[CaseReport]
    context_terms: list[str]

    @property
    def url(self) -> str:
        return f"https://pubmed.ncbi.nlm.nih.gov/?term={quote(self.query)}"

    @property
    def read(self) -> int:
        return len(self.reports)

    @property
    def patient_reports(self) -> list[CaseReport]:
        return [r for r in self.reports if r.is_patient_report]

    @property
    def counts(self) -> Counter:
        c = Counter()
        for r in self.patient_reports:
            c.update(r.patterns)
        return c

    @property
    def other(self) -> list[CaseReport]:
        return [r for r in self.reports if not r.is_patient_report]

    @property
    def in_context(self) -> list[CaseReport]:
        return [r for r in self.patient_reports if r.matches_context]

    @property
    def naming_variant(self) -> list[CaseReport]:
        return [r for r in self.patient_reports if r.names_variant]

    @property
    def years(self) -> str:
        ys = sorted(int(r.article.year) for r in self.patient_reports if (r.article.year or "").isdigit())
        return "" if not ys else str(ys[0]) if ys[0] == ys[-1] else f"{ys[0]}–{ys[-1]}"

    def summary(self) -> list[str]:
        n = len(self.patient_reports)
        lines = [f"{self.total} PubMed papers match the gene with clinical-genetics terms"
                 + (f"; of the {self.read} most recent, {n} {'describes a patient' if n == 1 else 'describe patients'} "
                    "with variants in the gene"
                    + (f" ({self.years})" if self.years else "") + ". The rest (laboratory, animal, cancer or "
                    "passing mentions) are not counted." if self.read else ".")]
        if not n:
            return lines
        if self.context_terms:
            lines.append(f"{len(self.in_context)} of {n} {'describes' if n == 1 else 'describe'} this context "
                         f"({', '.join(self.context_terms[:6])}).")
        c = self.counts
        moi = [f"{k} {c[k]}" for k in _MOI if c.get(k)]
        if moi:
            lines.append("Inheritance and zygosity mentioned: " + ", ".join(moi) + ".")
        if c.get("Family / segregation"):
            lines.append(f"{c['Family / segregation']} report families or segregation.")
        if self.naming_variant:
            lines.append(f"{len(self.naming_variant)} name this variant: "
                         + ", ".join(f"PMID:{r.article.pmid}" for r in self.naming_variant[:10]) + ".")
        return lines


def build_query(gene: str) -> str:
    """The gene with the words clinical-genetics papers use; one search, so it stays cheap."""
    terms = ['"Case Reports"[pt]', '"case report"[tiab]', '"case series"[tiab]', '"de novo"[tiab]',
             "heterozygous[tiab]", "homozygous[tiab]", "hemizygous[tiab]", "biallelic[tiab]",
             "haploinsufficien*[tiab]", '"exome sequencing"[tiab]', '"genome sequencing"[tiab]',
             '"pathogenic variant"[tiab]', '"pathogenic variants"[tiab]', '"likely pathogenic"[tiab]', "proband*[tiab]"]
    return f"{gene}[tiab] AND ({' OR '.join(terms)})"


def context_terms(panel_name: str, phenotypes: list[str]) -> list[str]:
    """Distinctive words from the panel name and phenotypes, e.g. 'arthrogryposis', 'myopathy'."""
    from ..curation import _words   # local import: curation imports this module
    generic = {"abnormality", "abnormalities", "disability", "disabilities", "behavioral", "behavioural",
               "features", "syndromic", "isolated", "congenital", "multiple", "primary", "associated"}
    words = _words(" ".join([panel_name, *phenotypes])) - generic
    return sorted((w for w in words if len(w) >= 6 and not w.isdigit()), key=len, reverse=True)[:12]


def read(a: Article, gene: str, terms: list[str], ann: Annotation | None, vterms: list[str]) -> CaseReport:
    text = f"{a.title} {a.abstract}"
    low = text.lower()
    patterns = [k for k, rx in _MOI.items() if re.search(rx, low)]
    if re.search(_FAMILY, low):
        patterns.append("Family / segregation")
    names_variant = any(t and t.lower() in low for t in vterms) or _names_residue_change(low, ann)
    matches = any(t in low for t in terms) if terms else False
    germline = "germline" in low or "constitutional" in low
    is_patient = (bool(re.search(_PATIENT, low)) and _variant_in_gene(low, gene)
                  and (germline or not re.search(_NOT_GERMLINE, low))
                  and not re.search(_NOT_HUMAN, a.title.lower()))
    return CaseReport(a, matches, bool(names_variant), is_patient, patterns)


def scan(gene: str, gene_name: str = "", panel_name: str = "", phenotypes: list[str] | None = None,
         ann: Annotation | None = None) -> CaseReportSummary:
    q = build_query(gene)
    total, pmids = esearch("pubmed", q, retmax=MAX_READ, sort="pub_date")
    arts = fetch_articles(pmids) if pmids else {}
    terms = context_terms(panel_name, phenotypes or [])
    vterms = variant_terms(ann)
    reports = [read(arts[p], gene, terms, ann, vterms) for p in pmids if p in arts]
    reports.sort(key=lambda r: (not r.is_patient_report, not r.names_variant, not r.matches_context, -int(r.article.year or 0)
                                if (r.article.year or "").isdigit() else 0))
    return CaseReportSummary(q, total, reports, terms)
