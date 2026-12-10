"""NCBI E-utilities helpers shared by GeneReviews, ClinVar and the literature steps."""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field

from ..http import get_json, get_text

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def esearch(db: str, term: str, retmax: int = 100, ttl: float = 86400, sort: str | None = None) -> tuple[int, list[str]]:
    params = {"db": db, "term": term, "retmode": "json", "retmax": retmax}
    if sort:
        params["sort"] = sort
    d = get_json(f"{EUTILS}/esearch.fcgi", params, ttl=ttl)["esearchresult"]
    return int(d.get("count", 0)), d.get("idlist", [])


def entrez_gene_id(symbol: str) -> str | None:
    _, ids = esearch("gene", f"{symbol}[sym] AND human[orgn] AND alive[prop]", retmax=1, ttl=30 * 86400)
    return ids[0] if ids else None


@dataclass
class Article:
    pmid: str
    title: str = ""
    authors: str = ""
    journal: str = ""
    year: str = ""
    pub_types: list[str] = field(default_factory=list)
    abstract: str = ""
    mesh: list[str] = field(default_factory=list)
    book: str = ""
    sources: list[str] = field(default_factory=list)  # where the PMID came from (PanelApp, ClinVar SCV…)
    categories: list[str] = field(default_factory=list)

    @property
    def url(self) -> str:
        return f"https://pubmed.ncbi.nlm.nih.gov/{self.pmid}/"

    @property
    def citation(self) -> str:
        return f"{self.authors} ({self.year}) {self.title} {self.journal}. PMID:{self.pmid}".strip()


def fetch_articles(pmids: list[str], ttl: float = 30 * 86400) -> dict[str, Article]:
    """Titles, authors, publication types and abstracts for a list of PMIDs (batched efetch)."""
    pmids = [p for p in dict.fromkeys(str(p).strip() for p in pmids) if p.isdigit()]
    out: dict[str, Article] = {}
    for i in range(0, len(pmids), 150):
        chunk = pmids[i: i + 150]
        xml = get_text(f"{EUTILS}/efetch.fcgi", {"db": "pubmed", "id": ",".join(chunk), "retmode": "xml"}, ttl=ttl)
        root = ET.fromstring(xml)
        for art in root.findall("PubmedArticle"):
            a = _parse_article(art)
            out[a.pmid] = a
        for book in root.findall("PubmedBookArticle"):
            a = _parse_book(book)
            out[a.pmid] = a
    return out


def _txt(e: ET.Element | None) -> str:
    return re.sub(r"\s+", " ", "".join(e.itertext())).strip() if e is not None else ""


def _authors(parent: ET.Element | None) -> str:
    if parent is None:
        return ""
    names = []
    for au in parent.findall(".//Author"):
        last = au.findtext("LastName") or au.findtext("CollectiveName") or ""
        names.append(last)
    if not names:
        return ""
    return names[0] + (" et al." if len(names) > 1 else "")


def _abstract(parent: ET.Element | None) -> str:
    if parent is None:
        return ""
    parts = []
    for t in parent.findall(".//Abstract/AbstractText"):
        label = t.get("Label")
        parts.append((f"{label}: " if label else "") + _txt(t))
    return "\n".join(parts)


def _parse_article(art: ET.Element) -> Article:
    mc = art.find("MedlineCitation")
    a = mc.find("Article")
    year = a.findtext("Journal/JournalIssue/PubDate/Year") or (a.findtext("Journal/JournalIssue/PubDate/MedlineDate") or "")[:4]
    return Article(
        pmid=mc.findtext("PMID"),
        title=_txt(a.find("ArticleTitle")),
        authors=_authors(a.find("AuthorList")),
        journal=a.findtext("Journal/ISOAbbreviation") or a.findtext("Journal/Title") or "",
        year=year,
        pub_types=[_txt(p) for p in a.findall("PublicationTypeList/PublicationType")],
        abstract=_abstract(a),
        mesh=[_txt(m.find("DescriptorName")) for m in mc.findall("MeshHeadingList/MeshHeading")],
    )


def _parse_book(book: ET.Element) -> Article:
    bd = book.find("BookDocument")
    return Article(
        pmid=bd.findtext("PMID"),
        title=_txt(bd.find("ArticleTitle")) or _txt(bd.find("Book/BookTitle")),
        authors=_authors(bd.find("AuthorList")),
        journal=_txt(bd.find("Book/BookTitle")),
        year=bd.findtext("Book/PubDate/Year") or "",
        pub_types=[_txt(p) for p in bd.findall("PublicationType")] or ["Book chapter"],
        abstract=_abstract(bd),
        book=next((i.text for i in bd.findall("ArticleIdList/ArticleId") if i.get("IdType") == "bookaccession"), "")
        or _txt(bd.find("BookDocument/ArticleIdList")),
    )
