"""Step 5: GeneReviews chapters that cover the gene.

Bookshelf pages sit behind a browser check, but PubMed indexes every GeneReviews chapter with its
abstract, and NCBI Gene links each gene to the chapters that list it in their molecular genetics.
"""

from __future__ import annotations

from dataclasses import dataclass

from .ncbi import Article, entrez_gene_id, esearch, fetch_articles, get_json, EUTILS


@dataclass
class GeneReview:
    title: str
    nbk: str
    pmid: str
    year: str
    authors: str
    abstract: str
    primary: bool  # NCBI Gene links this gene to the chapter

    @property
    def url(self) -> str:
        return f"https://www.ncbi.nlm.nih.gov/books/{self.nbk}/" if self.nbk else f"https://pubmed.ncbi.nlm.nih.gov/{self.pmid}/"


def gene_reviews(symbol: str) -> list[GeneReview]:
    _, pmids = esearch("pubmed", f'{symbol} AND "GeneReviews(®)"[book]', retmax=50)
    primary_nbks = _linked_chapters(symbol)
    arts: dict[str, Article] = fetch_articles(pmids)
    out = []
    for pmid in pmids:
        a = arts.get(pmid)
        if not a:
            continue
        nbk = _nbk_for(pmid)
        out.append(GeneReview(
            title=a.title, nbk=nbk, pmid=pmid, year=a.year, authors=a.authors,
            abstract=a.abstract, primary=nbk in primary_nbks,
        ))
    out.sort(key=lambda r: (not r.primary, r.title))
    return out


def _linked_chapters(symbol: str) -> set[str]:
    gid = entrez_gene_id(symbol)
    if not gid:
        return set()
    d = get_json(f"{EUTILS}/elink.fcgi", {"dbfrom": "gene", "db": "books", "id": gid, "retmode": "json"})
    ids = []
    for ls in d.get("linksets", [{}])[0].get("linksetdbs", []):
        ids += ls.get("links", [])
    if not ids:
        return set()
    s = get_json(f"{EUTILS}/esummary.fcgi", {"db": "books", "id": ",".join(ids), "retmode": "json"})["result"]
    return {s[u].get("chapteraccessionid") for u in s.get("uids", []) if s[u].get("chapteraccessionid")}


def _nbk_for(pmid: str) -> str:
    d = get_json(f"{EUTILS}/esummary.fcgi", {"db": "pubmed", "id": pmid, "retmode": "json"}, ttl=30 * 86400)
    rec = d.get("result", {}).get(pmid, {})
    for aid in rec.get("articleids", []):
        if aid.get("idtype") in ("bookaccession",) or str(aid.get("value", "")).startswith("NBK"):
            return aid["value"]
    return ""
