"""Steps 1-2: PanelApp Australia gene summary, panel choice, and the reviews for the chosen panel.

The public API gives the gene's panels and structured evaluations, but not the reviewers' names or
comment text, so those are read from the panel's gene page.
"""

from __future__ import annotations

import html as htmlmod
import re
from dataclasses import dataclass, field

from ..http import get_json, get_text

BASE = "https://panelapp-aus.org"
CONFIDENCE = {"3": "Green", "2": "Amber", "1": "Red", "0": "Red"}


@dataclass
class PanelEntry:
    symbol: str
    panel_id: int
    panel_name: str
    disease_group: str
    confidence: str
    moi: str
    phenotypes: list[str]
    publications: list[str]
    mode_of_pathogenicity: str
    penetrance: str | None
    evidence: list[str]
    tags: list[str]
    version: str
    relevant_disorders: list[str]

    @property
    def url(self) -> str:
        return f"{BASE}/panels/{self.panel_id}/gene/{self.symbol}/"


@dataclass
class GeneSummary:
    symbol: str
    name: str
    hgnc_id: str
    omim: list[str]
    aliases: list[str]
    location_grch38: str
    ensembl_id: str
    biotype: str
    panels: list[PanelEntry] = field(default_factory=list)

    @property
    def url(self) -> str:
        return f"{BASE}/panels/entities/{self.symbol}"


@dataclass
class Review:
    reviewer: str
    rating: str
    comments: list[tuple[str, str]]  # (text, created)
    moi: str | None
    phenotypes: list[str]
    publications: list[str]
    mode_of_pathogenicity: str | None
    current_diagnostic: bool
    created: str


@dataclass
class PanelContext:
    entry: PanelEntry
    reviews: list[Review]

    @property
    def all_pmids(self) -> list[str]:
        seen: dict[str, None] = dict.fromkeys(self.entry.publications)
        for r in self.reviews:
            seen.update(dict.fromkeys(r.publications))
            for text, _ in r.comments:
                seen.update(dict.fromkeys(re.findall(r"PMID:?\s*(\d{5,9})", text)))
        return [p for p in seen if p]


def gene_summary(symbol: str) -> GeneSummary:
    data = get_json(f"{BASE}/api/v1/genes/{symbol.upper()}/")
    results = data.get("results", [])
    while data.get("next"):
        data = get_json(data["next"])
        results += data.get("results", [])
    if not results:
        raise LookupError(f"{symbol} is not on any PanelApp Australia panel")

    gd = results[0]["gene_data"]
    g38 = (gd.get("ensembl_genes") or {}).get("GRch38") or {}
    g38v = next(iter(g38.values()), {}) if g38 else {}
    summary = GeneSummary(
        symbol=gd.get("gene_symbol", symbol.upper()),
        name=gd.get("gene_name", ""),
        hgnc_id=gd.get("hgnc_id", ""),
        omim=gd.get("omim_gene") or [],
        aliases=gd.get("alias") or [],
        location_grch38=g38v.get("location", ""),
        ensembl_id=g38v.get("ensembl_id", ""),
        biotype=gd.get("biotype", ""),
    )
    for r in results:
        p = r["panel"]
        e = PanelEntry(
            symbol=summary.symbol,
            panel_id=p["id"],
            panel_name=p["name"],
            disease_group=p.get("disease_group") or "",
            confidence=CONFIDENCE.get(str(r.get("confidence_level")), str(r.get("confidence_level"))),
            moi=r.get("mode_of_inheritance") or "",
            phenotypes=r.get("phenotypes") or [],
            publications=[x for x in (r.get("publications") or []) if x],
            mode_of_pathogenicity=r.get("mode_of_pathogenicity") or "",
            penetrance=r.get("penetrance"),
            evidence=r.get("evidence") or [],
            tags=r.get("tags") or [],
            version=p.get("version", ""),
            relevant_disorders=p.get("relevant_disorders") or [],
        )
        summary.panels.append(e)
    order = {"Green": 0, "Amber": 1, "Red": 2}
    summary.panels.sort(key=lambda e: (order.get(e.confidence, 3), e.panel_name.lower()))
    return summary


def panel_description(panel_id: int) -> str:
    """The panel's free-text description (what it is for), used to suggest a VCEP when several cover a gene."""
    return (get_json(f"{BASE}/api/v1/panels/{panel_id}/").get("description") or "").strip()


def panel_context(symbol: str, entry: PanelEntry) -> PanelContext:
    """Reviews for one gene on one panel: API evaluations merged with reviewer names and comments."""
    page = get_text(f"{BASE}/panels/{entry.panel_id}/gene/{symbol.upper()}/")
    reviews = parse_reviews(page)
    if not reviews:
        # Fall back to the API, which has the structure but no comments or names.
        data = get_json(f"{BASE}/api/v1/panels/{entry.panel_id}/genes/{symbol.upper()}/evaluations/")
        for ev in data.get("results", []):
            reviews.append(Review(
                reviewer="(name not available)",
                rating=(ev.get("rating") or "").title(),
                comments=[],
                moi=ev.get("moi"),
                phenotypes=ev.get("phenotypes") or [],
                publications=ev.get("publications") or [],
                mode_of_pathogenicity=ev.get("mode_of_pathogenicity"),
                current_diagnostic=bool(ev.get("current_diagnostic")),
                created=ev.get("created", "")[:10],
            ))
    return PanelContext(entry=entry, reviews=reviews)


_BLOCK = re.compile(r'<div class="panel panel-default\s*">(.*?)<div class="panel-footer">(.*?)</div>', re.S)


def parse_reviews(page: str) -> list[Review]:
    start = page.find('id="evaluations"')
    if start < 0:
        return []
    end = page.find('id="details"', start)
    section = page[start: end if end > 0 else None]
    reviews = []
    for body, footer in _BLOCK.findall(section):
        reviewer = _text(_first(r"<h4[^>]*>(.*?)</h4>", body))
        rating = _text(_first(r'<span class="gel-banner[^"]*">(.*?)</span>', body))
        comments = []
        for block in re.findall(r"<blockquote[^>]*>(.*?)</blockquote>", body, re.S):
            created = _text(_first(r"<h6>(.*?)</h6>", block)).replace("Created:", "").strip()
            text = _text(re.sub(r"<h6>.*?</h6>", "", block, flags=re.S))
            comments.append((text, created))
        reviews.append(Review(
            reviewer=reviewer,
            rating=rating,
            comments=comments,
            moi=_labelled(body, "Mode of inheritance"),
            phenotypes=[p.strip() for p in (_labelled(body, "Disease associations") or "").split(";") if p.strip()],
            publications=re.findall(r"pubmed/(\d+)", body),
            mode_of_pathogenicity=_labelled(body, "Mode of pathogenicity"),
            current_diagnostic="part of current diagnostic practice" in body,
            created=_text(_first(r"Created:(.*?)<br", footer)),
        ))
    return reviews


def _first(pattern: str, s: str) -> str:
    m = re.search(pattern, s, re.S)
    return m.group(1) if m else ""


def _labelled(body: str, label: str) -> str | None:
    m = re.search(rf"<strong>{re.escape(label)}</strong><br>(.*?)</p>", body, re.S)
    return _text(m.group(1)) if m else None


def _text(fragment: str) -> str:
    fragment = re.sub(r"<br\s*/?>", "\n", fragment)
    fragment = re.sub(r"<[^>]+>", "", fragment)
    fragment = htmlmod.unescape(fragment)
    return re.sub(r"[ \t]+", " ", re.sub(r"\n\s*\n+", "\n\n", fragment)).strip()


def inheritance_codes(moi: str) -> set[str]:
    """Map PanelApp's free-text mode of inheritance to AD / AR / XL / MT codes."""
    m = (moi or "").upper()
    codes = set()
    if "MONOALLELIC" in m or "BOTH" in m:
        codes.add("AD")
    if "BIALLELIC" in m or "BOTH" in m:
        codes.add("AR")
    if "X-LINKED" in m or "X LINKED" in m:
        codes.add("XL")
    if "MITOCHONDRIAL" in m:
        codes.add("MT")
    return codes
