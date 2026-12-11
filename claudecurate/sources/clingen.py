"""Step 3: ClinGen gene-disease validity curations, with the evidence summary and PMIDs of each."""

from __future__ import annotations

import html as htmlmod
import re
from dataclasses import dataclass, field

from ..http import get_json, get_text

BASE = "https://search.clinicalgenome.org"


@dataclass
class ValidityCuration:
    disease: str
    mondo: str
    moi: str
    classification: str
    expert_panel: str
    sop: str
    released: str
    report_url: str
    summary: str = ""
    pmids: list[str] = field(default_factory=list)
    animal_model_only: bool = False


def gene_validity(symbol: str, with_reports: bool = True) -> list[ValidityCuration]:
    # The listing ignores its search parameter, so fetch the whole list (identical for every user, so
    # safe to keep in memory) and filter locally.
    data = get_json(f"{BASE}/api/validity", shared=True, timeout=120)
    rows = [r for r in data.get("rows", []) if (r.get("symbol") or "").upper() == symbol.upper()]
    out = []
    for r in rows:
        c = ValidityCuration(
            disease=(r.get("disease_name") or "").strip(),
            mondo=r.get("mondo") or "",
            moi=r.get("moi") or "",
            classification=r.get("classification") or "",
            expert_panel=r.get("ep") or "",
            sop=r.get("sop") or "",
            released=(r.get("date") or r.get("released") or "")[:10],
            report_url=f"{BASE}/kb/gene-validity/{r['perm_id']}" if r.get("perm_id") else "",
            animal_model_only=bool(r.get("animal_model_only")),
        )
        if with_reports and c.report_url:
            try:
                c.summary, c.pmids = report_summary(c.report_url)
            except Exception as e:  # one unreachable report should not hide the others
                c.summary = f"(Could not load report: {e})"
        out.append(c)
    return out


def report_summary(url: str) -> tuple[str, list[str]]:
    page = get_text(url, timeout=90)
    text = htmlmod.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", page)))
    summary = ""
    m = re.search(r"Evidence Summary:?\s*(.*?)(?:Gene Clinical Validity Standard Operating Procedures|Genetic Evidence Case-Level|$)", text)
    if m:
        summary = m.group(1).strip()
    pmids = list(dict.fromkeys(re.findall(r"PMID:?\s*(\d{5,9})", text) + re.findall(r"pubmed/(\d{5,9})", page)))
    return summary, pmids
