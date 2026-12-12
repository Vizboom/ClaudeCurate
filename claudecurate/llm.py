"""Optional: a Claude-written narrative for the final step.

The rule engine in acmg.py decides nothing here; Claude is asked to explain, challenge and
reference the suggested criteria using only the evidence this curation collected. Requires
Anthropic credentials (ANTHROPIC_API_KEY, or an `ant auth login` profile).
"""

from __future__ import annotations

import json
import os
import re
from pathlib import Path

import anthropic

from .acmg import REF, Assessment
from .curation import Curation

MODEL = "claude-opus-5-5"

SYSTEM = """You are assisting a clinical variant scientist with an ACMG/AMP variant curation.
You receive structured evidence gathered from PanelApp Australia, ClinGen, the CSpec registry,
GeneReviews, gnomAD, Ensembl VEP, UniProt, ClinVar, LOVD, PubMed and the curator's HGMD/Mastermind
input, together with a rule engine's draft criteria.

Write a concise curation summary in Markdown:
1. One paragraph: gene-disease context and inheritance for the chosen panel, and which VCEP rules apply.
2. A table of the criteria you would apply (code with strength, one-line justification, references).
3. Criteria you considered but would not apply, and why (one line each).
4. What further evidence would most change the criteria applied.

Do not state an overall classification or a points total: the curator decides the classification.

Rules: use the VCEP's specification wherever one is given, else ClinGen SVI recommendations.
Cite only PMIDs and URLs that appear in the evidence; never invent a reference. Where the engine
marked a criterion "consider", say what the curator must check. Disagree with the engine where
the evidence supports it, and say so explicitly. This is decision support for a qualified
curator, not a final report."""


def _evidence(cur: Curation, a: Assessment) -> dict:
    ann, g = cur.annotation, cur.gnomad
    f = g.best if g else None
    return {
        "gene": cur.gene,
        "variant": cur.variant.label if cur.variant else None,
        "annotation": ann and {
            "transcript": ann.transcript, "hgvsc": ann.hgvsc, "hgvsp": ann.hgvsp,
            "consequences": ann.consequences, "exon": ann.exon, "revel": ann.revel,
            "alphamissense": ann.alphamissense, "alphamissense_class": ann.alphamissense_class,
            "spliceai": ann.spliceai, "cadd_phred": ann.cadd_phred,
        },
        "panel": cur.panel and {
            "name": cur.panel.entry.panel_name, "confidence": cur.panel.entry.confidence,
            "moi": cur.panel.entry.moi, "phenotypes": cur.panel.entry.phenotypes,
            "mode_of_pathogenicity": cur.panel.entry.mode_of_pathogenicity,
            "reviews": [{"reviewer": r.reviewer, "rating": r.rating, "moi": r.moi,
                         "comments": [c for c, _ in r.comments], "pmids": r.publications} for r in cur.panel.reviews],
        },
        "clingen_validity": [{"disease": c.disease, "moi": c.moi, "classification": c.classification,
                              "summary": c.summary[:1500], "pmids": c.pmids[:20]} for c in cur.validity],
        "vcep": cur.vcep and {
            "id": cur.vcep.svi_id, "name": cur.vcep.vcep, "url": cur.vcep.url,
            "criteria": {k: v.text()[:600] for k, v in cur.vcep.criteria.items() if v.text()},
        },
        "genereviews": [{"title": r.title, "url": r.url, "primary": r.primary} for r in cur.gene_reviews],
        "case_reports": ({"why": cur.case_reports_reason, "summary": cur.case_reports.summary(),
                          "papers": [{"pmid": r.article.pmid, "year": r.article.year, "title": r.article.title,
                                      "context": r.matches_context, "names_variant": r.names_variant,
                                      "mentions": r.patterns} for r in cur.case_reports.patient_reports[:60]]}
                         if cur.case_reports else None),
        "gnomad": g and {
            "found": g.found, "url": g.url, "ac": f.ac if f else 0, "an": f.an if f else 0,
            "homozygotes": f.homozygotes if f else 0,
            "grpmax_faf95": f.faf95_grpmax if f else None, "grpmax_group": f.faf95_grpmax_group if f else None,
            "qc_flags": g.qc_flags, "constraint": g.constraint,
        },
        "protein": cur.protein and {
            "uniprot": cur.protein.accession, "function": cur.protein.function[:1200],
            "features_at_position": cur.protein.features_at_position,
            "same_residue_variants": cur.protein.same_residue_variants,
            "residue_check": cur.protein.residue_check,
        },
        "domains": cur.domains and {
            "summary": cur.domains.summary(),
            "domains": [{"name": d.label, "source": d.source, "range": d.span, "contains_variant": d.contains_variant,
                         "clinvar_plp": len(d.plp), "clinvar_blb": len(d.blb), "enrichment": d.enrichment,
                         "pubmed_papers": d.pubmed_count} for d in cur.domains.domains],
            "variant_domain_papers": [{"pmid": x.article.pmid, "title": x.article.title, "year": x.article.year,
                                       "covers": x.categories, "residues": x.residues, "names_variant": x.names_variant,
                                       "key_sentence": x.key_sentence} for x in cur.domains.focus_papers],
            "window_plp": cur.domains.window_plp, "window_blb": cur.domains.window_blb,
        },
        "clinvar": [{
            "url": r.url, "aggregate": r.aggregate, "review_status": r.review_status,
            "submissions": [{"submitter": s.submitter, "classification": s.classification,
                             "review_status": s.review_status, "date": s.last_evaluated or s.submitted,
                             "condition": s.condition, "affected": s.affected_status, "criteria": s.criteria,
                             "pmids": s.pmids} for s in r.submissions],
        } for r in cur.clinvar],
        "clinvar_same_codon": [vars(c) for c in cur.codon],
        "lovd": [vars(e) for e in cur.lovd[:30]],
        "hgmd": [vars(e) for e in cur.hgmd],
        "literature": [{"pmid": i.article.pmid, "title": i.article.title, "year": i.article.year,
                        "categories": i.categories, "mentions_variant": i.mentions_variant,
                        "sources": i.sources, "abstract": i.article.abstract[:900]}
                       for i in cur.literature if i.mentions_variant][:40],
        "engine": {
            "notes": a.notes,
            "criteria": [{"code": c.label, "status": c.status, "reasoning": c.reasoning, "refs": c.refs,
                          "warning": c.warning}
                         for c in a.criteria],
        },
    }


ZDR_SETTING = "CLAUDECURATE_ANTHROPIC_ZDR"
RETENTION_URL = "https://platform.claude.com/docs/en/manage-claude/api-and-data-retention"
SETUP_MESSAGE = ("Claude summary not set up: add ANTHROPIC_API_KEY at the top of the app's secrets (or run "
                 "`ant auth login` locally), then reboot the app.")


def zdr_confirmed() -> bool:
    """True when whoever runs the app has stated that the Anthropic organisation has zero data retention."""
    return os.environ.get(ZDR_SETTING, "").strip().lower() in ("1", "true", "yes")


def retention_note() -> str:
    """What happens to the evidence at Anthropic, for the page, the CLI and the report."""
    if zdr_confirmed():
        return ("Sent to Anthropic's API under the organisation's zero-data-retention arrangement: Anthropic does "
                "not store the evidence or the summary after replying, except where the law requires it or its "
                "safety systems flag a request.")
    return ("Zero data retention is not confirmed for this app's Anthropic organisation, so Anthropic's standard "
            "commercial API retention applies to the evidence sent, including the variant. Set "
            f"{ZDR_SETTING} = \"true\" once Anthropic confirms ZDR.")


def narrative(cur: Curation, a: Assessment, client: anthropic.Anthropic | None = None) -> str:
    if client is None:
        if not available():
            return SETUP_MESSAGE
        client = anthropic.Anthropic()
    payload = json.dumps(_evidence(cur, a), default=str, indent=1)
    try:
        # Only features on Anthropic's zero-data-retention list: the Messages API, adaptive thinking and effort.
        # No beta features (the server-side model fallback is not on that list), no files, batches or tools.
        with client.messages.stream(
            model=MODEL,
            max_tokens=64000,
            thinking={"type": "adaptive"},
            output_config={"effort": "high"},
            system=SYSTEM,
            messages=[{"role": "user", "content": f"<evidence>\n{payload}\n</evidence>\n\nWrite the curation summary."}],
        ) as stream:
            msg = stream.get_final_message()
    except anthropic.AuthenticationError:
        return "Claude summary unavailable: no valid Anthropic credentials (set ANTHROPIC_API_KEY or run `ant auth login`)."
    except anthropic.RateLimitError:
        return "Claude summary unavailable: rate limited, try again shortly."
    except anthropic.APIStatusError as e:
        return f"Claude summary unavailable: API error {e.status_code}."
    except anthropic.APIConnectionError:
        return "Claude summary unavailable: could not reach the Anthropic API."
    if msg.stop_reason == "refusal":
        return "Claude declined to write this summary."
    text = "".join(b.text for b in msg.content if b.type == "text")
    return _flag_unknown_pmids(text, cur)


def _flag_unknown_pmids(text: str, cur: Curation) -> str:
    """Mark any PMID in the narrative that the curation did not collect, so it can be checked."""
    known = set(cur.pmid_sources())
    for c in cur.validity:
        known.update(c.pmids)
    for r in cur.gene_reviews:
        known.add(r.pmid)
    if cur.protein:
        known.update(a.pmid for a in cur.protein.domain_literature)
    if cur.domains:
        known.update(x.article.pmid for x in cur.domains.focus_papers)
    if cur.case_reports:
        known.update(r.article.pmid for r in cur.case_reports.reports)
    known.update(re.findall(r"PMID:(\d+)", " ".join(REF.values())))  # guideline papers the engine cites
    unknown = sorted({p for p in re.findall(r"PMID:?\s*(\d{5,9})", text) if p not in known})
    if unknown:
        text += ("\n\n> **Check:** these PMIDs were not among the sources this curation collected: "
                 + ", ".join(unknown))
    return text


def available() -> bool:
    """True when some Anthropic credential is configured (API key, auth token, or an `ant` profile)."""
    env = ("ANTHROPIC_API_KEY", "ANTHROPIC_AUTH_TOKEN", "ANTHROPIC_PROFILE", "ANTHROPIC_IDENTITY_TOKEN_FILE",
           "ANTHROPIC_IDENTITY_TOKEN")
    if any(os.environ.get(k) for k in env):
        return True
    cfg = Path(os.environ.get("XDG_CONFIG_HOME", Path.home() / ".config")) / "anthropic"
    return cfg.is_dir() and any(cfg.iterdir())
