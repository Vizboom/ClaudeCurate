"""Connection check: can this server reach each data source?

It uses one fixed, public test variant (CFTR p.Phe508del), never anything a curator entered, so running
it reveals nothing about real queries. Each check calls the same code the curation uses.
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from typing import Callable

from .sources import clingen, clinvar, cspec, domains, gnomad, insilico, lovd, myvariant, ncbi, panelapp, protein
from .variant import Variant, parse_variant

TEST_GENE = "CFTR"
TEST_VARIANT = Variant("7", 117559590, "ATCT", "A", "GRCh38", "CFTR p.Phe508del")


@dataclass
class Check:
    service: str
    ok: bool
    detail: str
    seconds: float


def _run(service: str, fn: Callable[[], str]) -> Check:
    t = time.monotonic()
    try:
        detail = fn()
        ok = True
    except Exception as e:
        detail, ok = str(e) or e.__class__.__name__, False
    return Check(service, ok, detail, round(time.monotonic() - t, 1))


def _gnomad() -> str:
    r = gnomad.lookup(TEST_VARIANT.gnomad_id, TEST_GENE)
    if not r.found:
        raise RuntimeError("answered, but did not find the test variant")
    return "test variant found"


def _vep() -> str:
    a = insilico.annotate(TEST_VARIANT, TEST_GENE)
    return f"annotated ({a.hgvsp or a.hgvsc or 'no HGVS'})"


def _vep_scores() -> str:
    a = insilico.annotate(Variant("7", 117509123, "G", "A", "GRCh38", "CFTR p.Gly551Asp"), TEST_GENE)
    missing = [n for n, v in (("REVEL", a.revel), ("AlphaMissense", a.alphamissense), ("SpliceAI", a.spliceai_max))
               if v is None]
    if missing:
        raise RuntimeError("answered, but without " + ", ".join(missing))
    return "REVEL, AlphaMissense and SpliceAI returned"


CHECKS: list[tuple[str, Callable[[], str]]] = [
    ("PanelApp Australia", lambda: f"{len(panelapp.gene_summary(TEST_GENE).panels)} panels"),
    ("ClinGen gene validity", lambda: f"{len(clingen.gene_validity(TEST_GENE, with_reports=False))} curations"),
    ("CSpec VCEP registry", lambda: f"{len(cspec.find_vceps(TEST_GENE))} rule sets"),
    ("NCBI (PubMed, ClinVar, GeneReviews)", lambda: f"{ncbi.esearch('clinvar', 'CFTR[gene]', retmax=0)[0]} ClinVar records"),
    ("Ensembl: reading HGVS", lambda: parse_variant("NM_000492.4:c.1521_1523del").gnomad_id),
    ("Ensembl VEP", _vep),
    ("Ensembl VEP: REVEL, AlphaMissense, SpliceAI", _vep_scores),
    ("gnomAD", _gnomad),
    ("ClinVar variant lookup", lambda: f"{len(clinvar.records_for(TEST_VARIANT))} record(s)"),
    ("UniProt", lambda: protein.protein_context(TEST_GENE, None).accession),
    ("InterPro / Pfam domains", lambda: f"{len(domains.pfam_domains('P13569'))} Pfam domains"),
    ("myvariant.info (backup for scores and ClinVar)",
     lambda: f"backup works ({len(myvariant.clinvar_records(TEST_VARIANT))} ClinVar record)"),
    ("LOVD", lambda: f"{len(lovd.entries_for(TEST_GENE, TEST_VARIANT, None))} entries"),
]


def run_checks() -> list[Check]:
    return [_run(name, fn) for name, fn in CHECKS]
