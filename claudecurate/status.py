"""Quick status of each data source: one small request per service, sent in parallel, with no retries.

Each probe asks for something tiny and fixed (a ping, an empty GraphQL query, one public record), never a
curator's gene or variant, so it costs the services almost nothing and reveals nothing about real queries.
For a fuller test that runs the real lookups, see diagnostics.run_checks().
"""

from __future__ import annotations

import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import requests

from .http import USER_AGENT

TIMEOUT = 8  # seconds

# (service, method, url, json body). A GET is streamed and closed after the headers, so large pages cost nothing.
PROBES: list[tuple[str, str, str, dict | None]] = [
    ("PanelApp Australia", "HEAD", "https://panelapp-aus.org/api/v1/", None),
    ("ClinGen", "HEAD", "https://search.clinicalgenome.org/kb/genes", None),
    ("CSpec VCEP registry", "GET", "https://cspec.genome.network/cspec/api/svis", None),
    ("NCBI (PubMed, ClinVar, GeneReviews)", "GET",
     "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi?retmode=json", None),
    ("Ensembl (VEP, HGVS)", "GET", "https://rest.ensembl.org/info/ping?content-type=application/json", None),
    ("gnomAD", "POST", "https://gnomad.broadinstitute.org/api", {"query": "{__typename}"}),
    ("UniProt", "GET", "https://rest.uniprot.org/uniprotkb/P13569?fields=accession&format=json", None),
    ("InterPro / Pfam", "HEAD", "https://www.ebi.ac.uk/interpro/api/", None),
    ("myvariant.info (backup)", "GET", "https://myvariant.info/v1/metadata", None),
    ("LOVD", "HEAD", "https://databases.lovd.nl/shared/api/rest.php/genes/CFTR", None),
]


@dataclass
class Status:
    service: str
    ok: bool
    detail: str          # "up", "slow", or what went wrong
    seconds: float


def _probe(service: str, method: str, url: str, body: dict | None) -> Status:
    t = time.monotonic()
    try:
        with requests.request(method, url, json=body, timeout=TIMEOUT, stream=True, allow_redirects=True,
                              headers={"User-Agent": USER_AGENT}) as r:
            code = r.status_code
        secs = round(time.monotonic() - t, 1)
        if code < 400:
            return Status(service, True, "slow" if secs > 4 else "up", secs)
        return Status(service, False, f"HTTP {code}", secs)
    except requests.Timeout:
        return Status(service, False, f"no answer in {TIMEOUT}s", float(TIMEOUT))
    except requests.RequestException as e:
        return Status(service, False, e.__class__.__name__, round(time.monotonic() - t, 1))


def check_all() -> list[Status]:
    with ThreadPoolExecutor(max_workers=len(PROBES)) as pool:
        return list(pool.map(lambda p: _probe(*p), PROBES))
