"""Shared HTTP layer: one requests session, retries and polite rate limiting.

Privacy: nothing about a query is written to disk or logged. The only cache is an in-memory one for
the two bulk listings that are identical for every user and reveal nothing about what was queried
(ClinGen's full gene-validity list and the CSpec rule-set registry), marked ``shared=True`` by callers.
Library loggers that would print request URLs (which contain the variant) are silenced.
"""

from __future__ import annotations

import json
import logging
import os
import threading
import time
from typing import Any
from urllib.parse import urlparse

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

USER_AGENT = "ClaudeCurate/0.2 (variant curation tool)"

# urllib3 logs retried URLs at WARNING level; URLs carry gene and variant, so keep them out of any log.
for _name in ("urllib3", "requests", "httpx", "httpx2", "anthropic"):
    _lg = logging.getLogger(_name)
    _lg.setLevel(logging.CRITICAL + 1)
    _lg.propagate = False

# Minimum seconds between requests to the same host. NCBI allows 3/s without an API key, 10/s with.
_HOST_INTERVAL = {
    "rest.ensembl.org": 0.07,
    "gnomad.broadinstitute.org": 0.2,
}


def _interval(host: str) -> float | None:
    if host == "eutils.ncbi.nlm.nih.gov":
        return 0.11 if os.environ.get("NCBI_API_KEY") else 0.35
    return _HOST_INTERVAL.get(host)
_last_call: dict[str, float] = {}
_lock = threading.Lock()

_SHARED: dict[str, tuple[float, Any]] = {}
_SHARED_TTL = 86400


class SourceError(RuntimeError):
    """Raised when a data source cannot be reached or returns something unusable."""


def _session() -> requests.Session:
    s = requests.Session()
    retry = Retry(
        total=4,
        backoff_factor=1.0,
        backoff_max=20,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=frozenset({"GET", "POST"}),
        respect_retry_after_header=True,
    )
    adapter = HTTPAdapter(max_retries=retry)
    s.mount("https://", adapter)
    s.mount("http://", adapter)
    s.headers["User-Agent"] = USER_AGENT
    return s


SESSION = _session()


def _throttle(url: str) -> None:
    host = urlparse(url).netloc
    interval = _interval(host)
    if not interval:
        return
    with _lock:
        wait = _last_call.get(host, 0) + interval - time.monotonic()
        if wait > 0:
            time.sleep(wait)
        _last_call[host] = time.monotonic()


def _shared_get(key: str) -> Any:
    hit = _SHARED.get(key)
    if hit and time.monotonic() - hit[0] < _SHARED_TTL:
        return hit[1]
    return None


def _host(url: str) -> str:
    return urlparse(url).netloc


_PLAIN = {
    "RetryError": "kept refusing the request (busy or rate-limited) after several retries",
    "ConnectTimeout": "did not answer the connection in time",
    "ReadTimeout": "took too long to reply",
    "SSLError": "secure connection failed",
    "ProxyError": "blocked by a network proxy",
    "ConnectionError": "could not be reached",
}

_STATUS = {
    401: "refused access (401)", 403: "refused access (403): it may block this server's network",
    404: "has no record (404)", 429: "is rate-limiting this server (429): try again in a minute",
    500: "had an internal error (500)", 502: "is unavailable (502)", 503: "is unavailable (503)",
    504: "timed out (504)",
}


def _status_error(url: str, code: int) -> SourceError:
    return SourceError(f"{_host(url)} {_STATUS.get(code, f'returned HTTP {code}')}")


def _request(method: str, url: str, *, params=None, json_body=None, headers=None, timeout=60) -> requests.Response:
    _throttle(url)
    try:
        return SESSION.request(method, url, params=params, json=json_body, headers=headers, timeout=timeout)
    except requests.RequestException as e:
        # Report only the host and a plain description: the full message would contain the query URL.
        name = e.__class__.__name__
        raise SourceError(f"{_host(url)} {_PLAIN.get(name, f'failed ({name})')}") from None


def get_json(url: str, params: dict | None = None, *, shared: bool = False, headers: dict | None = None,
             timeout: float = 60, allow_404: bool = False, allow_400: bool = False, **_ignored) -> Any:
    params = _with_ncbi_key(url, params)
    key = url + json.dumps(params, sort_keys=True)
    if shared and (hit := _shared_get(key)) is not None:
        return hit
    r = _request("GET", url, params=params, headers={"Accept": "application/json", **(headers or {})}, timeout=timeout)
    if allow_404 and r.status_code == 404:
        return None
    if allow_400 and r.status_code == 400:
        return {}
    if r.status_code >= 400:
        raise _status_error(url, r.status_code)
    try:
        data = r.json()
    except ValueError:
        raise SourceError(f"{_host(url)} did not return JSON") from None
    if shared:
        _SHARED[key] = (time.monotonic(), data)
    return data


def get_text(url: str, params: dict | None = None, *, timeout: float = 60, **_ignored) -> str:
    params = _with_ncbi_key(url, params)
    r = _request("GET", url, params=params, timeout=timeout)
    if r.status_code >= 400:
        raise _status_error(url, r.status_code)
    return r.text


def post_json(url: str, body: dict, *, timeout: float = 60, headers: dict | None = None, **_ignored) -> Any:
    h = {"Content-Type": "application/json", "Accept": "application/json", **(headers or {})}
    r = _request("POST", url, json_body=body, headers=h, timeout=timeout)
    if r.status_code >= 400:
        raise _status_error(url, r.status_code)
    try:
        return r.json()
    except ValueError:
        raise SourceError(f"{_host(url)} did not return JSON") from None


def _with_ncbi_key(url: str, params: dict | None) -> dict | None:
    key = os.environ.get("NCBI_API_KEY")
    if key and "eutils.ncbi.nlm.nih.gov" in url:
        params = {**(params or {}), "api_key": key}
    return params
