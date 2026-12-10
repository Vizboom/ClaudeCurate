"""Shared HTTP layer: one requests session, retries, polite rate limiting and a small disk cache.

Every data source goes through :func:`get_json`, :func:`get_text` or :func:`post_json` so that
repeat curations of the same gene do not hammer public services.
"""

from __future__ import annotations

import hashlib
import json
import os
import threading
import time
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

USER_AGENT = "ClaudeCurate/0.1 (variant curation tool; +https://github.com/Vizboom/ClaudeCurate)"
CACHE_DIR = Path(os.environ.get("CLAUDECURATE_CACHE", Path.home() / ".cache" / "claudecurate"))

# Minimum seconds between requests to the same host. NCBI allows 3/s without an API key, 10/s with.
_HOST_INTERVAL = {
    "eutils.ncbi.nlm.nih.gov": 0.11 if os.environ.get("NCBI_API_KEY") else 0.35,
    "rest.ensembl.org": 0.07,
    "gnomad.broadinstitute.org": 0.2,
}
_last_call: dict[str, float] = {}
_lock = threading.Lock()


class SourceError(RuntimeError):
    """Raised when a data source cannot be reached or returns something unusable."""


def _session() -> requests.Session:
    s = requests.Session()
    retry = Retry(
        total=4,
        backoff_factor=1.0,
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
    interval = _HOST_INTERVAL.get(host)
    if not interval:
        return
    with _lock:
        wait = _last_call.get(host, 0) + interval - time.monotonic()
        if wait > 0:
            time.sleep(wait)
        _last_call[host] = time.monotonic()


def _cache_path(key: str) -> Path:
    return CACHE_DIR / (hashlib.sha256(key.encode()).hexdigest() + ".json")


def _cache_get(key: str, ttl: float | None) -> Any:
    if not ttl:
        return None
    p = _cache_path(key)
    try:
        if time.time() - p.stat().st_mtime < ttl:
            return json.loads(p.read_text())["v"]
    except (OSError, ValueError, KeyError):
        pass
    return None


def _cache_put(key: str, value: Any, ttl: float | None) -> None:
    if not ttl:
        return
    try:
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        tmp = _cache_path(key).with_suffix(".tmp")
        tmp.write_text(json.dumps({"v": value}))
        tmp.replace(_cache_path(key))
    except OSError:
        pass  # a cache failure must never break a curation


def _request(method: str, url: str, *, params=None, json_body=None, headers=None, timeout=60) -> requests.Response:
    _throttle(url)
    try:
        r = SESSION.request(method, url, params=params, json=json_body, headers=headers, timeout=timeout)
    except requests.RequestException as e:
        raise SourceError(f"{urlparse(url).netloc}: {e.__class__.__name__}: {e}") from e
    return r


def get_json(url: str, params: dict | None = None, *, ttl: float | None = 86400, headers: dict | None = None,
             timeout: float = 60, allow_404: bool = False) -> Any:
    params = _with_ncbi_key(url, params)
    key = "GET " + url + json.dumps(params, sort_keys=True)
    hit = _cache_get(key, ttl)
    if hit is not None:
        return hit
    h = {"Accept": "application/json", **(headers or {})}
    r = _request("GET", url, params=params, headers=h, timeout=timeout)
    if allow_404 and r.status_code == 404:
        return None
    if r.status_code >= 400:
        raise SourceError(f"{urlparse(url).netloc} returned HTTP {r.status_code}: {r.text[:200]}")
    try:
        data = r.json()
    except ValueError as e:
        raise SourceError(f"{urlparse(url).netloc} did not return JSON") from e
    _cache_put(key, data, ttl)
    return data


def get_text(url: str, params: dict | None = None, *, ttl: float | None = 86400, timeout: float = 60) -> str:
    params = _with_ncbi_key(url, params)
    key = "GETTEXT " + url + json.dumps(params, sort_keys=True)
    hit = _cache_get(key, ttl)
    if hit is not None:
        return hit
    r = _request("GET", url, params=params, timeout=timeout)
    if r.status_code >= 400:
        raise SourceError(f"{urlparse(url).netloc} returned HTTP {r.status_code}")
    _cache_put(key, r.text, ttl)
    return r.text


def post_json(url: str, body: dict, *, ttl: float | None = 86400, timeout: float = 60,
              headers: dict | None = None) -> Any:
    key = "POST " + url + json.dumps(body, sort_keys=True)
    hit = _cache_get(key, ttl)
    if hit is not None:
        return hit
    h = {"Content-Type": "application/json", "Accept": "application/json", **(headers or {})}
    r = _request("POST", url, json_body=body, headers=h, timeout=timeout)
    if r.status_code >= 400:
        raise SourceError(f"{urlparse(url).netloc} returned HTTP {r.status_code}: {r.text[:300]}")
    data = r.json()
    _cache_put(key, data, ttl)
    return data


def _with_ncbi_key(url: str, params: dict | None) -> dict | None:
    key = os.environ.get("NCBI_API_KEY")
    if key and "eutils.ncbi.nlm.nih.gov" in url:
        params = {**(params or {}), "api_key": key}
    return params
