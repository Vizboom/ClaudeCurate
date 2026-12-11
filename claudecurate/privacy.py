"""Keep the queried variant out of every log, console and traceback.

Call silence() before any query is handled. After it:
* every Python logging call is dropped, including Streamlit's "Uncaught app exception" traceback;
* warnings are not printed;
* an exception that escapes in any thread prints only its type, never its message or traceback,
  because messages can contain the variant.
"""

from __future__ import annotations

import logging
import sys
import threading
import warnings


def _quiet_hook(exc_type, exc, tb) -> None:  # noqa: ARG001
    sys.stderr.write(f"claudecurate: internal error ({exc_type.__name__})\n")


def _quiet_thread_hook(args) -> None:
    if args.exc_type is not SystemExit:
        _quiet_hook(args.exc_type, None, None)


def silence() -> None:
    logging.disable(logging.CRITICAL)  # drops every record at every level, for every logger
    warnings.filterwarnings("ignore")
    sys.excepthook = _quiet_hook
    threading.excepthook = _quiet_thread_hook


PURGE_AFTER_SECONDS = 20


def purge_download(data: bytes, delay: float = PURGE_AFTER_SECONDS) -> None:
    """Delete a generated report from Streamlit's in-memory file store `delay` seconds from now.

    Streamlit keeps a downloaded file until two clean-up passes after its button disappears, so its
    /media link would keep working for a while. This removes it shortly after the browser has fetched it.
    """
    t = threading.Timer(delay, purge_now, args=(data,))
    t.daemon = True
    t.start()


def purge_now(data: bytes) -> int:
    """Remove every stored file whose bytes are `data`; returns how many were removed."""
    try:
        from streamlit.runtime import Runtime

        mgr = Runtime.instance().media_file_mgr
    except Exception:
        return 0
    return _purge_from(mgr, data)


def _purge_from(mgr, data: bytes) -> int:
    storage = mgr._storage
    with mgr._lock:
        ids = [fid for fid, f in list(storage._files_by_id.items()) if f.content == data]
        for fid in ids:
            storage.delete_file(fid)
            mgr._file_metadata.pop(fid, None)
    return len(ids)
