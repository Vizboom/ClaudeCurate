"""Start a curation from a link, e.g. an Excel HYPERLINK built from a row's gene and coordinates.

    https://claudecurate.streamlit.app/#gene=RYR1&variant=19-38457545-C-T
    https://claudecurate.streamlit.app/#gene=RYR1&chrom=19&pos=38457545&ref=C&alt=T&assembly=GRCh37

The details go after "#", the URL fragment, which browsers never send in an HTTP request: no web server,
proxy or access log on the way sees them. LINK_JS runs in the page, reads the fragment, removes it from the
address bar (replacing the history entry) and passes it to the app over its websocket.

variant takes anything the input box takes (coordinates, HGVS, protein change, rsID); URL-encode it when it
holds ">" or spaces.
"""

from __future__ import annotations

from urllib.parse import parse_qs

LINK_JS = """
export default function (component) {
  const pattern = /(^#|&)(gene|symbol|variant|hgvs|var|chrom|chr)=/i;
  window.__ccLinkSend = component.setTriggerValue;  // the latest mount's sender
  const take = () => {
    const h = window.location.hash;
    if (h && pattern.test(h)) {
      history.replaceState(null, "", window.location.pathname);
      window.__ccLinkSend("link", h.slice(1));
    }
  };
  if (!window.__ccLinkListening) {  // a link opened in a tab where the app is already loaded
    window.__ccLinkListening = true;
    window.addEventListener("hashchange", take);
  }
  take();
}
"""


# On the sign-in page: drop a curation link from the address bar and explain why nothing started.
SIGNIN_JS = """
export default function (component) {
  const { parentElement } = component;
  const h = window.location.hash;
  if (h && /(^#|&)(gene|symbol|variant|hgvs|var|chrom|chr)=/i.test(h)) {
    history.replaceState(null, "", window.location.pathname);
    const note = document.createElement("div");
    note.style.cssText = "background:#e8f1f8;border-radius:6px;padding:12px 16px;margin:8px 0;color:#1d3b53";
    note.textContent = "You opened a curation link. Sign in, then click the link again to start it.";
    parentElement.appendChild(note);
  }
}
"""


def link_fragment(raw: str | None) -> dict:
    """The fields of a '#gene=…&variant=…' fragment, first value of each."""
    if not raw:
        return {}
    return {k: v[0] for k, v in parse_qs(raw.lstrip("#"), keep_blank_values=False).items()}

ASSEMBLIES = {"grch38": "GRCh38", "hg38": "GRCh38", "38": "GRCh38", "grch37": "GRCh37", "hg19": "GRCh37",
              "37": "GRCh37", "b37": "GRCh37"}


def read_link(qp) -> tuple[str, str, str] | None:
    """(gene, variant, assembly) from the page's query string, or None when the page was opened without one."""
    def get(*names):
        for n in names:
            v = qp.get(n) or qp.get(n.upper())
            if v:
                return str(v).strip()
        return ""
    gene = get("gene", "symbol").upper()
    variant = get("variant", "hgvs", "var")
    if not variant:
        chrom, pos, ref, alt = get("chrom", "chr"), get("pos", "position"), get("ref"), get("alt")
        if chrom and pos and ref and alt:
            variant = f"{chrom.removeprefix('chr')}-{pos}-{ref}-{alt}"
    if not (gene or variant):
        return None
    assembly = ASSEMBLIES.get(get("assembly", "build", "genome").lower().replace(" ", ""), "GRCh38")
    return gene, variant, assembly
