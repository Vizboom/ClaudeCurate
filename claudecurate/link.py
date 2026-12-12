"""Start a curation from a link, e.g. an Excel HYPERLINK built from a row's gene and coordinates.

    https://claudecurate.streamlit.app/?gene=RYR1&variant=19-38457545-C-T
    https://claudecurate.streamlit.app/?gene=RYR1&chrom=19&pos=38457545&ref=C&alt=T&assembly=GRCh37

variant takes anything the input box takes (coordinates, HGVS, protein change, rsID); URL-encode it when it
holds ">" or spaces. The app clears these from the address bar as soon as it has read them.
"""

from __future__ import annotations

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
