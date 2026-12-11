"""An approximate protein position for a variant with no protein change (intronic, UTR, splice, upstream).

Used only to place the variant on the domain map. Two routes, cheapest first:
1. From the c. position VEP gave (c.1840+5G>A -> nearest coding base 1840 -> codon 614).
2. From the genomic position and the Ensembl canonical transcript's exons (one Ensembl request), when there is
   no c. at all, e.g. an upstream or intergenic variant near the gene.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass

from ..http import get_json

ENSEMBL = "https://rest.ensembl.org"
_C = re.compile(r"c\.(?P<sign>[-*])?(?P<n>\d+)(?P<off>[+-]\d+)?")


@dataclass
class ApproxPosition:
    residue: int
    how: str            # plain-language basis, shown on the page


def from_hgvsc(hgvsc: str, protein_length: int) -> ApproxPosition | None:
    c = hgvsc.split(":", 1)[-1] if hgvsc else ""
    m = _C.search(c)
    if not m:
        return None
    n = int(m["n"])
    if m["sign"] == "-":
        return ApproxPosition(1, f"5′ UTR ({c}): placed at the start of the protein")
    if m["sign"] == "*":
        return ApproxPosition(protein_length, f"3′ UTR ({c}): placed at the end of the protein")
    codon = min(max(math.ceil(n / 3), 1), protein_length or math.ceil(n / 3))
    where = f"intronic, nearest coding base c.{n}" if m["off"] else f"coding base c.{n}"
    return ApproxPosition(codon, f"{c}: {where} → codon {codon}")


def from_genome(gene: str, chrom: str, pos: int, protein_length: int) -> ApproxPosition | None:
    """Nearest coding base of the Ensembl canonical transcript to a GRCh38 position, as a codon."""
    d = get_json(f"{ENSEMBL}/lookup/symbol/homo_sapiens/{gene}", {"expand": 1, "content-type": "application/json"})
    tx = next((t for t in d.get("Transcript", []) if t.get("is_canonical") and t.get("Translation")), None)
    if not tx or str(d.get("seq_region_name")) != str(chrom):
        return None
    tl, strand = tx["Translation"], tx["strand"]
    coding = []
    for e in tx["Exon"]:
        s, t = max(e["start"], tl["start"]), min(e["end"], tl["end"])
        if s <= t:
            coding.append((s, t))
    coding.sort(reverse=strand < 0)
    if not coding:
        return None
    offset, best = 0, None             # best = (distance, cds position)
    for s, t in coding:
        seg = t - s + 1
        if s <= pos <= t:
            cds = offset + ((pos - s) if strand > 0 else (t - pos)) + 1
            best = (0, cds)
            break
        for edge, cds in ((s, offset + (1 if strand > 0 else seg)), (t, offset + (seg if strand > 0 else 1))):
            dist = abs(pos - edge)
            if best is None or dist < best[0]:
                best = (dist, cds)
        offset += seg
    dist, cds = best
    codon = min(max(math.ceil(cds / 3), 1), protein_length or math.ceil(cds / 3))
    away = "" if dist == 0 else f", {dist:,} bp from the nearest coding base"
    return ApproxPosition(codon, f"genomic position {chrom}:{pos:,} on {tx['id']}{away} → codon {codon}")
