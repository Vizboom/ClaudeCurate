"""Step 9b: LOVD (Global Variome shared installation) entries for the variant."""

from __future__ import annotations

from dataclasses import dataclass

from ..http import get_json
from ..variant import Variant

BASE = "https://databases.lovd.nl/shared"

# LOVD effect codes -> readable classifications
EFFECT = {
    "functionAffected": "Pathogenic / affects function",
    "probablyAffected": "Likely pathogenic",
    "unknown": "Uncertain / VUS",
    "probablyNoFunctionAffected": "Likely benign",
    "functionNotAffected": "Benign / does not affect function",
    "notClassified": "Not classified",
    "notTested": "Not tested",
}


@dataclass
class LovdEntry:
    lovd_id: str
    dbid: str
    dna: str
    protein: str
    effect_reported: str
    effect_concluded: str
    owner: str
    created: str
    edited: str
    times_reported: str

    @property
    def url(self) -> str:
        return f"{BASE}/variants/{self.lovd_id}"


def entries_for(gene: str, variant: Variant, hgvsc: str | None) -> list[LovdEntry]:
    rows = []
    # Search by GRCh38 genomic position, then keep exact allele matches.
    data = get_json(f"{BASE}/api/rest.php/variants/{gene.upper()}",
                    {"search_position": f"chr{variant.chrom}:{variant.pos}", "format": "application/json"},
                    ttl=7 * 86400, allow_404=True) or []
    rows += data if isinstance(data, list) else []
    if not rows and hgvsc and ":" in hgvsc:
        data = get_json(f"{BASE}/api/rest.php/variants/{gene.upper()}",
                        {"search_Variant/DNA": hgvsc.split(":", 1)[1], "format": "application/json"},
                        ttl=7 * 86400, allow_404=True) or []
        rows += data if isinstance(data, list) else []

    want_g = f"chr{variant.chrom}:g.{variant.pos}{variant.ref}>{variant.alt}" if variant.is_snv else None
    want_c = hgvsc.split(":", 1)[1] if hgvsc and ":" in hgvsc else None
    out = []
    for r in rows:
        g38 = (r.get("variant_genomic") or {}).get("hg38", "")
        dnas = [t.get("DNA", "") for t in (r.get("variants_on_transcripts") or {}).values()]
        if want_g and g38 and g38 != want_g:
            continue
        if not g38 and want_c and want_c not in dnas:
            continue
        tx = next(iter((r.get("variants_on_transcripts") or {}).values()), {})
        out.append(LovdEntry(
            lovd_id=r.get("id", ""),
            dbid=r.get("Variant/DBID", ""),
            dna=", ".join(r.get("Variant/DNA") or []),
            protein=tx.get("protein", ""),
            effect_reported=", ".join(EFFECT.get(x, x) for x in r.get("effect_reported") or []),
            effect_concluded=", ".join(EFFECT.get(x, x) for x in r.get("effect_concluded") or []),
            owner=", ".join(r.get("owned_by") or []),
            created=(r.get("created_date") or "")[:10],
            edited=(r.get("edited_date") or "")[:10],
            times_reported=str(r.get("Times_reported", "")),
        ))
    return out
