"""Backup source: myvariant.info (BioThings), used when Ensembl VEP or NCBI ClinVar cannot be reached.

Shared cloud hosts are sometimes rate-limited or blocked by Ensembl and NCBI. myvariant.info serves the
same underlying data from one place:
* dbNSFP: REVEL, AlphaMissense, CADD, BayesDel and the amino-acid change;
* snpEff: consequence, transcript, HGVS and exon;
* ClinVar: the classification per condition (RCV), with review status and number of submitters.

What it does not have: SpliceAI scores, and ClinVar's individual submissions (submitter names, comments,
criteria). The app says so whenever the backup is in use.
"""

from __future__ import annotations

from ..http import get_json
from ..variant import Variant
from .clinvar import ClinVarRecord, Submission
from .insilico import AA3, Annotation

API = "https://myvariant.info/v1/variant"
FIELDS = "dbnsfp,snpeff.ann,clinvar,dbsnp.rsid"
_ONE = {v: k for k, v in AA3.items() if k != "X"}
# snpEff terms that differ from the Sequence Ontology / VEP terms the criteria engine uses.
SNPEFF_TO_SO = {
    "disruptive_inframe_deletion": "inframe_deletion", "conservative_inframe_deletion": "inframe_deletion",
    "disruptive_inframe_insertion": "inframe_insertion", "conservative_inframe_insertion": "inframe_insertion",
    "splice_region_variant": "splice_region_variant", "exon_loss_variant": "transcript_ablation",
}


def hgvs_id(v: Variant) -> str:
    """myvariant.info's HGVS id for a left-aligned VCF variant, e.g. chr7:g.117559591_117559593del."""
    c, p, ref, alt = f"chr{v.chrom}", v.pos, v.ref, v.alt
    if len(ref) == 1 and len(alt) == 1:
        return f"{c}:g.{p}{ref}>{alt}"
    if len(alt) == 1 and ref[0] == alt[0]:                      # deletion
        s, e = p + 1, p + len(ref) - 1
        return f"{c}:g.{s}del" if s == e else f"{c}:g.{s}_{e}del"
    if len(ref) == 1 and alt[0] == ref[0]:                      # insertion
        return f"{c}:g.{p}_{p + 1}ins{alt[1:]}"
    e = p + len(ref) - 1
    return f"{c}:g.{p}_{e}delins{alt}" if e > p else f"{c}:g.{p}delins{alt}"


def fetch(v: Variant) -> dict:
    data = get_json(f"{API}/{hgvs_id(v)}", {"assembly": "hg38", "fields": FIELDS}, allow_404=True)
    if not data:
        raise LookupError("myvariant.info has no record of this variant")
    return data


def _first(x):
    return x[0] if isinstance(x, list) and x else x


def _num(x) -> float | None:
    vals = [x] if not isinstance(x, list) else x
    nums = [float(v) for v in vals if isinstance(v, (int, float))]
    return max(nums) if nums else None


def annotation(v: Variant, gene: str | None, data: dict | None = None) -> Annotation:
    d = data or fetch(v)
    nsfp = d.get("dbnsfp") or {}
    anns = (d.get("snpeff") or {}).get("ann") or []
    anns = anns if isinstance(anns, list) else [anns]
    if gene:
        anns = [a for a in anns if (a.get("genename") or "").upper() == gene.upper()] or anns
    clin_tx = [h for h in ((d.get("clinvar") or {}).get("hgvs") or {}).get("coding", []) if h.startswith("NM_")]
    # Prefer the transcript ClinVar names (usually MANE Select); snpEff's RefSeq versions are older.
    t = next((a for a in anns if clin_tx and a.get("feature_id", "").split(".")[0] == clin_tx[0].split(".")[0]),
             anns[0] if anns else {})
    transcript = clin_tx[0].split(":")[0] if clin_tx else t.get("feature_id", "")
    aa = nsfp.get("aa") or {}
    ref_aa, alt_aa, pos = aa.get("ref"), aa.get("alt"), _first(aa.get("pos"))
    hgvsp = t.get("hgvs_p") or next((h for h in (nsfp.get("hgvsp") or []) if len(h) > 6), "")
    if not ref_aa and hgvsp.startswith("p."):                    # non-dbNSFP variants: read snpEff's p.
        r3, rest = hgvsp[2:5], hgvsp[5:]
        num = "".join(ch for ch in rest if ch.isdigit())
        ref_aa, pos = _ONE.get(r3), int(num) if num else None
        a3 = rest[len(num):len(num) + 3]
        alt_aa = _ONE.get(a3) if a3 in _ONE else ("*" if a3 == "Ter" else None)
    if alt_aa == "X":
        alt_aa = "*"
    effects = [SNPEFF_TO_SO.get(e, e) for e in (t.get("effect") or "").split("&") if e]
    am = nsfp.get("alphamissense") or {}
    am_pred = {"P": "likely_pathogenic", "B": "likely_benign", "A": "ambiguous"}.get(_first(am.get("pred")) or "", None)
    rank, total = t.get("rank"), t.get("total")
    exon = f"{rank}/{total}" if rank and total and "intron" not in (t.get("effect") or "") else None
    return Annotation(
        gene=(t.get("genename") or _first(nsfp.get("genename")) or gene or ""),
        transcript=transcript,
        mane=False,
        hgvsc=f"{transcript}:{t.get('hgvs_c') or nsfp.get('hgvsc') or ''}" if transcript else (t.get("hgvs_c") or ""),
        hgvsp=hgvsp,
        consequences=effects or (["missense_variant"] if ref_aa and alt_aa and ref_aa != alt_aa and alt_aa != "*" else []),
        impact=t.get("putative_impact", ""),
        exon=exon,
        intron=f"{rank}/{total}" if rank and total and "intron" in (t.get("effect") or "") else None,
        protein_pos=int(pos) if pos else None,
        ref_aa=ref_aa,
        alt_aa=alt_aa,
        revel=_num((nsfp.get("revel") or {}).get("score")),
        alphamissense=_num(am.get("score")),
        alphamissense_class=am_pred,
        spliceai={},
        cadd_phred=_num((nsfp.get("cadd") or {}).get("phred")),
        bayesdel=_num(((nsfp.get("bayesdel") or {}).get("add_af") or {}).get("score")),
        rsids=[x for x in [(d.get("dbsnp") or {}).get("rsid")] if x],
    )


def clinvar_records(v: Variant, data: dict | None = None) -> list[ClinVarRecord]:
    """ClinVar at condition (RCV) level. Each RCV becomes one row; submitter detail is not available here."""
    d = data or fetch(v)
    cv = d.get("clinvar") or {}
    if not cv:
        return []
    rcvs = cv.get("rcv") or []
    rcvs = rcvs if isinstance(rcvs, list) else [rcvs]
    subs = []
    for r in rcvs:
        cond = r.get("conditions") or {}
        cond = cond[0] if isinstance(cond, list) and cond else cond
        n = r.get("number_submitters")
        subs.append(Submission(
            scv=r.get("accession", ""), submitter=f"{n} submitter{'s' if n != 1 else ''} (RCV summary)" if n else "RCV summary",
            classification=r.get("clinical_significance", ""), review_status=r.get("review_status", ""),
            last_evaluated=r.get("last_evaluated", ""), submitted="", condition=(cond or {}).get("name", ""),
            moi="", origin=r.get("origin", ""), affected_status="", method="", criteria=[], comment="", pmids=[]))
    from collections import Counter
    non_disease = ("drug response", "risk factor", "association", "protective", "affects", "other", "not provided")
    counts = Counter(s.classification for s in subs
                     if s.classification and not s.classification.lower().startswith(non_disease))
    if not counts:
        aggregate = ""
    elif len(counts) == 1:
        aggregate = next(iter(counts))
    else:
        top, n = counts.most_common(1)[0]
        others = ", ".join(f"{c} {k}" for k, c in counts.most_common()[1:])
        aggregate = f"{top} for {n} of {sum(counts.values())} conditions (also: {others})"
    best = next((s.review_status for s in subs if "expert panel" in s.review_status or "practice guideline" in s.review_status),
                max((s.review_status for s in subs), key=len, default=""))
    title = next((r.get("preferred_name") for r in rcvs if r.get("preferred_name")), hgvs_id(v))
    return [ClinVarRecord(str(cv.get("variant_id", "")), title, aggregate, best,
                          max((s.last_evaluated for s in subs), default=""),
                          list(dict.fromkeys(s.condition for s in subs if s.condition)), subs)]
