"""Step 11: suggest ACMG/AMP criteria from the collected evidence.

Rules follow Richards et al. 2015 (PMID 25741868) with ClinGen SVI refinements, and are replaced by
the selected VCEP's CSpec rule set wherever it specifies a criterion. Every suggestion carries its
reasoning and references; criteria that need case-level or functional data the tool cannot judge
are returned as "review" items pointing at the evidence found, never applied automatically.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from .curation import Curation
from .sources.cspec import VCEPSpec
from . import cutoffs as cutoffs_mod
from .sources.insilico import REVEL_BP4, REVEL_PP3, SPLICEAI_BP4, revel_strength

MET, CONSIDER, NOT_MET, NA = "met", "consider", "not met", "not applicable"

POINTS = {  # Tavtigian et al. 2020, PMID 32720330
    ("P", "Very Strong"): 8, ("P", "Strong"): 4, ("P", "Moderate"): 2, ("P", "Supporting"): 1,
    ("B", "Very Strong"): -8, ("B", "Strong"): -4, ("B", "Moderate"): -2, ("B", "Supporting"): -1,
}
DEFAULT_STRENGTH = {
    "PVS1": "Very Strong", "PS": "Strong", "PM": "Moderate", "PP": "Supporting",
    "BA1": "Stand Alone", "BS": "Strong", "BP": "Supporting",
}
REF = {
    "ACMG": "Richards 2015, PMID:25741868",
    "POINTS": "Tavtigian 2020, PMID:32720330",
    "PVS1": "Abou Tayoun 2018, PMID:30192042",
    "REVEL": "Pejaver 2022, PMID:36413997",
    "SPLICE": "Walker 2023, PMID:37352859",
    "BA1": "Ghosh 2018, PMID:30311383",
    "FREQ": "Whiffin 2017, PMID:28518168",
    "GNOMAD_V4": "ClinGen VCEP Review Committee, gnomAD v4 guidance v3.0 (June 2025)",
    "PP5": "Biesecker 2018, PMID:29543229",
    "PS3": "Brnich 2019, PMID:31892348",
    "PM3": "ClinGen SVI PM3 recommendation v1.0",
    "PS2": "ClinGen SVI de novo recommendation v1.1",
    "PM2": "ClinGen SVI PM2 recommendation v1.0 (PM2_Supporting)",
}


@dataclass
class Criterion:
    code: str
    strength: str
    status: str
    reasoning: str
    refs: list[str] = field(default_factory=list)
    vcep_text: str = ""
    warning: str = ""          # shown prominently, e.g. when PM2 is not met for PS4 / PS1 / PM5

    @property
    def label(self) -> str:
        base = DEFAULT_STRENGTH.get(self.code) or DEFAULT_STRENGTH.get(self.code[:2], "")
        return self.code if self.strength == base else f"{self.code}_{self.strength.replace(' ', '')}"

    @property
    def direction(self) -> str:
        return "B" if self.code.startswith("B") else "P"

    @property
    def points(self) -> int:
        if self.status != MET or self.code == "BA1":
            return 0
        return POINTS.get((self.direction, self.strength), 0)


@dataclass
class Assessment:
    criteria: list[Criterion]
    vcep: VCEPSpec | None
    notes: list[str]

    @property
    def met(self) -> list[Criterion]:
        return [c for c in self.criteria if c.status == MET]

    @property
    def points(self) -> int:
        return sum(c.points for c in self.met)

    @property
    def classification(self) -> str:
        if any(c.code == "BA1" for c in self.met):
            return "Benign (BA1 stand-alone)"
        p = self.points
        if p >= 10:
            return "Pathogenic"
        if p >= 6:
            return "Likely pathogenic"
        if p >= 0:
            return "Uncertain significance"
        if p >= -6:
            return "Likely benign"
        return "Benign"

    @property
    def summary_codes(self) -> str:
        return ", ".join(c.label for c in self.met) or "none"


# ---- VCEP helpers --------------------------------------------------------------------------------

def _vcep_crit(vcep: VCEPSpec | None, code: str):
    return vcep.criteria.get(code) if vcep else None


def _vcep_text(vcep: VCEPSpec | None, code: str) -> str:
    c = _vcep_crit(vcep, code)
    return c.text() if c else ""


def _vcep_blocks(vcep: VCEPSpec | None, code: str) -> bool:
    c = _vcep_crit(vcep, code)
    return bool(c and c.not_applicable)


def _vcep_strengths(vcep: VCEPSpec | None, code: str) -> list[str]:
    c = _vcep_crit(vcep, code)
    return c.applicable_strengths if c else []


def _strength_allowed(vcep, code, wanted: str) -> str | None:
    """Return the strength to use, honouring a VCEP that only allows some strengths."""
    allowed = _vcep_strengths(vcep, code)
    if not allowed:
        return wanted
    if wanted in allowed:
        return wanted
    order = ["Very Strong", "Strong", "Moderate", "Supporting"]
    # cap at the strongest strength the VCEP allows below the one wanted
    for s in order[order.index(wanted):] if wanted in order else order:
        if s in allowed:
            return s
    return None


def _ranges(text: str) -> list[tuple[int, int]]:
    out = []
    for a, b in re.findall(r"(\d[\d,]*)\s*(?:-|–|to)\s*(\d[\d,]*)", text or ""):
        try:
            lo, hi = int(a.replace(",", "")), int(b.replace(",", ""))
        except ValueError:
            continue
        if 0 < lo < hi:
            out.append((lo, hi))
    return out


CLINGEN_BA1 = 0.05          # Ghosh 2018 (PMID 30311383): grpmax FAF > 5%
CLINGEN_PM2_AD = 0.00001    # tool default for dominant contexts without a VCEP (ClinGen gives no number)

# ClinGen BA1 exception list (July 2018): ClinGen allele IDs, and gene + c. as a fallback
BA1_EXCEPTIONS = {
    "CA114709": ("ACAD9", "c.-44_-41dup"), "CA172210": ("GJB2", "c.109G>A"), "CA113797": ("HFE", "c.187C>G"),
    "CA113795": ("HFE", "c.845G>A"), "CA280114": ("MEFV", "c.1105C>T"), "CA280116": ("MEFV", "c.1223G>A"),
    "CA210261": ("PIBF1", "c.1214G>A"), "CA312214": ("ACADS", "c.511C>T"), "CA090886": ("BTD", "c.1330G>C"),
}


def _ba1_exception(cur) -> str:
    caid = (cur.gnomad.caid if cur.gnomad else "") or ""
    if caid in BA1_EXCEPTIONS:
        g, c = BA1_EXCEPTIONS[caid]
        return f"{g} {c}"
    c_dot = (cur.annotation.hgvsc.split(":", 1)[-1] if cur.annotation and cur.annotation.hgvsc else "")
    for g, c in BA1_EXCEPTIONS.values():
        if g == cur.gene and c_dot.startswith(c):
            return f"{g} {c}"
    return ""


PM2_DEPENDENT = {
    "PS4": "case counts or case-control data are not reliable evidence for a variant this frequent in the population",
    "PS1": "a pathogenic call for the same amino-acid change cannot be borrowed if this variant is too common for the "
           "disease",
    "PM5": "a pathogenic call for another change at this residue cannot be borrowed if this variant is too common for "
           "the disease",
    "PM2": "the variant is more frequent than the PM2 threshold",
}


def _warn_if_pm2_fails(crits: list[Criterion]) -> None:
    """When PM2 is not met, warn on PS4, PS1 and PM5 (and PM2 itself): their evidence assumes a rare variant."""
    pm2 = next((c for c in crits if c.code == "PM2"), None)
    if not pm2 or pm2.status != NOT_MET:
        return
    for c in crits:
        if c.code in PM2_DEPENDENT and c.status in (MET, CONSIDER, NOT_MET):
            if c.code != "PM2" and c.status == NOT_MET:
                continue
            c.warning = (f"PM2 not met: {PM2_DEPENDENT[c.code]}. Check the frequency against the disease before "
                         "using this evidence.")


def _excluded_from_frequency(vcep: VCEPSpec | None, hgvsc: str) -> bool:
    if not (vcep and hgvsc and ":" in hgvsc):
        return False
    c = hgvsc.split(":", 1)[1]
    blob = " ".join(_vcep_text(vcep, k) for k in ("BA1", "BS1")).replace("\\", "")
    return c in blob


# ---- main ----------------------------------------------------------------------------------------

def assess(cur: Curation, generic_bs1_ad: float = 0.001, generic_bs1_ar: float = 0.01,
           pm2_ar_max: float = 0.0001) -> Assessment:
    vcep = cur.vcep
    ann = cur.annotation
    notes: list[str] = []
    crits: list[Criterion] = []
    moi = cur.inheritance
    recessive_only = moi == {"AR"}

    if vcep:
        notes.append(f"Using VCEP rule set {vcep.svi_id} ({vcep.vcep}, v{vcep.version}, {vcep.status}).")
    else:
        notes.append("No VCEP rule set applies; using ClinGen SVI general recommendations.")
    if moi:
        notes.append("Inheritance in this context: " + ", ".join(sorted(moi)) + ".")

    crits += _population(cur, vcep, moi, recessive_only, generic_bs1_ad, generic_bs1_ar, pm2_ar_max)
    crits += _computational(cur, vcep)
    crits += _null_and_inframe(cur, vcep)
    crits += _protein(cur, vcep)
    crits += _review_items(cur, vcep)

    _warn_if_pm2_fails(crits)
    for c in crits:
        if not c.vcep_text:
            c.vcep_text = _vcep_text(vcep, c.code)
        if c.status in (MET, CONSIDER) and _vcep_blocks(vcep, c.code):
            c.status = NA
            c.reasoning += f" Not applied: the {vcep.vcep} does not use {c.code}."
    if cur.clinvar:
        notes.append("ClinVar and LOVD assertions are listed as evidence pointers only; PP5/BP6 are not used "
                     f"({REF['PP5']}).")
    if ann and not ann.mane:
        notes.append(f"Annotation is on {ann.transcript}, which is not MANE Select; check the transcript.")
    if vcep and len(cur.vceps) > 1:
        others = ", ".join(f"{v.svi_id} ({v.vcep.replace(' Variant Curation Expert Panel', '')}, "
                           f"{'/'.join(m for d in v.diseases for m in d['moi']) or 'MOI not stated'})"
                           for v in cur.vceps if v is not vcep)
        if getattr(cur, "vcep_confirmed", False):
            sug = cur.vcep_suggested
            notes.append(f"{vcep.svi_id} was chosen by the curator from {len(cur.vceps)} VCEP rule sets"
                         + (" (the one suggested from the PanelApp panel)" if sug == vcep.svi_id else
                            f"; the suggestion from the PanelApp panel was {sug}") + f". Others: {others}.")
        else:
            notes.append(f"WARNING: {vcep.svi_id} was picked automatically from the PanelApp panel and has not been "
                         f"confirmed; other VCEP rule sets also cover {cur.gene}: {others}. Thresholds differ between "
                         "them; confirm the rule set matches the disease you are curating against.")
    result = Assessment(crits, vcep, notes)
    _conflict_notes(cur, result)
    return result


def _conflict_notes(cur: Curation, a: Assessment) -> None:
    """Warn when the suggestion points the opposite way to an expert-panel ClinVar assertion."""
    cls = a.classification.lower()
    ours = "benign" if "benign" in cls else "pathogenic" if "pathogenic" in cls else "vus"
    for r in cur.clinvar:
        for s in r.submissions:
            if not ("expert panel" in s.review_status or "practice guideline" in s.review_status):
                continue
            theirs = s.classification.lower()
            theirs = "benign" if "benign" in theirs else "pathogenic" if "pathogenic" in theirs else "vus"
            if {ours, theirs} == {"benign", "pathogenic"}:
                lean = "benign" if ours == "benign" else "pathogenic"
                a.notes.insert(0, f"WARNING: the criteria met ({a.summary_codes}) point {lean}, which conflicts with "
                                  f"{s.submitter}'s ClinVar assertion ({s.classification}). Check that the selected "
                                  "VCEP and panel context are the right ones for this variant's disease.")
                return


def _population(cur, vcep, moi, recessive_only, bs1_ad, bs1_ar, pm2_ar_max) -> list[Criterion]:
    out = []
    g = cur.gnomad
    ann = cur.annotation
    if g is None:
        return [Criterion("PM2", "Supporting", CONSIDER, "gnomAD could not be queried; check frequency manually.")]
    f = g.best
    faf = f.faf95_grpmax if f else None
    faf_txt = f"{cutoffs_mod.decimal(faf)} ({f.faf95_grpmax_group})" if faf else "not calculable"
    gaf, ggrp = f.grpmax_af if f else (0.0, None)
    thresholds = vcep.frequency_thresholds() if vcep else {}
    excluded = _excluded_from_frequency(vcep, ann.hgvsc if ann else "")
    qc = g.qc_flags
    qc_note = f" gnomAD flags: {', '.join(qc)} - check data quality before relying on frequency." if qc else ""
    freq_for_rules = faf if faf is not None else gaf

    ba1_exception = _ba1_exception(cur)
    if ba1_exception:
        excluded = True

    # BA1 (ClinGen: grpmax FAF > 0.05, Ghosh 2018, with the ClinGen BA1 exception list)
    ba1 = thresholds.get("BA1", CLINGEN_BA1)
    src = f"{vcep.svi_id} threshold" if "BA1" in thresholds else "ClinGen general recommendation, grpmax FAF > 0.05"
    if g.found and freq_for_rules is not None and freq_for_rules > ba1 and not excluded:
        out.append(Criterion("BA1", "Stand Alone", MET,
                             f"gnomAD grpmax FAF {faf_txt} exceeds BA1 ({src}: {cutoffs_mod.decimal(ba1)}).{qc_note}",
                             [g.url, REF["BA1"]]))
    else:
        why = (f"on the ClinGen BA1 exception list ({ba1_exception})" if ba1_exception else
               "listed by the VCEP as a BA1/BS1 exclusion variant" if excluded else
               f"grpmax FAF {faf_txt} ≤ {cutoffs_mod.decimal(ba1)} ({src})")
        out.append(Criterion("BA1", "Stand Alone", NOT_MET, f"Not met: {why}.", [g.url]))

    # BS1
    if "BS1" in thresholds:
        bs1, src = thresholds["BS1"], f"{vcep.svi_id} threshold"
        status = MET if (g.found and freq_for_rules and freq_for_rules > bs1 and not excluded) else NOT_MET
        out.append(Criterion("BS1", "Strong", status,
                             f"grpmax FAF {faf_txt} vs BS1 {cutoffs_mod.decimal(bs1)} ({src}).{qc_note}", [g.url]))
    else:
        bs1 = bs1_ar if recessive_only else bs1_ad
        if g.found and freq_for_rules and freq_for_rules > bs1:
            out.append(Criterion("BS1", "Strong", CONSIDER,
                                 f"grpmax FAF {faf_txt} is above the generic screening value {cutoffs_mod.decimal(bs1)}. ClinGen "
                                 "gives no single BS1 number: use a calculated maximum credible allele frequency "
                                 "(prevalence, penetrance, allelic and genetic heterogeneity) and the grpmax FAF.",
                                 [g.url, REF["FREQ"], REF["GNOMAD_V4"]]))
        else:
            out.append(Criterion("BS1", "Strong", NOT_MET, f"grpmax FAF {faf_txt} below screening value {cutoffs_mod.decimal(bs1)}.",
                                 [g.url]))

    # PM2 (Supporting per SVI)
    pm2_text = _vcep_text(vcep, "PM2")
    allow_one = bool(re.search(r"1 allele allowed|one allele|≤\s*1 allele|single allele", pm2_text, re.I))
    pm2_strength = _strength_allowed(vcep, "PM2", "Supporting") or "Supporting"
    ac = f.ac if (g.found and f) else 0
    if not g.found or ac == 0:
        status, why = MET, "Absent from gnomAD v4 (exomes and genomes)."
        why += " Confirm adequate coverage at this position in the gnomAD browser."
    elif not vcep and not recessive_only:
        # ClinGen gnomAD v4 guidance: do not rely on strict absence; compare the grpmax FAF with a threshold.
        limit = CLINGEN_PM2_AD
        fv = faf or 0.0
        status = MET if fv <= limit else NOT_MET
        why = (f"grpmax FAF {faf_txt if faf else '0 (too few alleles to calculate)'} "
               f"{'≤' if status == MET else '>'} {cutoffs_mod.decimal(limit)}, the tool's generic dominant threshold "
               "(ClinGen gives no number without a VCEP and advises against strict absence; set a calculated "
               f"threshold if the disease prevalence is known). AC {ac}, homozygotes {f.homozygotes}.")
    elif "PM2" in thresholds:
        status = MET if (freq_for_rules or 0) <= thresholds["PM2"] else NOT_MET
        why = f"grpmax FAF {faf_txt} vs VCEP PM2 threshold {cutoffs_mod.decimal(thresholds['PM2'])}."
    elif allow_one and ac <= 1:
        status, why = MET, f"Allele count {ac} in gnomAD; the VCEP allows one allele."
    elif recessive_only and gaf <= pm2_ar_max and f.homozygotes == 0:
        status, why = MET, (f"Recessive context: grpmax AF {cutoffs_mod.decimal(gaf)} ({ggrp}) ≤ {cutoffs_mod.decimal(pm2_ar_max)} with no "
                            "homozygotes.")
    else:
        status, why = NOT_MET, (f"Present in gnomAD (AC {ac}, AN {f.an}, grpmax AF {cutoffs_mod.decimal(gaf)} {ggrp or ''}, "
                                f"homozygotes {f.homozygotes}).")
    out.append(Criterion("PM2", pm2_strength, status, why + qc_note,
                         [g.url, REF["PM2"]] + ([] if vcep else [REF["GNOMAD_V4"]])))

    # BS2 pointer
    if g.found and f:
        if "AR" in moi and f.homozygotes >= 1:
            out.append(Criterion("BS2", "Strong", CONSIDER,
                                 f"{f.homozygotes} homozygote(s) in gnomAD. For a fully penetrant, early-onset "
                                 "recessive disorder this can support BS2 (gnomAD individuals are not phenotyped).",
                                 [g.url]))
        if moi == {"AD"} and f.ac >= 3:
            out.append(Criterion("BS2", "Strong", CONSIDER,
                                 f"AC {f.ac} in gnomAD for a dominant condition; consider BS2 only if the "
                                 "disorder is fully penetrant at an age the gnomAD cohort has reached.", [g.url]))
    return out


def _computational(cur, vcep) -> list[Criterion]:
    ann = cur.annotation
    if not ann:
        return [Criterion("PP3", "Supporting", CONSIDER, "No VEP annotation available.")]
    out = []
    cut = cutoffs_mod.for_vcep(vcep)
    sp_cut = cut.spliceai.value
    sp = ann.spliceai_max
    sp_txt = f"SpliceAI max Δ {sp:.2f}" if sp is not None else "SpliceAI unavailable"
    am_txt = (f"AlphaMissense {ann.alphamissense:.3f} ({ann.alphamissense_class})"
              if ann.alphamissense is not None else "AlphaMissense n/a")
    refs = [REF["REVEL"], REF["SPLICE"]]

    if ann.is_missense:
        # one parser for VCEP numbers, shared with the colour tiles (cutoffs.for_vcep)
        v_pp3 = cut.revel.value if cut.revel.from_vcep else None
        v_bp4 = cut.revel_bp4.value if cut.revel_bp4.from_vcep else None
        if v_pp3 is not None or v_bp4 is not None:
            p_str = (_vcep_strengths(vcep, "PP3") or ["Supporting"])[0]
            b_str = (_vcep_strengths(vcep, "BP4") or ["Supporting"])[0]
            pp3 = p_str if (v_pp3 is not None and ann.revel is not None and ann.revel >= v_pp3) else None
            bp4 = b_str if (v_bp4 is not None and ann.revel is not None and ann.revel <= v_bp4) else None
            basis = f"VCEP REVEL cut-offs (PP3 ≥{v_pp3}, BP4 ≤{v_bp4})"
        else:
            pp3, bp4 = revel_strength(ann.revel)
            pp3 = _strength_allowed(vcep, "PP3", pp3) if pp3 else None
            bp4 = _strength_allowed(vcep, "BP4", bp4) if bp4 else None
            basis = ("ClinGen calibrated REVEL thresholds (PP3 " + ", ".join(f"≥{c:g} {s}" for c, s in REVEL_PP3) +
                     "; BP4 " + ", ".join(f"≤{c} {s}" for c, s in REVEL_BP4) + ")")
        capped = [f"{c}_{s}" for c, s in (("PP3", pp3), ("BP4", bp4)) if s and s != cutoffs_mod.INSILICO_MAX]
        if capped:
            pp3 = cutoffs_mod.INSILICO_MAX if pp3 else None
            bp4 = cutoffs_mod.INSILICO_MAX if bp4 else None
            basis += (f"; the score reaches {capped[0]}, but computational evidence is capped at "
                      f"{cutoffs_mod.INSILICO_MAX} (lab policy)")
        revel_txt = f"REVEL {ann.revel:.3f}" if ann.revel is not None else "REVEL n/a"
        if sp is not None and sp >= sp_cut and not pp3:
            pp3 = "Supporting"
            basis += f"; splicing impact predicted ({sp_txt} ≥ {sp_cut})"
        if bp4 and sp is not None and sp > SPLICEAI_BP4:
            bp4 = None
            basis += f"; BP4 withheld because {sp_txt} > {SPLICEAI_BP4}"
        detail = f"{revel_txt}, {am_txt}, {sp_txt}, CADD {ann.cadd_phred}. Basis: {basis}."
        out.append(Criterion("PP3", pp3 or "Supporting", MET if pp3 else NOT_MET, detail, refs))
        out.append(Criterion("BP4", bp4 or "Supporting", MET if bp4 else NOT_MET, detail, refs))
        if ann.alphamissense_class and ann.revel is not None:
            concord = ("likely_pathogenic" in ann.alphamissense_class) == (ann.revel >= cut.revel.value)
            if not concord and (pp3 or bp4):
                out[-2 if pp3 else -1].reasoning += " Note: AlphaMissense disagrees with REVEL; weigh with care."
    else:
        is_syn = "synonymous_variant" in ann.consequences
        is_intronic = any(c in ann.consequences for c in ("intron_variant", "splice_region_variant",
                                                          "splice_polypyrimidine_tract_variant",
                                                          "splice_donor_region_variant",
                                                          "splice_donor_5th_base_variant"))
        if ann.is_null:
            out.append(Criterion("PP3", "Supporting", NA,
                                 "PP3 is not combined with PVS1 for a predicted null variant.", refs))
        elif sp is not None and sp >= sp_cut:
            out.append(Criterion("PP3", "Supporting", MET, f"{sp_txt} ≥ {sp_cut}: splicing impact predicted.",
                                 refs))
        elif sp is not None and sp <= SPLICEAI_BP4 and (is_syn or is_intronic):
            out.append(Criterion("BP4", "Supporting", MET, f"{sp_txt} ≤ {SPLICEAI_BP4}: no splicing impact predicted.",
                                 refs))
            if is_syn:
                out.append(Criterion("BP7", "Supporting", MET,
                                     f"Synonymous with {sp_txt} ≤ {SPLICEAI_BP4}. Confirm the nucleotide is not highly "
                                     "conserved.", refs))
        else:
            out.append(Criterion("PP3", "Supporting", NOT_MET, f"{sp_txt}; no calibrated predictor reached a cut-off.",
                                 refs))
    return out


def _null_and_inframe(cur, vcep) -> list[Criterion]:
    ann = cur.annotation
    if not ann:
        return []
    out = []
    g = cur.gnomad
    cons = set(ann.consequences)
    loeuf = (g.constraint or {}).get("oe_lof_upper") if g else None
    pli = (g.constraint or {}).get("pli") if g else None
    pli_cut = cutoffs_mod.for_vcep(vcep).pli
    mop = (cur.panel.entry.mode_of_pathogenicity if cur.panel else "") or ""
    lof_mech = []
    if loeuf is not None:
        lof_mech.append(f"gnomAD LOEUF {loeuf:.2f}" + (" (LoF-intolerant)" if loeuf < 0.6 else ""))
    if "AR" in cur.inheritance:
        lof_mech.append("recessive disease (loss of function usually the mechanism)")
    if mop:
        lof_mech.append(f"PanelApp mode of pathogenicity: {mop}")
    mech_txt = "; ".join(lof_mech) or "mechanism not established from the collected data"

    if ann.is_null:
        ex = ann.exon_number
        if {"stop_gained", "frameshift_variant"} & cons and ex:
            n, total = ex
            if n == total:
                status, strength, why = CONSIDER, "Strong", ("In the last exon: predicted to escape NMD. Use PVS1_Strong "
                                                             "only if the truncated region is critical to function, "
                                                             "else PVS1_Moderate.")
            elif n == total - 1:
                status, strength, why = CONSIDER, "Very Strong", (
                    "In the penultimate exon: check whether the premature stop is within the last 50 nt of this exon "
                    "(NMD escape).")
            else:
                status, strength, why = MET, "Very Strong", f"Exon {n}/{total}: predicted to undergo NMD."
            dm = cur.domains
            if dm and dm.nmd and dm.ptc:
                # the transcript's exon structure settles where the premature stop falls
                where = dm.nmd.where(dm.ptc)
                lead = f"Exon {n}/{total}; premature stop at residue {dm.ptc}, {where} on {dm.nmd.transcript}. "
                if "escape NMD" in where:
                    status, strength, why = CONSIDER, "Strong", lead + (
                        "Use PVS1_Strong only if the truncated region (>10% of the protein or a critical region) "
                        "is essential to function, else PVS1_Moderate.")
                elif "re-initiation" in where:
                    status, strength, why = CONSIDER, "Very Strong", lead + (
                        "Check for an in-frame downstream start codon that could rescue the protein before "
                        "applying PVS1 at full strength.")
                else:
                    status, strength, why = MET, "Very Strong", lead + "Predicted to undergo NMD."
        elif {"splice_acceptor_variant", "splice_donor_variant"} & cons:
            status, strength, why = CONSIDER, "Very Strong", (
                "Canonical ±1/2 splice site. Follow the splicing decision tree: predicted exon skipping or cryptic "
                f"site use and whether reading frame/NMD is affected. SpliceAI max Δ {ann.spliceai_max}.")
        elif "start_lost" in cons:
            status, strength, why = CONSIDER, "Moderate", "Initiation codon: PVS1_Moderate unless an in-frame "\
                "alternative start is used and pathogenic variants upstream of it are known."
        else:
            status, strength, why = CONSIDER, "Very Strong", "Predicted null variant; apply the PVS1 decision tree."
        vcep_pvs1 = bool(_vcep_strengths(vcep, "PVS1"))
        gof = re.search(r"gain|dominant.negative|activat", mop, re.I) and not re.search(r"loss", mop, re.I)
        if vcep_pvs1:
            why += f" The {vcep.svi_id} rule set specifies PVS1, so loss of function is an accepted mechanism."
        elif gof:
            status = CONSIDER
            why += " PanelApp records a non-LoF mechanism for this context; PVS1 may not apply."
        elif pli_cut.passes(pli):
            status = CONSIDER
            why += (f" gnomAD pLI {pli:.2f} is ≤{pli_cut.value:g} ({pli_cut.source}): the gene tolerates loss of "
                    "function, so confirm LoF is an established disease mechanism before applying PVS1.")
        elif cur.inheritance == {"AD"} and (loeuf is None or loeuf >= 0.6):
            why += (" LoF intolerance is not evident from gnomAD; confirm loss of function is an established "
                    "mechanism (e.g. ClinGen haploinsufficiency score) before applying.")
        strength = _strength_allowed(vcep, "PVS1", strength) or strength
        out.append(Criterion("PVS1", strength, status, f"{', '.join(ann.consequences)}. {why} ({mech_txt}).",
                             [REF["PVS1"]]))
    else:
        sp = ann.spliceai_max
        sp_cut = cutoffs_mod.for_vcep(vcep).spliceai
        splice_region = {"splice_region_variant", "splice_donor_5th_base_variant", "splice_donor_region_variant",
                         "splice_polypyrimidine_tract_variant"} & cons
        if sp_cut.passes(sp) or splice_region:
            basis = (f"SpliceAI max Δ {sp:.2f} ≥ {sp_cut.value:g} ({sp_cut.source})" if sp_cut.passes(sp) else
                     f"{', '.join(sorted(splice_region))}" + (f", SpliceAI max Δ {sp:.2f}" if sp is not None else
                                                               ", SpliceAI unavailable"))
            out.append(Criterion("PVS1", "Very Strong", CONSIDER,
                                 f"Splicing may be involved: {basis}. Follow the ClinGen splicing decision tree "
                                 "(Walker 2023): PVS1 (RNA) needs RNA evidence or a confident prediction of the "
                                 "outcome (exon skipping, frameshift, NMD); its strength depends on the predicted "
                                 "effect. If PVS1 (RNA) is applied, do not also apply PP3. "
                                 f"({mech_txt}).", [REF["PVS1"], REF["SPLICE"]]))
        else:
            out.append(Criterion("PVS1", "Very Strong", NA,
                                 f"Not a predicted null variant ({', '.join(ann.consequences)}) and no predicted "
                                 "splicing impact."))

    # Without ClinGen validity, a VCEP or GeneReviews, loss of function is not an established mechanism: query PVS1.
    if not (cur.validity or cur.vceps or cur.gene_reviews):
        for c in out:
            if c.code == "PVS1" and c.status in (MET, CONSIDER):
                c.status = CONSIDER
                c.warning = ("PVS1 queried: this gene has no ClinGen gene-disease validity curation, VCEP or "
                             "GeneReviews chapter, so loss of function is not an established disease mechanism. "
                             "Confirm it (case reports, haploinsufficiency, functional data) before applying PVS1.")

    if {"inframe_deletion", "inframe_insertion", "stop_lost"} & cons:
        out.append(Criterion("PM4", "Moderate", MET,
                             f"{', '.join(ann.consequences)} changes protein length. Check it is not in a repetitive "
                             "region (BP3).", [REF["ACMG"]]))
    return out


def _protein(cur, vcep) -> list[Criterion]:
    ann = cur.annotation
    out = []
    if not ann or not ann.is_missense:
        return out
    pos = ann.protein_pos

    # PM1: VCEP residue ranges first, then UniProt domains as a pointer.
    pm1 = _vcep_crit(vcep, "PM1")
    placed = False
    if pm1 and pos:
        for strength in ("Strong", "Moderate", "Supporting"):
            appl, text = pm1.strengths.get(strength, ("", ""))
            if not appl or appl.lower().startswith("not applicable"):
                continue
            hits = [r for r in _ranges(text) if r[0] <= pos <= r[1]]
            if hits:
                note = ""
                if strength == "Moderate" and re.search(r"PS1|PM5", text):
                    note = " The VCEP caps PM1 at Supporting when PS1/PM5 are also applied."
                out.append(Criterion("PM1", strength, MET,
                                     f"Residue {pos} lies in VCEP-defined region {hits[0][0]}-{hits[0][1]}.{note}",
                                     [vcep.url], vcep_text=pm1.text()))
                placed = True
                break
        if not placed and pm1.applicable_strengths:
            out.append(Criterion("PM1", "Moderate", NOT_MET, f"Residue {pos} is outside the VCEP's PM1 regions.",
                                 [vcep.url], vcep_text=pm1.text()))
            placed = True
    dm = getattr(cur, "domains", None)
    if not placed and dm and dm.missense and (dm.focus or dm.window_plp):
        parts = [f"{d.label} ({d.span}): ClinVar {len(d.plp)} P/LP vs {len(d.blb)} B/LB missense"
                 + (f", {d.enrichment:.1f}× the protein-wide P/LP density" if d.enrichment is not None else "")
                 for d in dm.focus]
        where = f"Residue {pos} is in " + "; ".join(parts) + "." if parts else f"Residue {pos} is in no annotated domain."
        local = (f" Within ±{dm.window} residues: {len(dm.window_plp)} P/LP and {len(dm.window_blb)} B/LB.")
        hot = dm.window_plp and not dm.window_blb and len(dm.window_plp) >= 3
        clean = any(d.plp and not d.blb for d in dm.focus)
        hint = (" The region looks like a hotspot without benign variation, which is what PM1 asks for."
                if hot or clean else " Benign variation in the region argues against PM1." if dm.window_blb else "")
        refs = [d.url for d in dm.focus if d.url][:2] or ([cur.protein.url] if cur.protein else [])
        tail = "" if _vcep_blocks(vcep, "PM1") else (
            hint + " No VCEP PM1 rule placed this residue, so this is for the curator to judge "
                   "(ClinGen SVI suggests up to Moderate).")
        out.append(Criterion("PM1", "Moderate", CONSIDER, where + local + tail, refs))
        placed = True
    if not placed and cur.protein:
        doms = [f"{f['type']} {f['description']} ({f['start']}-{f['end']})" for f in cur.protein.features_at_position
                if f["type"] not in ("Topological domain",)]
        if doms:
            out.append(Criterion("PM1", "Moderate", CONSIDER,
                                 f"Residue {pos} is in {'; '.join(doms)}. PM1 needs a hotspot or critical domain "
                                 f"without benign variation. UniProt lists {cur.protein.nearby_disease_variants} "
                                 "disease variants within ±10 residues.", [cur.protein.url]))

    # PS1 / PM5 from ClinVar same-codon variants
    plp = lambda c: c.classification.lower().startswith(("pathogenic", "likely pathogenic"))  # noqa: E731
    reliable = lambda c: "no assertion" not in c.review_status and "no classification" not in c.review_status  # noqa
    same = [c for c in cur.codon if c.same_aa_change and plp(c)]
    other = [c for c in cur.codon if not c.same_aa_change and plp(c)]
    if same:
        c = same[0]
        out.append(Criterion("PS1", "Strong", MET if reliable(c) else CONSIDER,
                             f"A different nucleotide change giving the same amino-acid change ({c.protein_change}) is "
                             f"{c.classification} in ClinVar ({c.review_status}, VCV {c.variation_id}). Check neither "
                             "variant acts through splicing.",
                             [f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{c.variation_id}/"]))
    if other:
        listed = "; ".join(f"{c.protein_change} {c.classification} ({c.review_status})" for c in other[:6])
        strength = "Moderate"
        if len([c for c in other if reliable(c)]) >= 2 and "Strong" in _vcep_strengths(vcep, "PM5"):
            strength = "Strong"
        out.append(Criterion("PM5", strength, MET if any(reliable(c) for c in other) else CONSIDER,
                             f"Different missense change(s) at residue {pos} classified P/LP in ClinVar: {listed}. "
                             "Check Grantham distance and that the other variant is not splice-acting.",
                             [f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{c.variation_id}/" for c in other[:3]]))
    elif cur.codon:
        out.append(Criterion("PM5", "Moderate", NOT_MET,
                             f"Other changes at residue {pos} in ClinVar are not P/LP: "
                             + ", ".join(f"{c.protein_change} {c.classification}" for c in cur.codon[:6]) + "."))

    # PP2 / BP1 pointers from missense constraint
    g = cur.gnomad
    mis_z = (g.constraint or {}).get("mis_z") if g else None
    if mis_z is not None:
        pp2_ok = bool(_vcep_strengths(vcep, "PP2")) if vcep else True
        zc = cutoffs_mod.for_vcep(vcep).mis_z
        if zc.passes(mis_z) and pp2_ok:
            out.append(Criterion("PP2", "Supporting", CONSIDER,
                                 f"gnomAD missense Z = {mis_z:.2f} (>{zc.value:g}, {zc.source}: missense-constrained). "
                                 "PP2 also needs a low "
                                 "rate of benign missense variation in the gene; check the VCEP or ClinVar.",
                                 [g.url] if g else []))
    return out


def _review_items(cur, vcep) -> list[Criterion]:
    """Case-level and functional criteria: list the evidence found, never auto-apply."""
    out = []
    lit = cur.literature
    var_lit = [i for i in lit if i.mentions_variant]

    def pm(items):
        return [f"PMID:{i.article.pmid}" for i in items[:8]]

    func = [i for i in var_lit if "Functional study" in i.categories or "Animal model" in i.categories]
    uni_func = [v for v in (cur.protein.same_residue_variants if cur.protein else [])
                if cur.annotation and v.get("change", "").endswith(cur.annotation.alt_aa or "#")
                and re.search(r"increase|decrease|reduc|loss|abolish|impair|activity", v["description"], re.I)]
    if func or uni_func:
        extra = f" UniProt {uni_func[0]['id']}: '{uni_func[0]['description'][:140]}'." if uni_func else ""
        out.append(Criterion("PS3", "Strong", CONSIDER,
                             f"{len(func)} article(s) naming this variant describe functional or model-organism work."
                             f"{extra} Assess assay validity and controls before applying PS3 at any strength.",
                             pm(func) + [REF["PS3"]]))
    cases = [i for i in var_lit if "Case report / series" in i.categories or "Cohort / screening" in i.categories]
    affected = sum(1 for r in cur.clinvar for s in r.submissions if "yes" in s.affected_status)
    if cases or affected:
        out.append(Criterion("PS4", "Strong", CONSIDER,
                             f"{len(cases)} case/cohort article(s) name this variant; {affected} ClinVar submission(s) "
                             "report affected individuals. Count unrelated probands against the VCEP's PS4 tiers.",
                             pm(cases)))
    if "AR" in cur.inheritance:
        trans = [i for i in var_lit if "Compound het / homozygous" in i.categories]
        if trans:
            out.append(Criterion("PM3", "Moderate", CONSIDER,
                                 f"{len(trans)} article(s) describe biallelic carriers. Score each proband with the "
                                 "SVI PM3 point system (phase and partner-variant classification).",
                                 pm(trans) + [REF["PM3"]]))
    seg = [i for i in var_lit if "Segregation" in i.categories]
    if seg:
        out.append(Criterion("PP1", "Supporting", CONSIDER,
                             f"{len(seg)} article(s) mention segregation. Count informative meioses to set strength.",
                             pm(seg)))
    dn = [i for i in var_lit if "De novo" in i.categories]
    if dn:
        out.append(Criterion("PS2", "Strong", CONSIDER,
                             f"{len(dn)} article(s) mention de novo occurrence. Use the SVI de novo point system "
                             "(confirmed vs assumed, phenotype specificity).", pm(dn) + [REF["PS2"]]))
    # Expert-panel assertion in ClinVar (germline classifications only, one row per panel)
    seen = set()
    germline = ("pathogenic", "likely pathogenic", "uncertain significance", "likely benign", "benign")
    for r in cur.clinvar:
        for s in r.submissions:
            if s.classification.lower() not in germline or s.submitter in seen:
                continue
            if "expert panel" in s.review_status or "practice guideline" in s.review_status:
                seen.add(s.submitter)
                crit = ", ".join(s.criteria) or "see the SCV text"
                out.append(Criterion("ClinVar expert panel", "", CONSIDER,
                                     f"{s.submitter} classified this variant {s.classification} "
                                     f"({s.last_evaluated or s.submitted}); codes mentioned in its evidence text: {crit}. "
                                     "An expert-panel assertion should normally be adopted unless new evidence exists.",
                                     [r.url]))
    return out
