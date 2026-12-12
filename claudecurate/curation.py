"""Holds one curation's evidence and runs each step, recording failures per step instead of aborting."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any, Callable

from .sources import (clingen, clinvar, cspec, genereviews, gnomad, insilico, literature, lovd, panelapp,
                      protein)
from .sources import domains as domains_mod
from .sources import case_reports as case_reports_mod
from .sources import myvariant
from .variant import Variant, parse_variant


_STOP = {"and", "the", "of", "with", "to", "related", "disease", "disorder", "disorders", "syndrome", "panel",
          "gene", "type", "autosomal", "dominant", "recessive", "inheritance", "mim", "susceptibility"}


def _words(text: str) -> set[str]:
    """Lower-case content words, crudely stemmed so 'myopathies' matches 'myopathy'."""
    import re
    out = set()
    for w in re.findall(r"[a-z]{4,}", text.lower()):
        if w in _STOP:
            continue
        for suf in ("ies", "es", "s"):
            if w.endswith(suf) and len(w) > len(suf) + 3:
                w = w[: -len(suf)] + ("y" if suf == "ies" else "")
                break
        out.add(w)
    return out


_CLINVAR_NAME = re.compile(r"^(?P<tx>N[MR]_\d+(?:\.\d+)?)(?:\([^)]*\))?:(?P<c>[cn]\.[^\s(]+)(?:\s*\((?P<p>p\.[^)]+)\))?")


def _after_colon(h: str) -> str:
    return h.split(":", 1)[1] if ":" in h else h


def _predicted(hgvsp: str) -> str:
    """p.Arg614Cys -> p.(Arg614Cys): a protein change predicted from DNA is written in brackets (HGVS)."""
    p = _after_colon(hgvsp or "")
    if not p.startswith("p.") or p.startswith("p.(") or p in ("p.?", "p.="):
        return p
    return f"p.({p[2:]})"


@dataclass
class TranscriptSummary:
    transcript: str
    hgvsc: str
    hgvsp: str          # predicted, e.g. p.(Arg614Cys)
    basis: str          # MANE Select / ClinVar transcript / VEP transcript

    @property
    def line(self) -> str:
        return f"{self.transcript}:{self.hgvsc}" + (f" {self.hgvsp}" if self.hgvsp else "")


@dataclass
class VcepMatch:
    vcep: cspec.VCEPSpec
    panel_words: list[str]          # shared with the panel name, disorders and phenotypes
    description_words: list[str]    # shared with the panel description only
    moi_match: bool

    @property
    def score(self) -> int:
        return 2 * len(self.panel_words) + len(self.description_words)

    @property
    def reason(self) -> str:
        bits = []
        if self.panel_words:
            bits.append("panel shares " + ", ".join(self.panel_words))
        if self.description_words:
            bits.append("panel description shares " + ", ".join(self.description_words))
        if not bits:
            bits.append("no disease words in common with the panel")
        if self.moi_match:
            bits.append("inheritance matches")
        return "; ".join(bits)


@dataclass
class Curation:
    gene: str
    variant: Variant | None = None
    gene_summary: panelapp.GeneSummary | None = None
    panel: panelapp.PanelContext | None = None
    validity: list[clingen.ValidityCuration] = field(default_factory=list)
    vceps: list[cspec.VCEPSpec] = field(default_factory=list)
    vcep: cspec.VCEPSpec | None = None
    gene_reviews: list[genereviews.GeneReview] = field(default_factory=list)
    gnomad: gnomad.GnomadResult | None = None
    annotation: insilico.Annotation | None = None
    protein: protein.ProteinContext | None = None
    domains: "domains_mod.DomainAnalysis | None" = None
    clinvar: list[clinvar.ClinVarRecord] = field(default_factory=list)
    codon: list[clinvar.CodonVariant] = field(default_factory=list)
    lovd: list[lovd.LovdEntry] = field(default_factory=list)
    hgmd: list[literature.HgmdEntry] = field(default_factory=list)
    mastermind_pmids: list[str] = field(default_factory=list)
    literature: list[literature.LiteratureItem] = field(default_factory=list)
    case_reports: "case_reports_mod.CaseReportSummary | None" = None
    case_reports_reason: str = ""            # why the case-report scan did or did not run
    vcep_confirmed: bool = False             # the curator chose the rule set (needed when several VCEPs apply)
    vcep_suggested: str = ""                 # svi_id suggested from the PanelApp panel
    panel_description: str = ""
    errors: dict[str, str] = field(default_factory=dict)
    notes: dict[str, str] = field(default_factory=dict)   # e.g. "a backup source was used"

    # ---- the variant on its reference transcript ---------------------------------------------
    def transcript_summary(self) -> "TranscriptSummary | None":
        """MANE Select transcript with its c. and predicted p.; without MANE, ClinVar's transcript for the variant."""
        ann = self.annotation
        if ann and ann.mane and ann.hgvsc:
            return TranscriptSummary(ann.transcript, _after_colon(ann.hgvsc), _predicted(ann.hgvsp), "MANE Select")
        for r in self.clinvar:
            m = _CLINVAR_NAME.match(r.title or "")
            if m:
                return TranscriptSummary(m["tx"], m["c"], _predicted(m["p"] or (ann.hgvsp if ann and
                                         ann.transcript.split(".")[0] == m["tx"].split(".")[0] else "")),
                                         "ClinVar transcript (no MANE Select)")
        if ann and ann.hgvsc:
            return TranscriptSummary(ann.transcript, _after_colon(ann.hgvsc), _predicted(ann.hgvsp),
                                     "Ensembl VEP transcript (no MANE Select or ClinVar record)")
        return None

    # ---- helpers -----------------------------------------------------------------------------
    def _run(self, step: str, fn: Callable[[], Any]) -> Any:
        try:
            self.errors.pop(step, None)
            return fn()
        except (ValueError, LookupError, RuntimeError) as e:  # our own, readable messages
            self.errors[step] = str(e)
            return None
        except Exception as e:  # every source is optional; record and carry on
            self.errors[step] = f"{e.__class__.__name__}: {e}"
            return None

    def _with_backup(self, step: str, primary: Callable[[], Any], backup: Callable[[], Any], note: str) -> Any:
        """Run the main source; if it fails, try the backup and say so."""
        self.notes.pop(step, None)
        result = self._run(step, primary)
        if step not in self.errors:
            return result
        first = self.errors.pop(step)
        result = self._run(step, backup)
        if step in self.errors:
            self.errors[step] = f"{first}. The backup source failed too: {self.errors[step]}"
            return None
        self.notes[step] = f"{first}. {note}"
        return result

    def _need_variant(self, step: str) -> bool:
        if self.variant:
            return True
        self.errors[step] = "Skipped: the variant could not be read (see the message at the top)."
        return False

    @property
    def inheritance(self) -> set[str]:
        """AD/AR/XL from the chosen panel, falling back to ClinGen curations."""
        if self.panel:
            codes = panelapp.inheritance_codes(self.panel.entry.moi)
            if codes:
                return codes
        return {c.moi for c in self.validity if c.moi in ("AD", "AR", "XL", "XLR", "XLD")}

    # ---- steps -------------------------------------------------------------------------------
    def set_variant(self, text: str, assembly: str = "GRCh38") -> None:
        self.variant = self._run("variant", lambda: parse_variant(text, assembly, self.gene))

    def step_gene(self) -> None:
        self.gene_summary = self._run("panelapp", lambda: panelapp.gene_summary(self.gene))

    def step_panel(self, panel_id: int) -> None:
        if not self.gene_summary:
            return
        entry = next((p for p in self.gene_summary.panels if p.panel_id == panel_id), None)
        if entry:
            self.panel = self._run("panel", lambda: panelapp.panel_context(self.gene, entry))

    def step_validity(self) -> None:
        self.validity = self._run("clingen", lambda: clingen.gene_validity(self.gene)) or []

    def step_vcep(self) -> None:
        self.vceps = self._run("cspec", lambda: cspec.find_vceps(self.gene)) or []
        for v in self.vceps:
            self._run("cspec", lambda v=v: cspec.load_criteria(v))
        if len(self.vceps) > 1 and self.panel and not self.panel_description:
            self.panel_description = self._run(
                "panel_description", lambda: panelapp.panel_description(self.panel.entry.panel_id)) or ""
            self.errors.pop("panel_description", None)   # optional: the panel name still guides the suggestion
        best = self.best_vcep()
        self.vcep_suggested = best.svi_id if best else ""
        if self.vceps and not self.vcep:
            self.vcep = best
        # one rule set needs no choice; several must be confirmed by the curator
        self.vcep_confirmed = len(self.vceps) <= 1

    def choose_vcep(self, svi_id: str) -> None:
        self.vcep = next(v for v in self.vceps if v.svi_id == svi_id)
        self.vcep_confirmed = True

    @property
    def needs_vcep_choice(self) -> bool:
        return len(self.vceps) > 1 and not self.vcep_confirmed

    def vcep_disease_names(self, v: cspec.VCEPSpec) -> list[str]:
        """MONDO ids from CSpec, named via the ClinGen validity curations where possible."""
        names = {c.mondo: c.disease for c in self.validity}
        return [names.get(d["mondo"], d["mondo"]) for d in v.diseases]

    def vcep_suggestions(self) -> list["VcepMatch"]:
        """Rank the rule sets against the chosen PanelApp panel: its name, disorders and phenotypes count double,
        its description once; then inheritance, then Released status.

        A gene can have several VCEPs (RYR1: malignant hyperthermia vs congenital myopathy) whose thresholds
        differ by orders of magnitude, so the disease context matters more than anything.
        """
        moi_words = {"AD": "dominant", "AR": "recessive", "XL": "x-linked"}
        want = {moi_words[c] for c in self.inheritance if c in moi_words}
        core, desc = set(), set()
        if self.panel:
            e = self.panel.entry
            core = _words(" ".join([e.panel_name, *e.phenotypes, *e.relevant_disorders]))
            desc = _words(self.panel_description) - core
        out = []
        for v in self.vceps:
            vwords = _words(" ".join([v.vcep.replace("Variant Curation Expert Panel", ""),
                                      *self.vcep_disease_names(v)]))
            mois = " ".join(m for d in v.diseases for m in d["moi"]).lower()
            out.append(VcepMatch(v, sorted(core & vwords), sorted(desc & vwords), any(w in mois for w in want)))
        return sorted(out, key=lambda m: (-m.score, m.vcep.status != "Released", not m.moi_match, m.vcep.svi_id))

    def best_vcep(self) -> cspec.VCEPSpec | None:
        ranked = self.vcep_suggestions()
        return ranked[0].vcep if ranked else None

    def step_genereviews(self) -> None:
        self.gene_reviews = self._run("genereviews", lambda: genereviews.gene_reviews(self.gene)) or []

    def step_case_reports(self) -> None:
        """PubMed case reports, only when the gene has no ClinGen validity curation, VCEP or GeneReviews chapter.

        It costs up to three PubMed requests, so it is skipped whenever curated evidence exists, and also when
        one of those three sources could not be reached (absence would then be unknown)."""
        self.case_reports = None
        failed = [n for k, n in (("clingen", "ClinGen"), ("cspec", "CSpec"), ("genereviews", "GeneReviews"))
                  if k in self.errors]
        have = [n for n, x in (("ClinGen gene-disease validity", self.validity), ("a VCEP", self.vceps),
                               ("GeneReviews", self.gene_reviews)) if x]
        if have:
            self.case_reports_reason = "Not run: the gene has " + ", ".join(have) + "."
            return
        if failed:
            self.case_reports_reason = ("Not run: " + ", ".join(failed) + " could not be reached, so it is not "
                                        "known that curated evidence is missing.")
            return
        entry = self.panel.entry if self.panel else None
        self.case_reports = self._run("case_reports", lambda: case_reports_mod.scan(
            self.gene, self.gene_summary.name if self.gene_summary else "",
            entry.panel_name if entry else "", entry.phenotypes if entry else [], self.annotation))
        self.case_reports_reason = ("Run because the gene has no ClinGen gene-disease validity curation, no VCEP "
                                    "and no GeneReviews chapter.")

    def step_gnomad(self) -> None:
        if self._need_variant("gnomad"):
            self.gnomad = self._run("gnomad", lambda: gnomad.lookup(self.variant.gnomad_id, self.gene))

    def step_insilico(self) -> None:
        if self._need_variant("insilico"):
            self.annotation = self._with_backup(
                "insilico", lambda: insilico.annotate(self.variant, self.gene),
                lambda: myvariant.annotation(self.variant, self.gene),
                "Scores below come from the backup source myvariant.info (dbNSFP: REVEL, AlphaMissense, CADD; snpEff "
                "for the consequence). SpliceAI is not available from it: check splicing at "
                "https://spliceailookup.broadinstitute.org.")

    def step_protein(self) -> None:
        self.protein = self._run("protein", lambda: protein.protein_context(self.gene, self.annotation))

    def step_domains(self) -> None:
        """Domain map, ClinVar density per domain and the literature on the variant's domain (needs step_protein)."""
        if not self.protein:
            self.errors["domains"] = "Skipped: UniProt could not be read in step 8."
            return
        tx = self.annotation.transcript if self.annotation else None
        missense = self._run("domains_clinvar", lambda: clinvar.classified_missense(self.gene, tx))
        p = self.protein
        approx = None
        if not (self.annotation and self.annotation.protein_pos):
            approx = self._approx_position(len(p.sequence))
        self.domains = self._run("domains", lambda: domains_mod.analyse(
            self.gene, p.accession, p.sequence, p.name, p.all_regions, self.annotation, missense, approx=approx))
        if self.domains:
            from .sources import nmd
            self.domains.nmd = self._run("nmd", lambda: nmd.nmd_regions(self.gene, tx))
            self.domains.ptc = nmd.ptc_residue(self.annotation)

    def _approx_position(self, length: int):
        """Nearest codon for a variant with no protein change: from its c. position, else from the genome."""
        from .http import SourceError
        from .sources import position
        if self.annotation and self.annotation.hgvsc:
            a = position.from_hgvsc(self.annotation.hgvsc, length)
            if a:
                return a
        if self.variant:
            try:
                return position.from_genome(self.gene, self.variant.chrom, self.variant.pos, length)
            except (SourceError, KeyError, ValueError):
                return None
        return None

    def step_databases(self) -> None:
        if not self._need_variant("clinvar"):
            return
        self.clinvar = self._with_backup(
            "clinvar", lambda: clinvar.records_for(self.variant),
            lambda: myvariant.clinvar_records(self.variant),
            "ClinVar below comes from the backup source myvariant.info: one row per condition (RCV) with its "
            "classification, review status and number of submitters, but not the individual submissions.") or []
        if self.annotation and self.annotation.protein_short:
            own = {r.variation_id for r in self.clinvar}
            codon = self._run("clinvar_codon", lambda: clinvar.same_codon(
                self.gene, self.annotation.protein_short, self.annotation.alt_aa)) or []
            self.codon = [c for c in codon if c.variation_id not in own]
        self.lovd = self._run("lovd", lambda: lovd.entries_for(
            self.gene, self.variant, self.annotation.hgvsc if self.annotation else None)) or []

    def step_literature(self, hgmd_text: str = "", mastermind_token: str = "", mastermind_text: str = "") -> None:
        self.hgmd = literature.parse_hgmd(hgmd_text) if hgmd_text.strip() else []
        mm = []
        if mastermind_token:
            mm = self._run("mastermind", lambda: literature.mastermind_articles(
                mastermind_token, self.gene, self.annotation)) or []
        if mastermind_text.strip():
            mm += literature._pmids(mastermind_text)
        self.mastermind_pmids = list(dict.fromkeys(mm))
        self.literature = self._run("literature", lambda: literature.categorise(
            self.pmid_sources(), self.annotation)) or []

    def pmid_sources(self) -> dict[str, list[str]]:
        """Every PMID collected so far, with where it came from."""
        out: dict[str, list[str]] = {}

        def add(pmids, label):
            for p in pmids:
                p = str(p).strip()
                if p.isdigit():
                    out.setdefault(p, [])
                    if label not in out[p]:
                        out[p].append(label)

        for e in self.hgmd:
            add(e.pmids, f"HGMD {e.accession}".strip())
        add(self.mastermind_pmids, "Mastermind")
        for r in self.clinvar:
            for s in r.submissions:
                add(s.pmids, f"ClinVar ({s.submitter[:40]})")
        if self.protein:
            add([a.pmid for a in self.protein.variant_literature], "PubMed variant search")
            for v in self.protein.same_residue_variants:
                add(v["pmids"], f"UniProt {v['id']} {v['change']}")
        if self.panel:
            add(self.panel.all_pmids, "PanelApp review")
        for c in self.validity:
            add(c.pmids, "ClinGen gene validity")
        return out

    def run_all(self, panel_id: int | None = None, **lit) -> "Curation":
        self.step_gene()
        if panel_id is None and self.gene_summary and self.gene_summary.panels:
            panel_id = self.gene_summary.panels[0].panel_id
        if panel_id is not None:
            self.step_panel(panel_id)
        self.step_validity()
        self.step_vcep()
        self.step_genereviews()
        self.step_gnomad()
        self.step_insilico()
        self.step_case_reports()
        self.step_protein()
        self.step_domains()
        self.step_databases()
        self.step_literature(**lit)
        return self
