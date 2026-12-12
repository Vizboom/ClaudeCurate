"""Command line: run every step without the UI and write a Word (or Markdown) report.

    claudecurate -o report.docx

asks for the gene, the variant and the panel, so none of them ends up in your shell history or in the
system's process list. They can also be given as arguments, but then your shell records them:

    claudecurate RYR1 19-38457545-C-T --panel "Malignant Hyperthermia Susceptibility" -o report.docx
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import acmg, report, report_docx
from . import privacy
from .config import ENABLE_HGMD_MASTERMIND
from .curation import Curation


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="claudecurate", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("gene", nargs="?", help="Gene symbol (asked for if left out)")
    ap.add_argument("variant", nargs="?", help="19-38457545-C-T, chr19:38457545 C>T or NM_000540.3:c.1840C>T "
                                                "(asked for if left out)")
    ap.add_argument("--assembly", default="GRCh38", choices=["GRCh38", "GRCh37"])
    ap.add_argument("--panel", help="PanelApp Australia panel name or id (default: choose from a list)")
    ap.add_argument("--vcep", help="CSpec SVI id to use (e.g. GN012); default picks the best match")
    if ENABLE_HGMD_MASTERMIND:
        ap.add_argument("--hgmd", help="File with pasted HGMD rows (accession, class, PMIDs)")
        ap.add_argument("--mastermind-token", help="Mastermind API token")
        ap.add_argument("--mastermind-file", help="File with a pasted Mastermind export / PMID list")
    ap.add_argument("--claude", action="store_true", help="Add a Claude-written summary (needs Anthropic credentials and CLAUDECURATE_ANTHROPIC_ZDR=true)")
    ap.add_argument("-o", "--output",
                    help="Report file: .docx for Word (recommended) or .md for Markdown")
    args = ap.parse_args(argv)
    privacy.silence()
    interactive = sys.stdin.isatty()
    if not args.output and (args.panel or interactive):
        ap.error("-o/--output is required (e.g. -o report.docx)")
    if not args.gene or not args.variant:
        if not interactive:
            ap.error("give the gene and variant, or run in a terminal to be asked for them")
        args.gene = args.gene or input("Gene symbol: ").strip()
        args.variant = args.variant or input("Variant: ").strip()

    cur = Curation(gene=args.gene.upper())
    cur.set_variant(args.variant, args.assembly)
    if not cur.variant:
        print(f"Variant: {cur.errors.get('variant')}", file=sys.stderr)
        return 2
    cur.step_gene()
    if not cur.gene_summary:
        print(f"PanelApp: {cur.errors.get('panelapp')}", file=sys.stderr)
        return 2
    if not args.panel:
        print(f"{cur.gene} is on {len(cur.gene_summary.panels)} PanelApp Australia panels:\n", file=sys.stderr)
        for p in cur.gene_summary.panels:
            print(f"  {p.panel_id:>5}  [{p.confidence:5}] {p.panel_name}  ({p.moi})", file=sys.stderr)
        if not interactive:
            print("\nChoose one with --panel.", file=sys.stderr)
            return 1
        args.panel = input("\nPanel id: ").strip()
    panel = next((p for p in cur.gene_summary.panels
                  if str(p.panel_id) == args.panel or p.panel_name.lower() == args.panel.lower()), None)
    if not panel:
        print(f"No panel '{args.panel}' for {cur.gene}; run without --panel to list them.", file=sys.stderr)
        return 2

    def step(msg, fn, *a, **k):
        print(f"… {msg}", file=sys.stderr)
        fn(*a, **k)

    step("PanelApp reviews", cur.step_panel, panel.panel_id)
    step("ClinGen gene validity", cur.step_validity)
    step("CSpec VCEP", cur.step_vcep)
    if args.vcep:
        match = next((v for v in cur.vceps if v.svi_id.upper() == args.vcep.upper()), None)
        if not match:
            print(f"No VCEP '{args.vcep}' for {cur.gene}: " + ", ".join(v.svi_id for v in cur.vceps), file=sys.stderr)
            return 2
        cur.choose_vcep(match.svi_id)
    elif cur.needs_vcep_choice:
        ranked = cur.vcep_suggestions()
        print(f"\n{len(ranked)} VCEP rule sets cover {cur.gene}; their thresholds differ:", file=sys.stderr)
        for m in ranked:
            star = "*" if m.vcep.svi_id == cur.vcep_suggested else " "
            print(f" {star} {m.vcep.svi_id}  {m.vcep.vcep}  ({m.reason})", file=sys.stderr)
        if interactive:
            ans = input(f"Rule set [{cur.vcep_suggested}]: ").strip().upper() or cur.vcep_suggested
            if ans not in {m.vcep.svi_id for m in ranked}:
                print(f"Unknown rule set '{ans}'.", file=sys.stderr)
                return 2
            cur.choose_vcep(ans)
        else:
            print(f"Using the suggestion {cur.vcep_suggested}; pass --vcep to choose. The report marks it as not "
                  "confirmed.", file=sys.stderr)
    step("GeneReviews", cur.step_genereviews)
    step("gnomAD", cur.step_gnomad)
    step("VEP in silico", cur.step_insilico)
    step("PubMed case reports (only if no ClinGen, VCEP or GeneReviews)", cur.step_case_reports)
    step("UniProt / PubMed", cur.step_protein)
    step("Domains and domain literature", cur.step_domains)
    step("ClinVar / LOVD", cur.step_databases)
    lit = {}
    if ENABLE_HGMD_MASTERMIND:
        lit = dict(hgmd_text=Path(args.hgmd).read_text() if args.hgmd else "",
                   mastermind_token=args.mastermind_token or "",
                   mastermind_text=Path(args.mastermind_file).read_text() if args.mastermind_file else "")
    step("Literature", cur.step_literature, **lit)
    assessment = acmg.assess(cur)
    text = None
    if args.claude:
        from . import llm
        if llm.zdr_confirmed():
            print("… Claude summary", file=sys.stderr)
            text = llm.narrative(cur, assessment)
        else:
            print(llm.ZDR_OFF_MESSAGE, file=sys.stderr)
    out = Path(args.output)
    if out.suffix.lower() == ".md":
        out.write_text(report.render(cur, assessment, text))
    else:
        out.write_bytes(report_docx.build(cur, assessment, text))
    print(f"Report written to {out}", file=sys.stderr)
    print(f"\nCriteria met: {assessment.summary_codes or 'none'}",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
