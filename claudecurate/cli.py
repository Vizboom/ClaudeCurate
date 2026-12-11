"""Command line: run every step without the UI and write a Markdown report.

    claudecurate RYR1 19-38457545-C-T --panel "Muscular dystrophy and myopathy_Paediatric" -o report.md
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import acmg, report, report_docx
from .config import ENABLE_HGMD_MASTERMIND
from .curation import Curation


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="claudecurate", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("gene")
    ap.add_argument("variant", help="19-38457545-C-T, chr19:38457545 C>T or NM_000540.3:c.1840C>T")
    ap.add_argument("--assembly", default="GRCh38", choices=["GRCh38", "GRCh37"])
    ap.add_argument("--panel", help="PanelApp Australia panel name or id (default: list panels and exit)")
    ap.add_argument("--vcep", help="CSpec SVI id to use (e.g. GN012); default picks the best match")
    if ENABLE_HGMD_MASTERMIND:
        ap.add_argument("--hgmd", help="File with pasted HGMD rows (accession, class, PMIDs)")
        ap.add_argument("--mastermind-token", help="Mastermind API token")
        ap.add_argument("--mastermind-file", help="File with a pasted Mastermind export / PMID list")
    ap.add_argument("--claude", action="store_true", help="Add a Claude-written summary (needs Anthropic credentials)")
    ap.add_argument("-o", "--output",
                    help="Report file: .docx for Word (recommended) or .md for Markdown")
    args = ap.parse_args(argv)
    if args.panel and not args.output:
        ap.error("-o/--output is required (e.g. -o report.docx)")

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
        print(f"{cur.gene} is on {len(cur.gene_summary.panels)} PanelApp Australia panels. Choose one with --panel:\n")
        for p in cur.gene_summary.panels:
            print(f"  {p.panel_id:>5}  [{p.confidence:5}] {p.panel_name}  ({p.moi})")
        return 1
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
        cur.vcep = next((v for v in cur.vceps if v.svi_id.upper() == args.vcep.upper()), cur.vcep)
    step("GeneReviews", cur.step_genereviews)
    step("gnomAD", cur.step_gnomad)
    step("VEP in silico", cur.step_insilico)
    step("UniProt / PubMed", cur.step_protein)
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
        print("… Claude summary", file=sys.stderr)
        text = llm.narrative(cur, assessment)
    out = Path(args.output)
    if out.suffix.lower() == ".md":
        out.write_text(report.render(cur, assessment, text))
    else:
        out.write_bytes(report_docx.build(cur, assessment, text))
    print(f"Report written to {out}", file=sys.stderr)
    print(f"\nProvisional: {assessment.classification} ({assessment.points} pts): {assessment.summary_codes}",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
