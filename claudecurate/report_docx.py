"""Render a curation as a Word document, entirely in memory (nothing is written to disk).

``build(cur, assessment, narrative) -> bytes`` returns the .docx file's bytes. Document metadata
(author, last modified by, comments, keywords) is blanked so the file does not identify the user.
"""

from __future__ import annotations

import io
import re
from datetime import date, datetime, timezone

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

from . import cutoffs
from .acmg import Assessment
from .curation import Curation

ACCENT = RGBColor(0x1F, 0x6F, 0x8B)
HEADER_FILL = "DCE9EF"


# ---- low-level helpers ---------------------------------------------------------------------------

def _hyperlink(paragraph, url: str, text: str | None = None):
    part = paragraph.part
    r_id = part.relate_to(url, "http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink",
                          is_external=True)
    link = OxmlElement("w:hyperlink")
    link.set(qn("r:id"), r_id)
    run = OxmlElement("w:r")
    rpr = OxmlElement("w:rPr")
    color = OxmlElement("w:color")
    color.set(qn("w:val"), "1F6F8B")
    u = OxmlElement("w:u")
    u.set(qn("w:val"), "single")
    rpr.append(color)
    rpr.append(u)
    run.append(rpr)
    t = OxmlElement("w:t")
    t.text = text or url
    t.set(qn("xml:space"), "preserve")
    run.append(t)
    link.append(run)
    paragraph._p.append(link)


def _pmid_links(paragraph, pmids, limit: int | None = None):
    pmids = list(pmids)
    shown = pmids[:limit] if limit else pmids
    if not shown:
        paragraph.add_run("none")
        return
    for i, p in enumerate(shown):
        if i:
            paragraph.add_run(", ")
        _hyperlink(paragraph, f"https://pubmed.ncbi.nlm.nih.gov/{p}/", str(p))
    if limit and len(pmids) > limit:
        paragraph.add_run(f" (+{len(pmids) - limit} more)")


def _shade(cell, fill: str):
    tcpr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), fill)
    tcpr.append(shd)


def _table(doc, headers: list[str], rows: list[list], widths_cm: list[float] | None = None, font_pt: float = 8.5):
    t = doc.add_table(rows=1, cols=len(headers))
    t.style = "Table Grid"
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    for i, h in enumerate(headers):
        c = t.rows[0].cells[i]
        c.text = ""
        r = c.paragraphs[0].add_run(h)
        r.bold = True
        r.font.size = Pt(font_pt)
        _shade(c, HEADER_FILL)
    for row in rows:
        cells = t.add_row().cells
        for i, v in enumerate(row):
            p = cells[i].paragraphs[0]
            if isinstance(v, tuple) and v and v[0] == "link":  # ("link", url, text)
                _hyperlink(p, v[1], v[2])
            elif isinstance(v, tuple) and v and v[0] == "pmids":
                _pmid_links(p, v[1])
            else:
                p.add_run("" if v is None else str(v))
            for run in p.runs:
                run.font.size = Pt(font_pt)
            for link in p._p.findall(qn("w:hyperlink")):
                for rpr in link.iter(qn("w:rPr")):
                    sz = OxmlElement("w:sz")
                    sz.set(qn("w:val"), str(int(font_pt * 2)))
                    rpr.append(sz)
    if widths_cm:
        # Word honours fixed widths only with autofit off and the grid columns set as well as each cell.
        t.autofit = False
        tbl_pr = t._tbl.tblPr
        layout = OxmlElement("w:tblLayout")
        layout.set(qn("w:type"), "fixed")
        tbl_pr.append(layout)
        for i, w in enumerate(widths_cm):
            t.columns[i].width = Cm(w)
        for row in t.rows:
            for i, w in enumerate(widths_cm):
                row.cells[i].width = Cm(w)
    doc.add_paragraph()
    return t


def _colour_rows(table, tones: list[str]):
    """Shade the value cell of each body row by what it means against its cut-off (grey rows stay white)."""
    for row, tone in zip(table.rows[1:], tones):
        if tone != cutoffs.NEUTRAL:
            _shade(row.cells[1], cutoffs.HEX[tone])


def _kv(doc, label: str, value: str):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(2)
    p.add_run(f"{label}: ").bold = True
    p.add_run(value or "-")
    return p


def _2dp(x) -> str:
    return "n/a" if x is None else f"{x:.2f}"


def _fmt(x, digits=3) -> str:
    if x is None:
        return "n/a"
    if isinstance(x, float):
        return f"{x:.{digits}g}"
    return str(x)


def _markdown(doc, text: str):
    """Minimal Markdown to Word for the Claude narrative: headings, bullets, tables, bold."""
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].rstrip()
        if line.startswith("|") and i + 1 < len(lines) and re.match(r"^\|\s*:?-", lines[i + 1]):
            header = [c.strip() for c in line.strip("|").split("|")]
            rows = []
            i += 2
            while i < len(lines) and lines[i].startswith("|"):
                rows.append([re.sub(r"\*\*(.+?)\*\*", r"\1", c.strip()) for c in lines[i].strip("|").split("|")])
                i += 1
            _table(doc, header, [r + [""] * (len(header) - len(r)) for r in rows])
            continue
        m = re.match(r"^(#{1,4})\s+(.*)", line)
        if m:
            doc.add_heading(m.group(2), level=min(len(m.group(1)) + 1, 4))
        elif re.match(r"^\s*[-*]\s+", line):
            _inline(doc.add_paragraph(style="List Bullet"), re.sub(r"^\s*[-*]\s+", "", line))
        elif re.match(r"^\s*\d+\.\s+", line):
            _inline(doc.add_paragraph(style="List Number"), re.sub(r"^\s*\d+\.\s+", "", line))
        elif line.startswith(">"):
            p = doc.add_paragraph(style="Intense Quote")
            _inline(p, line.lstrip("> "))
        elif line.strip():
            _inline(doc.add_paragraph(), line)
        i += 1


def _inline(p, text: str):
    for part in re.split(r"(\*\*.+?\*\*)", text):
        if part.startswith("**") and part.endswith("**"):
            p.add_run(part[2:-2]).bold = True
        elif part:
            p.add_run(part.replace("`", ""))


# ---- document ------------------------------------------------------------------------------------

def build(cur: Curation, a: Assessment | None = None, narrative: str | None = None) -> bytes:
    doc = Document()
    _scrub_metadata(doc)
    sec = doc.sections[0]
    sec.left_margin = sec.right_margin = Cm(1.8)
    sec.top_margin = sec.bottom_margin = Cm(1.6)
    doc.styles["Normal"].font.name = "Calibri"
    doc.styles["Normal"].font.size = Pt(10)

    v, ann = cur.variant, cur.annotation
    title = doc.add_heading(f"Variant curation: {cur.gene}", level=0)
    title.alignment = WD_ALIGN_PARAGRAPH.LEFT
    sub = doc.add_paragraph()
    ts = cur.transcript_summary()
    if ts:
        sub.add_run(ts.line).bold = True
        sub.add_run(f"  ({ts.basis})")
    if ann:
        sub.add_run(f"\n{', '.join(ann.consequences)}")
    if v:
        sub.add_run(f"\n{v.label}" + (f" (lifted from {v.lifted_from})" if v.lifted_from else ""))
    note = doc.add_paragraph()
    r = note.add_run(f"Generated {date.today().isoformat()} by ClaudeCurate. Decision support only: every suggested "
                     "criterion must be confirmed by a qualified curator.")
    r.italic = True
    r.font.size = Pt(8.5)
    if cur.errors:
        p = doc.add_paragraph()
        p.add_run("Sources that could not be reached: ").bold = True
        p.add_run("; ".join(f"{k}: {e}" for k, e in cur.errors.items()))
    for k, n in getattr(cur, "notes", {}).items():
        doc.add_paragraph(f"Backup source used for {k}: {n}").runs[0].italic = True

    # Summary box first: what most readers want
    if a:
        doc.add_heading("Summary", level=1)
        if ts:
            _kv(doc, "Variant", f"{ts.line} ({ts.basis})")
        _kv(doc, "Criteria applied", a.summary_codes)
        review = [c.label for c in a.criteria if c.status == "consider"]
        _kv(doc, "For curator review", ", ".join(review) or "none")
        if cur.panel:
            _kv(doc, "Context", f"{cur.panel.entry.panel_name} (PanelApp Australia), {cur.panel.entry.moi}")
        _kv(doc, "Rule set", f"{a.vcep.svi_id} {a.vcep.vcep}" if a.vcep else "ClinGen SVI general recommendations")
        for n in a.notes:
            if n.startswith("WARNING"):
                p = doc.add_paragraph()
                run = p.add_run(n)
                run.font.color.rgb = RGBColor(0xA0, 0x3A, 0x00)

    _gene(doc, cur)
    _panel(doc, cur)
    _validity(doc, cur)
    _vcep(doc, cur)
    _genereviews(doc, cur)
    _gnomad(doc, cur)
    _insilico(doc, cur)
    _protein(doc, cur)
    _domains(doc, cur)
    _databases(doc, cur)
    _literature(doc, cur)
    if a:
        _criteria(doc, a)
    if narrative:
        doc.add_heading("Claude's curation summary", level=1)
        from .llm import retention_note
        doc.add_paragraph(retention_note()).runs[0].italic = True
        _markdown(doc, narrative)

    buf = io.BytesIO()
    doc.save(buf)
    return buf.getvalue()


def _scrub_metadata(doc):
    cp = doc.core_properties
    cp.author = ""
    cp.last_modified_by = ""
    cp.comments = ""
    cp.keywords = ""
    cp.subject = ""
    cp.title = "Variant curation report"
    cp.category = ""
    cp.revision = 1
    now = datetime.now(timezone.utc).replace(microsecond=0, tzinfo=None)
    cp.created = now
    cp.modified = now
    cp.last_printed = now


def _gene(doc, cur):
    doc.add_heading("1. Gene summary and panels", level=1)
    g = cur.gene_summary
    if not g:
        doc.add_paragraph("PanelApp Australia could not be reached.")
        return
    p = doc.add_paragraph()
    p.add_run(f"{g.symbol}").bold = True
    p.add_run(f", {g.name}. {g.hgnc_id}; OMIM {', '.join(g.omim) or 'n/a'}; GRCh38 {g.location_grch38}; "
              f"aliases {', '.join(g.aliases) or 'none'}. ")
    _hyperlink(p, g.url, "PanelApp Australia")
    rows = []
    for e in g.panels:
        sel = " (selected)" if cur.panel and cur.panel.entry.panel_id == e.panel_id else ""
        rows.append([("link", e.url, e.panel_name + sel), e.confidence, e.moi, "; ".join(e.phenotypes)])
    _table(doc, ["Panel", "Rating", "Mode of inheritance", "Phenotypes"], rows, [5, 1.6, 4.5, 6.3])


def _panel(doc, cur):
    doc.add_heading("2. Inheritance and phenotypes in the selected context", level=1)
    if not cur.panel:
        doc.add_paragraph("No panel selected.")
        return
    e = cur.panel.entry
    p = doc.add_paragraph()
    _hyperlink(p, e.url, e.panel_name)
    p.add_run(f" v{e.version}, rated {e.confidence}")
    _kv(doc, "Mode of inheritance", e.moi)
    _kv(doc, "Mode of pathogenicity", e.mode_of_pathogenicity or "not stated")
    _kv(doc, "Phenotypes", "; ".join(e.phenotypes) or "none listed")
    _kv(doc, "Sources", ", ".join(e.evidence))
    doc.add_heading("Reviews", level=2)
    for r in cur.panel.reviews:
        p = doc.add_paragraph(style="List Bullet")
        p.add_run(r.reviewer).bold = True
        p.add_run(f", {r.rating} ({r.created})" + (f". MOI: {r.moi}" if r.moi else ""))
        for text, created in r.comments:
            q = doc.add_paragraph(style="List Bullet 2")
            q.add_run(text)
            q.add_run(f" ({created})").italic = True
        if r.phenotypes:
            doc.add_paragraph("Phenotypes: " + "; ".join(r.phenotypes), style="List Bullet 2")
        if r.publications:
            _pmid_links(doc.add_paragraph("PMIDs: ", style="List Bullet 2"), r.publications)
    p = doc.add_paragraph()
    p.add_run("All PMIDs for this panel entry: ").bold = True
    _pmid_links(p, cur.panel.all_pmids)


def _validity(doc, cur):
    doc.add_heading("3. ClinGen gene-disease validity", level=1)
    if not cur.validity:
        doc.add_paragraph("No ClinGen gene-disease validity curation found.")
        return
    for c in cur.validity:
        doc.add_heading(f"{c.disease}: {c.classification} ({c.moi})", level=2)
        p = doc.add_paragraph(f"{c.mondo}; {c.expert_panel}; {c.sop}; {c.released}. ")
        if c.report_url:
            _hyperlink(p, c.report_url, "Report")
        if c.summary:
            doc.add_paragraph(c.summary, style="Quote")
        _pmid_links(doc.add_paragraph("PMIDs: "), c.pmids)


def _vcep(doc, cur):
    doc.add_heading("4. Variant Curation Expert Panel (CSpec)", level=1)
    if not cur.vceps:
        doc.add_paragraph("No VCEP specification is registered for this gene; ClinGen SVI recommendations used.")
        return
    for s in cur.vceps:
        p = doc.add_paragraph(style="List Bullet")
        _hyperlink(p, s.url, s.svi_id)
        mois = "; ".join(f"{n} {'/'.join(d['moi'])}" for n, d in zip(cur.vcep_disease_names(s), s.diseases))
        p.add_run(f" {s.vcep} v{s.version} ({s.status}); {mois}")
        if cur.vcep is s:
            p.add_run(" (used for criteria)").bold = True
    if cur.vcep:
        th = cur.vcep.frequency_thresholds()
        if th:
            _kv(doc, "Frequency thresholds read from the specification", ", ".join(f"{k} {x:g}" for k, x in th.items()))


def _genereviews(doc, cur):
    doc.add_heading("5. GeneReviews", level=1)
    if not cur.gene_reviews:
        doc.add_paragraph("No GeneReviews chapter found.")
    for r in cur.gene_reviews:
        p = doc.add_paragraph(style="List Bullet")
        _hyperlink(p, r.url, r.title)
        p.add_run(f" ({r.year}). PMID:{r.pmid}" + (". Gene listed in chapter." if r.primary else ""))
    cr = cur.case_reports
    if cr:
        doc.add_heading("PubMed case reports", level=2)
        p = doc.add_paragraph()
        p.add_run(cur.case_reports_reason + " ").italic = True
        _hyperlink(p, cr.url, "PubMed search")
        for line in cr.summary():
            doc.add_paragraph(line, style="List Bullet")
        if cr.patient_reports:
            _table(doc, ["PMID", "Year", "Title", "Context", "Names variant", "Mentions"],
                   [[("link", r.url, r.article.pmid), r.article.year, r.article.title,
                     "yes" if r.matches_context else "", "yes" if r.names_variant else "", ", ".join(r.patterns)]
                    for r in cr.patient_reports], [1.8, 1.1, 8.0, 1.4, 1.6, 3.6], font_pt=7.5)
        if cr.other:
            doc.add_paragraph("Other matches not counted (check for patients the filter missed): "
                              + ", ".join(f"PMID:{r.article.pmid}" for r in cr.other)).runs[0].font.size = Pt(8)


def _gnomad(doc, cur):
    doc.add_heading("6. Population data (gnomAD v4)", level=1)
    gn = cur.gnomad
    if not gn:
        doc.add_paragraph("gnomAD could not be queried.")
        return
    p = doc.add_paragraph()
    _hyperlink(p, gn.url, f"gnomAD region {gn.region} (±25 bp)")
    p.add_run(" · ")
    _hyperlink(p, gn.variant_url, "variant page")
    if gn.caid:
        p.add_run(f" (ClinGen allele {gn.caid})")
    if gn.found:
        rows = []
        for label, f in (("Exomes", gn.exome), ("Genomes", gn.genome), ("Joint", gn.joint)):
            if f:
                fg, fgg = f.grpmax_af
                rows.append([label, f.ac, f"{f.an:,}", cutoffs.decimal(f.af), f.homozygotes,
                             f"{cutoffs.decimal(fg)} {fgg}" if fgg else "-",
                             f"{cutoffs.decimal(f.faf95_grpmax)} {f.faf95_grpmax_group or ''}" if f.faf95_grpmax else "-",
                             ", ".join(f.filters) or "PASS"])
        _table(doc, ["Dataset", "AC", "AN", "AF", "Homozygotes", "Groupmax AF", "Groupmax FAF95", "Filters"], rows)
        _kv(doc, "QC flags", ", ".join(gn.qc_flags) or "none")
    else:
        doc.add_paragraph("Absent from gnomAD v4 exomes and genomes.")
    c = gn.constraint
    if c:
        cut = cutoffs.for_vcep(cur.vcep)
        doc.add_paragraph().add_run("Gene constraint").bold = True
        tones = [cut.tone(c.get("pli"), cut.pli), (cutoffs.NEUTRAL, ""), cut.tone(c.get("mis_z"), cut.mis_z),
                 (cutoffs.NEUTRAL, f"upper {_2dp(c.get('oe_mis_upper'))}")]
        t = _table(doc, ["Metric", "Value", "Cut-off"], [
            ["pLI", _2dp(c.get("pli")), tones[0][1]], ["LOEUF", _2dp(c.get("oe_lof_upper")), ""],
            ["Missense Z", _2dp(c.get("mis_z")), tones[2][1]], ["Missense o/e", _2dp(c.get("oe_mis")), tones[3][1]],
        ], [3.5, 2.5, 11.5])
        _colour_rows(t, [x[0] for x in tones])


def _insilico(doc, cur):
    doc.add_heading("7. Consequence and in-silico predictions", level=1)
    ann = cur.annotation
    if not ann:
        doc.add_paragraph("Ensembl VEP could not be queried.")
        return
    doc.add_paragraph(f"{ann.transcript}{' (MANE Select)' if ann.mane else ''}: {ann.hgvsc} {ann.hgvsp}; "
                      f"{', '.join(ann.consequences)}; exon {ann.exon or '-'}, intron {ann.intron or '-'}")
    cut = cutoffs.for_vcep(cur.vcep)
    rt, st_ = cut.revel_tone(ann.revel), cut.spliceai_tone(ann.spliceai_max)
    at, ct = cut.alphamissense_tone(ann.alphamissense), cut.cadd_tone(ann.cadd_phred)
    am_class = f" ({ann.alphamissense_class})" if ann.alphamissense_class else ""
    t = _table(doc, ["Predictor", "Score", "Cut-off / note"], [
        ["REVEL", _fmt(ann.revel), rt[1]],
        ["AlphaMissense", _fmt(ann.alphamissense), at[1] + am_class],
        ["SpliceAI (max Δ)", _fmt(ann.spliceai_max), f"{st_[1]}. {ann.spliceai_summary}"],
        ["CADD phred", _fmt(ann.cadd_phred), ct[1]],
        ["BayesDel addAF", _fmt(ann.bayesdel), ""],
    ], [3.5, 2.5, 11.5])
    _colour_rows(t, [rt[0], at[0], st_[0], ct[0], cutoffs.NEUTRAL])
    doc.add_paragraph("Shading: red meets a pathogenic cut-off, green a benign one, amber a caution. Cut-offs are "
                      "ClinGen's Supporting-level calibrations (REVEL and CADD: Pejaver 2022; AlphaMissense: "
                      "Bergquist 2025; SpliceAI: Walker 2023) unless the VCEP gives its own. PP3/BP4 is never "
                      "weighted above Supporting.").runs[0].italic = True


def _protein(doc, cur):
    doc.add_heading("8. Protein function and domains", level=1)
    p = cur.protein
    if not p:
        doc.add_paragraph("UniProt could not be queried.")
        return
    para = doc.add_paragraph()
    _hyperlink(para, p.url, f"UniProt {p.accession}")
    para.add_run(f" ({p.length} aa) · ")
    _hyperlink(para, p.decipher_url, "DECIPHER protein view")
    doc.add_paragraph(p.residue_check).runs[0].italic = True
    _kv(doc, "Function", p.function)
    if p.features_at_position:
        _kv(doc, "Features at this residue", "; ".join(
            f"{f['type']} {f['description']} ({f['start']}-{f['end']})" for f in p.features_at_position))
    for x in p.same_residue_variants:
        q = doc.add_paragraph(style="List Bullet")
        q.add_run(f"{x['change']} ({x['id']}): ").bold = True
        q.add_run(x["description"] + ". ")
        _pmid_links(q, x["pmids"])
    _kv(doc, "Disease variants within ±10 residues (UniProt)", str(p.nearby_disease_variants))
    if p.domain_literature:
        doc.add_heading("Domain and function literature", level=2)
        for art in p.domain_literature:
            q = doc.add_paragraph(style="List Bullet")
            _hyperlink(q, art.url, art.citation)


def _domains(doc, cur):
    dm = cur.domains
    doc.add_heading("Domains", level=2)
    if not dm:
        doc.add_paragraph("The domain analysis could not be run" + (f" ({cur.errors['domains']})" if cur.errors.get("domains") else "") + ".")
        return
    if dm.domains:
        try:
            from . import domain_plot
            doc.add_picture(io.BytesIO(domain_plot.render(dm, cur.gene, domain_plot.variant_label(cur.annotation))),
                            width=Cm(16.5))
            doc.add_paragraph("Coloured boxes are Pfam/UniProt domains; the outlined box is the variant's domain. "
                              "Ticks show ClinVar missense variants: P/LP above the protein, B/LB below. The "
                              "bottom track shows where a premature stop is predicted to escape nonsense-mediated "
                              "decay (solid: last exon or last 50 nt of the penultimate exon; hatched: first 150 "
                              "coding nt, possible escape by re-initiation), from the MANE transcript's exons; "
                              "▼ marks a frameshift's new stop codon.").runs[0].italic = True
        except Exception as e:  # the picture is optional
            doc.add_paragraph(f"The domain graph could not be drawn ({type(e).__name__}).")
    for line in dm.summary():
        doc.add_paragraph(line, style="List Bullet")
    for n in dm.notes:
        doc.add_paragraph(n).runs[0].italic = True
    rows = []
    for d in dm.domains:
        rows.append([("link", d.url, d.label) if d.url else d.label, d.source, d.span, len(d.plp), len(d.blb),
                     f"{d.enrichment:.1f}×" if d.enrichment is not None else "-",
                     "too general" if d.too_general else ("-" if d.pubmed_count is None else d.pubmed_count),
                     "◀ variant" if d.contains_variant else ""])
    table = _table(doc, ["Domain", "Source", "Residues", "ClinVar P/LP", "ClinVar B/LB", "P/LP enrichment",
                         "PubMed", ""], rows, [5.0, 1.5, 2.0, 1.5, 1.5, 1.6, 1.6, 1.6], font_pt=8)
    for d, row in zip(dm.domains, table.rows[1:]):
        if d.contains_variant:
            for cell in row.cells:
                _shade(cell, "FCE8D5")
    m = dm.missense
    if m:
        doc.add_paragraph(
            f"ClinVar missense variants classified P/LP or B/LB, positioned on {m.transcript or 'the curation transcript'}. "
            "Enrichment is P/LP per residue in the domain divided by P/LP per residue across the protein. "
            "VCEP PM1 rules take precedence over these counts.").runs[0].italic = True
    target = dm.focus or ([dm.nearest] if dm.nearest else [])
    if not target:
        return
    doc.add_heading(("Literature on the variant's domain: " if dm.focus else "Literature on the nearest domain: ")
                    + " + ".join(d.label for d in target), level=3)
    for d in target:
        if d.plp or d.blb:
            _kv(doc, f"{d.label} ClinVar P/LP", ", ".join(d.plp) or "none")
            _kv(doc, f"{d.label} ClinVar B/LB", ", ".join(d.blb) or "none")
    if dm.focus_queries:
        para = doc.add_paragraph()
        para.add_run("Found in PubMed: ").bold = True
        from urllib.parse import quote
        for i, (label, q, n) in enumerate(dm.focus_queries):
            if i:
                para.add_run("; ")
            _hyperlink(para, f"https://pubmed.ncbi.nlm.nih.gov/?term={quote(q)}", f"{n} by {label}")
    if dm.category_counts:
        _kv(doc, "What the papers cover", " · ".join(f"{k} {v}" for k, v in dm.category_counts.items()))
    if dm.literature_residues:
        _kv(doc, "Residues in this domain reported in these papers", ", ".join(
            sorted(dm.literature_residues, key=lambda r: int(re.sub(r"\D", "", r) or 0))))
    _table(doc, ["Paper", "Covers", "Residues", "Key sentence"],
           [[("link", x.article.url, ("★ " if x.names_variant else "") + x.article.citation), ", ".join(x.categories),
             ", ".join(x.residues), x.key_sentence] for x in dm.focus_papers],
           [5.2, 2.6, 2.0, 6.8], font_pt=7.5)
    doc.add_paragraph("★ names this variant.").runs[0].italic = True


def _databases(doc, cur):
    doc.add_heading("9. Variant databases", level=1)
    doc.add_heading("ClinVar", level=2)
    if not cur.clinvar:
        doc.add_paragraph("Not in ClinVar.")
    for r in cur.clinvar:
        p = doc.add_paragraph()
        _hyperlink(p, r.url, f"VCV {r.variation_id}")
        p.add_run(f": {r.aggregate} ({r.review_status}). ").bold = True
        p.add_run("Submissions: " + ", ".join(f"{k} {n}" for k, n in r.by_classification.most_common()))
        _table(doc, ["Submitter", "Classification", "Review status", "Last evaluated", "Condition", "Affected",
                     "Codes mentioned", "PMIDs"],
               [[s.submitter, s.classification, s.review_status, s.last_evaluated or s.submitted, s.condition,
                 s.affected_status, ", ".join(s.criteria), ("pmids", s.pmids)] for s in r.submissions],
               [3.2, 2, 2.4, 1.8, 2.8, 1.3, 2, 2], font_pt=7.5)
    if cur.codon:
        _kv(doc, "Other ClinVar variants at the same residue",
            "; ".join(f"{c.protein_change} {c.classification} ({c.review_status})" for c in cur.codon))
    doc.add_heading("LOVD (Global Variome shared)", level=2)
    if cur.lovd:
        _table(doc, ["LOVD ID", "DNA", "Protein", "Reported", "Concluded", "Owner", "Created"],
               [[("link", e.url, e.lovd_id), e.dna, e.protein, e.effect_reported, e.effect_concluded, e.owner,
                 e.created] for e in cur.lovd], font_pt=7.5)
    else:
        doc.add_paragraph("No LOVD entries.")


def _literature(doc, cur):
    doc.add_heading("10. Literature", level=1)
    for h in cur.hgmd:  # only populated when the HGMD/Mastermind feature is enabled
        p = doc.add_paragraph(f"HGMD {h.accession} {h.hgmd_class} {h.phenotype} ", style="List Bullet")
        _pmid_links(p, h.pmids)
    named = [i for i in cur.literature if i.mentions_variant]
    doc.add_paragraph(f"{len(cur.literature)} articles collected from all steps; {len(named)} name this variant in "
                      "the title or abstract (listed below).")
    if named:
        _table(doc, ["PMID", "Year", "Title", "Categories", "Informs", "Found via"],
               [[("link", i.article.url, i.article.pmid), i.article.year, i.article.title, ", ".join(i.categories),
                 ", ".join(i.informs), "; ".join(i.sources)[:160]] for i in named],
               [1.6, 1.1, 6, 3.2, 2.6, 3], font_pt=7.5)


def _criteria(doc, a: Assessment):
    doc.add_heading("11. Suggested ACMG/AMP criteria", level=1)
    for n in a.notes:
        doc.add_paragraph(n, style="List Bullet")
    for status, title in (("met", "Applied"), ("consider", "For curator review"),
                          ("not met", "Not met"), ("not applicable", "Not applicable")):
        group = [c for c in a.criteria if c.status == status]
        if not group:
            continue
        doc.add_heading(title, level=2)
        rows = []
        for c in group:
            rows.append([("⚠ " if c.warning else "") + c.label,
                         (f"WARNING: {c.warning}\n" if c.warning else "") + c.reasoning, ", ".join(c.refs)])
        t = _table(doc, ["Criterion", "Reasoning", "References"], rows, [2.6, 10.4, 4.5], font_pt=8)
        for c, row in zip(group, t.rows[1:]):
            if c.warning:
                for cell in row.cells:
                    _shade(cell, cutoffs.HEX[cutoffs.CAUTION])
