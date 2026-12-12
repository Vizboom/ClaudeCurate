"""ClaudeCurate: step-by-step variant curation UI.  Run with:  streamlit run app.py

Privacy: the curation lives only in this browser session's memory. Nothing about the gene, variant or
panel choice is written to disk or logged; the Word report is built in memory, and the session is wiped
as soon as the report is downloaded (or with "Clear curation").
"""

from __future__ import annotations

import gc
import os
import re
from urllib.parse import quote

from claudecurate import privacy

privacy.silence()  # before anything else: no log line or traceback may carry the variant

import streamlit as st  # noqa: E402

from claudecurate import acmg, cutoffs, domain_plot, report_docx
from claudecurate.auth import require_invited_user  # noqa: E402
from claudecurate.config import ENABLE_HGMD_MASTERMIND
from claudecurate.curation import Curation
from claudecurate.link import LINK_JS, link_fragment, read_link
from claudecurate.curation import _predicted as predicted_p
from claudecurate.sources.literature import HGMD_CLASSES


link_reader = st.components.v2.component("claudecurate_link", js=LINK_JS)


@st.cache_data(ttl=300, show_spinner="Checking the data sources…")
def source_status():
    """One small request per data source, shared by all users and refreshed every five minutes."""
    from claudecurate.status import check_all
    return check_all()


README_SKIP = ("Running it", "Invite-only access", "Tests")  # set-up notes for whoever hosts the app


@st.cache_resource
def readme_for_users() -> str:
    """README.md without the hosting sections, for the start screen."""
    from pathlib import Path
    try:
        text = (Path(__file__).resolve().parent / "README.md").read_text()
    except OSError:
        return "### Enter a gene and variant to begin"
    parts = re.split(r"(?m)^(?=## )", text)
    keep = [p for p in parts if not any(p.startswith(f"## {h}") for h in README_SKIP)]
    text = re.sub(r"(?m)^## ", "#### ", "".join(keep))
    return text.replace("# ClaudeCurate", "### About ClaudeCurate", 1)


@st.cache_resource
def build_id() -> str:
    """The commit this copy of the app runs, read from .git, so a stale deployment is easy to spot."""
    from pathlib import Path
    git = Path(__file__).resolve().parent / ".git"
    try:
        head = (git / "HEAD").read_text().strip()
        if head.startswith("ref: "):
            ref = head[5:]
            f = git / ref
            if f.exists():
                return f.read_text().strip()[:7]
            for line in (git / "packed-refs").read_text().splitlines():
                if line.endswith(" " + ref):
                    return line[:7]
            return "unknown"
        return head[:7]
    except OSError:
        return "unknown"

st.set_page_config(page_title="ClaudeCurate", page_icon="🧬", layout="wide", initial_sidebar_state="expanded")

user_email = require_invited_user()  # stops here unless the visitor is signed in and on the invite list

try:  # a shared NCBI key raises the rate limit for everyone (NCBI limits by IP, and hosts share IPs)
    if not os.environ.get("NCBI_API_KEY") and st.secrets.get("ncbi", {}).get("api_key"):
        os.environ["NCBI_API_KEY"] = st.secrets["ncbi"]["api_key"]
except Exception:
    pass

RATING_ICON = {"Green": "🟢", "Amber": "🟠", "Red": "🔴"}
STATUS_ICON = {"met": "✅", "consider": "🔎", "not met": "▫️", "not applicable": "–"}
CURATION_KEYS = ("cur", "panel_done", "lit_done", "narrative")


def pm_links(pmids) -> str:
    return ", ".join(f"[{p}](https://pubmed.ncbi.nlm.nih.gov/{p}/)" for p in pmids) or "none"


STEP_NAMES = {"insilico": "Ensembl VEP", "clinvar": "ClinVar", "clinvar_codon": "ClinVar same-codon search",
              "lovd": "LOVD", "gnomad": "gnomAD", "domains": "Domain analysis", "domains_clinvar": "ClinVar domain map",
              "case_reports": "PubMed case reports", "nmd": "NMD-escape regions (Ensembl)"}


def show_error(cur: Curation, *steps: str) -> None:
    for s in steps:
        if s in cur.errors:
            st.error(f"{STEP_NAMES.get(s, s)}: {cur.errors[s]}")
        if s in getattr(cur, "notes", {}):
            st.warning(f"{STEP_NAMES.get(s, s)}: {cur.notes[s]}")


def wipe_curation() -> None:
    """Drop every trace of the current curation from this session, including the input widgets."""
    for k in CURATION_KEYS:
        st.session_state.pop(k, None)
    for k in [k for k in st.session_state if str(k).startswith("w_")]:
        del st.session_state[k]
    st.session_state.form_nonce = st.session_state.get("form_nonce", 0) + 1  # fresh, empty input widgets
    st.session_state.wiped = True
    gc.collect()


nonce = st.session_state.setdefault("form_nonce", 0)

# ---- link-in: start a curation from a URL, e.g. a HYPERLINK in a spreadsheet ----------------------
# https://…/#gene=RYR1&variant=19-38457545-C-T[&assembly=GRCh37]. The part after "#" never leaves the
# browser in an HTTP request, so no server, proxy or access log sees it; a few lines of JavaScript read
# it, wipe it from the address bar and hand it to this script over the app's websocket.
if st.query_params:
    # "?gene=…" links put the variant in the request line, which hosting proxies can log. Refuse them.
    had_variant = read_link(st.query_params) is not None
    st.query_params.clear()
    if had_variant:
        st.warning("This link puts the variant after “?”, where web servers can log it, so it was ignored. "
                   "Use “#” instead, e.g. …streamlit.app/#gene=RYR1&variant=19-38457545-C-T.")
link_raw = link_reader(key="link_reader", on_link_change=lambda: None)
link = read_link(link_fragment(getattr(link_raw, "link", None)))
if link:
    wipe_curation()
    nonce = st.session_state.form_nonce
    st.session_state[f"w_gene_{nonce}"], st.session_state[f"w_var_{nonce}"], st.session_state[f"w_asm_{nonce}"] = link
    st.session_state.link_start = True

# ---- sidebar: input ------------------------------------------------------------------------------
with st.sidebar:
    st.title("🧬 ClaudeCurate")
    st.caption("ACMG/AMP variant curation from a gene and a genomic coordinate.")
    with st.form(f"input_{nonce}"):
        gene = st.text_input("Gene symbol", placeholder="e.g. RYR1", key=f"w_gene_{nonce}",
                             autocomplete="off").strip().upper()
        variant = st.text_input(
            "Variant", placeholder="e.g. 19-38457545-C-T", key=f"w_var_{nonce}", autocomplete="off",
            help="Any of: 19-38457545-C-T · chr19:38457545 C>T · NM_000540.3:c.1840C>T · "
                 "NM_000540.3(RYR1):c.1840C>T (p.Arg614Cys) · c.1840C>T · p.Arg614Cys · R614C · rs118192172. "
                 "Coordinates are checked against the reference genome.")
        assembly = st.radio("Coordinates", ["GRCh38", "GRCh37"], horizontal=True, key=f"w_asm_{nonce}",
                            help="Only matters for chromosome-position input; HGVS and rsIDs are resolved directly.")
        start = st.form_submit_button("Start curation", type="primary", use_container_width=True)
    start = start or st.session_state.pop("link_start", False)
    if st.session_state.get("cur"):
        st.button("Clear curation", on_click=wipe_curation, use_container_width=True,
                  help="Erase this curation from the session without downloading the report")
    st.caption("Nothing about your queries is stored or logged. Each curation is held only in this "
               "session's memory and is erased when you download the report, press Clear, or close the tab.")
    st.markdown("**Data sources**")
    for c in source_status():
        icon = "✅" if c.ok and c.detail == "up" else ("🟡" if c.ok else "❌")
        st.markdown(f"<div style='font-size:0.85rem;line-height:1.5'>{icon} {c.service} "
                    f"<span style='color:#6b6b6b'>· {c.detail}, {c.seconds}s</span></div>", unsafe_allow_html=True)
    b1, b2 = st.columns(2)
    if b1.button("Refresh status", use_container_width=True):
        source_status.clear()
        st.rerun()
    if b2.button("Full test", use_container_width=True,
                 help="Runs the real lookups with a fixed public variant (CFTR p.Phe508del), never yours. Slower."):
        from claudecurate.diagnostics import run_checks
        with st.spinner("Testing each data source…"):
            st.session_state.checks = run_checks()
    for c in st.session_state.get("checks", []):
        st.markdown(f"{'✅' if c.ok else '❌'} **{c.service}** · {c.seconds}s  \n{c.detail}")
    if user_email:
        st.caption(f"Signed in as {user_email}")
        st.button("Sign out", on_click=st.logout)
    st.caption(f"Build {build_id()}")

if start:
    if not gene or not variant:
        st.sidebar.error("Enter a gene and a variant.")
    else:
        wipe_curation()  # never mix two curations
        st.session_state.wiped = False
        cur = Curation(gene=gene)
        with st.spinner("Reading the variant…"):
            cur.set_variant(variant, assembly)
        if not cur.variant:
            # Without a variant, gnomAD, the in-silico tools and ClinVar would all come back empty.
            st.sidebar.error(cur.errors.get("variant", "The variant could not be read."))
            del cur
        else:
            with st.spinner("Reading PanelApp Australia…"):
                cur.step_gene()
            st.session_state.cur = cur

cur: Curation | None = st.session_state.get("cur")
if not cur:
    if st.session_state.get("wiped"):
        st.success("The curation has been erased from this session.")
    # Start screen: the input panel takes the left half, the README the right half.
    st.markdown("<style>section[data-testid='stSidebar']{width:50vw !important;min-width:50vw !important;"
                "max-width:50vw !important}</style>", unsafe_allow_html=True)
    st.markdown(readme_for_users())
    st.stop()

if cur.variant:
    lift = f" · lifted from {cur.variant.lifted_from}" if cur.variant.lifted_from else ""
    st.markdown(f"## {cur.gene} · {cur.variant.label}{lift}")
ts_slot = st.container()  # filled once the evidence (VEP, ClinVar) is in, so it sits under the title
show_error(cur, "variant", "panelapp")
if not cur.gene_summary:
    st.stop()

# ---- 1. gene summary and panel choice ----------------------------------------------------------
g = cur.gene_summary
st.header("1 · Gene summary and context")
c1, c2 = st.columns([2, 3])
with c1:
    st.markdown(f"**{g.symbol}**, {g.name}  \n{g.hgnc_id} · OMIM "
                + ", ".join(f"[{o}](https://omim.org/entry/{o})" for o in g.omim)
                + f"  \nGRCh38 {g.location_grch38} · {g.ensembl_id}  \nAliases: {', '.join(g.aliases) or 'none'}  \n"
                f"[PanelApp Australia]({g.url})")
with c2:
    st.dataframe(
        [{"Panel": p.panel_name, "Rating": f"{RATING_ICON.get(p.confidence, '')} {p.confidence}",
          "Mode of inheritance": p.moi, "Phenotypes": "; ".join(p.phenotypes)} for p in g.panels],
        hide_index=True, use_container_width=True, height=min(38 * len(g.panels) + 40, 360),
    )

labels = {p.panel_id: f"{RATING_ICON.get(p.confidence, '')} {p.panel_name}  ·  {p.moi}" for p in g.panels}
with st.form("panel"):
    pid = st.selectbox("Which context do you want to curate this variant in?", list(labels),
                       format_func=labels.get,
                       index=list(labels).index(cur.panel.entry.panel_id) if cur.panel else 0)
    go = st.form_submit_button("Use this panel and gather evidence", type="primary")

if go:
    steps = [
        ("PanelApp reviews", lambda: cur.step_panel(pid)),
        ("ClinGen gene-disease validity", cur.step_validity),
        ("CSpec VCEP registry", lambda: (setattr(cur, "vcep", None), cur.step_vcep())),
        ("GeneReviews", cur.step_genereviews),
        ("gnomAD", cur.step_gnomad),
        ("Ensembl VEP: REVEL, AlphaMissense, SpliceAI", cur.step_insilico),
        ("PubMed case reports (only if no ClinGen, VCEP or GeneReviews)", cur.step_case_reports),
        ("UniProt and PubMed", cur.step_protein),
        ("Domains: InterPro/Pfam, ClinVar density and domain literature", cur.step_domains),
        ("ClinVar and LOVD", cur.step_databases),
    ]
    with st.status("Gathering evidence…", expanded=True) as status:
        for label, fn in steps:
            st.write(f"{label}…")
            fn()
        cur.step_literature()  # categorise what we have so far; re-run after HGMD/Mastermind input
        status.update(label="Evidence gathered", state="complete", expanded=False)
    st.session_state.panel_done = True

if not st.session_state.get("panel_done"):
    st.stop()

ts = cur.transcript_summary()
if ts:
    with ts_slot:
        st.markdown(f"### {ts.transcript}:{ts.hgvsc} {ts.hgvsp}")
        st.caption(ts.basis + ("" if ts.basis == "MANE Select" else
                               ". Check the transcript against the VCEP or the lab's reference before reporting."))

# ---- 2. panel context ----------------------------------------------------------------------------
st.header("2 · Inheritance and phenotypes in this context")
show_error(cur, "panel")
if cur.panel:
    e = cur.panel.entry
    st.markdown(f"**[{e.panel_name}]({e.url})** v{e.version} · rated {RATING_ICON.get(e.confidence, '')} "
                f"**{e.confidence}**")
    m1, m2 = st.columns(2)
    m1.markdown(f"**Mode of inheritance**  \n{e.moi}  \n\n**Mode of pathogenicity**  \n"
                f"{e.mode_of_pathogenicity or 'not stated'}")
    m2.markdown("**Phenotypes**  \n" + ("\n".join(f"- {p}" for p in e.phenotypes) or "none listed"))
    st.markdown(f"**Sources:** {', '.join(e.evidence)}")
    st.subheader(f"Reviews ({len(cur.panel.reviews)})")
    for r in cur.panel.reviews:
        with st.expander(f"{r.reviewer} · {r.rating} · {r.created}", expanded=len(cur.panel.reviews) <= 3):
            for text, created in r.comments:
                st.markdown(f"> {text}  \n*{created}*")
            if r.moi:
                st.markdown(f"**MOI:** {r.moi}")
            if r.phenotypes:
                st.markdown("**Phenotypes:** " + "; ".join(r.phenotypes))
            if r.mode_of_pathogenicity:
                st.markdown(f"**Mode of pathogenicity:** {r.mode_of_pathogenicity}")
            if r.publications:
                st.markdown("**PMIDs:** " + pm_links(r.publications))
    st.markdown("**All PMIDs for this panel entry:** " + pm_links(cur.panel.all_pmids))

# ---- 3. ClinGen validity -------------------------------------------------------------------------
st.header("3 · ClinGen gene-disease validity")
show_error(cur, "clingen")
if cur.validity:
    for c in cur.validity:
        with st.expander(f"{c.disease} · **{c.classification}** · {c.moi} · {c.expert_panel}", expanded=True):
            st.markdown(f"{c.mondo} · {c.sop} · released {c.released} · [report]({c.report_url})")
            if c.summary:
                st.markdown(f"> {c.summary}")
            st.markdown("**PMIDs:** " + pm_links(c.pmids))
else:
    st.info("No ClinGen gene-disease validity curation for this gene.")

# ---- 4. VCEP -------------------------------------------------------------------------------------
st.header("4 · Variant Curation Expert Panel (CSpec)")
show_error(cur, "cspec")
if cur.vceps:
    opts = {v.svi_id: v for v in cur.vceps}

    def vlabel(i):
        v = opts[i]
        dis = "; ".join(f"{n} ({'/'.join(d['moi']) or 'MOI not stated'})"
                        for n, d in zip(cur.vcep_disease_names(v), v.diseases))
        return f"{v.svi_id} · {v.vcep} v{v.version} ({v.status}) · {dis}"

    if len(opts) > 1:
        ranked = cur.vcep_suggestions()
        why = {m.vcep.svi_id: m.reason for m in ranked}
        panel_name = cur.panel.entry.panel_name if cur.panel else "the chosen panel"
        if cur.needs_vcep_choice:
            st.warning(f"**{len(opts)} VCEP rule sets cover {cur.gene}, and their thresholds differ.** Choose the one "
                       f"for the disease you are curating. Suggested from the PanelApp panel **{panel_name}**: "
                       f"**{cur.vcep_suggested}** ({why.get(cur.vcep_suggested, '')}). The criteria and the report "
                       "wait for your choice.")
        with st.form("vcep_choice"):
            order = [m.vcep.svi_id for m in ranked]
            chosen = st.radio("Rule set used for the criteria", order,
                              format_func=lambda i: ("⭐ Suggested · " if i == cur.vcep_suggested else "") + vlabel(i),
                              captions=[why[i] for i in order],
                              index=order.index(cur.vcep.svi_id) if cur.vcep else 0)
            if st.form_submit_button("Use this rule set", type="primary"):
                cur.choose_vcep(chosen)
                st.rerun()
        if not cur.needs_vcep_choice:
            st.success(f"Using **{cur.vcep.svi_id}**, chosen by you"
                       + (" (the suggested rule set)." if cur.vcep.svi_id == cur.vcep_suggested else
                          f"; the suggestion was {cur.vcep_suggested}."))
    v = cur.vcep
    th = v.frequency_thresholds()
    st.markdown(f"[Open the {v.svi_id} specification]({v.url})" +
                (" · frequency thresholds read from the text: " + ", ".join(f"**{k}** {x:g}" for k, x in th.items())
                 if th else ""))
    with st.expander("Criteria specifications"):
        st.dataframe(
            [{"Code": k, "Applicable strengths": ", ".join(c.applicable_strengths) or "Not applicable",
              "VCEP specification": c.text()} for k, c in sorted(v.criteria.items())],
            hide_index=True, use_container_width=True,
        )
else:
    st.info("No VCEP rule set for this gene: the criteria use ClinGen SVI general recommendations.")

# ---- 5. GeneReviews ------------------------------------------------------------------------------
st.header("5 · GeneReviews")
show_error(cur, "genereviews")
for r in cur.gene_reviews:
    with st.expander(f"{'⭐ ' if r.primary else ''}{r.title} ({r.year})", expanded=r.primary):
        st.markdown(f"[{r.nbk or 'PubMed'}]({r.url}) · PMID:{r.pmid}"
                    + (" · NCBI Gene links this gene to the chapter" if r.primary else ""))
        st.write(r.abstract)
if not cur.gene_reviews and "genereviews" not in cur.errors:
    st.info("No GeneReviews chapter mentions this gene.")

# ---- 5b. case reports, only when nothing curated exists ---------------------------------------
show_error(cur, "case_reports")
cr = cur.case_reports
if cr:
    st.subheader("PubMed case reports")
    st.caption(cur.case_reports_reason + f" [Search in PubMed]({cr.url})")
    for line in cr.summary():
        st.markdown(f"- {line}")
    pm_col = {"PubMed": st.column_config.LinkColumn(display_text=r"https://pubmed\.ncbi\.nlm\.nih\.gov/(\d+)/")}
    if cr.patient_reports:
        st.dataframe(
            [{"Names variant": "✅" if r.names_variant else "", "Context": "✅" if r.matches_context else "",
              "Year": r.article.year, "Title": r.article.title, "Mentions": ", ".join(r.patterns),
              "Journal": r.article.journal, "PubMed": r.url} for r in cr.patient_reports],
            hide_index=True, use_container_width=True, column_config=pm_col)
    if cr.other:
        with st.expander(f"Other matches not counted ({len(cr.other)}): check for patients the filter missed"):
            st.dataframe([{"Year": r.article.year, "Title": r.article.title, "PubMed": r.url} for r in cr.other],
                         hide_index=True, use_container_width=True, column_config=pm_col)
elif cur.case_reports_reason.startswith("Not run: ") and "could not be reached" in cur.case_reports_reason:
    st.caption("PubMed case-report scan " + cur.case_reports_reason[0].lower() + cur.case_reports_reason[1:])

# ---- 6. gnomAD -----------------------------------------------------------------------------------
st.header("6 · Population data (gnomAD v4)")
show_error(cur, "gnomad")
gn = cur.gnomad
if gn:
    st.markdown(f"[gnomAD region {gn.region} (±25 bp)]({gn.url}) · [variant page]({gn.variant_url})"
                + (f" · ClinGen allele {gn.caid}" if gn.caid else ""))
    if gn.found:
        b = gn.best
        gaf, ggrp = b.grpmax_af
        k1, k2, k3 = st.columns(3)
        k4, k5, k6 = st.columns(3)
        k1.metric("Allele count", b.ac)
        k2.metric("Allele number", f"{b.an:,}")
        k3.metric("Homozygotes", b.homozygotes)
        k4.metric("Allele frequency", cutoffs.decimal(b.af))
        k5.metric("Groupmax AF", cutoffs.decimal(gaf) if ggrp else "n/a", ggrp or None, delta_color="off")
        k6.metric("Groupmax FAF95", cutoffs.decimal(b.faf95_grpmax) if b.faf95_grpmax else "n/a",
                  b.faf95_grpmax_group or None, delta_color="off")
        rows = []
        for label, f in (("Exomes", gn.exome), ("Genomes", gn.genome), ("Joint", gn.joint)):
            if f:
                fg, fgg = f.grpmax_af
                rows.append({"Dataset": label, "AC": f.ac, "AN": f.an, "AF": cutoffs.decimal(f.af),
                             "Hom": f.homozygotes,
                             "Groupmax AF": f"{cutoffs.decimal(fg)} {fgg}" if fgg else "",
                             "Groupmax FAF95": f"{cutoffs.decimal(f.faf95_grpmax)} {f.faf95_grpmax_group}"
                             if f.faf95_grpmax else "",
                             "Filters": ", ".join(f.filters) or "PASS"})
        st.dataframe(rows, hide_index=True, use_container_width=True)
        if gn.qc_flags:
            st.warning("QC flags: " + ", ".join(gn.qc_flags))
        with st.expander("By genetic ancestry group"):
            src = gn.joint or gn.exome or gn.genome
            st.dataframe([{"Group": x["id"], "AC": x["ac"], "AN": x["an"],
                           "AF": cutoffs.decimal(x['ac'] / x['an']) if x["an"] else "", "Hom": x.get("homozygote_count", 0)}
                          for x in src.groups], hide_index=True, use_container_width=True)
    else:
        st.success("Absent from gnomAD v4 exomes and genomes. Check coverage at this position in the browser.")
    c = gn.constraint
    if c:
        st.markdown("**Gene constraint**")
        cut = cutoffs.for_vcep(cur.vcep)
        q1, q2, q3, q4 = st.columns(4)
        q1.markdown(cutoffs.tile_html("pLI", f"{c.get('pli', 0):.2f}", *cut.tone(c.get("pli"), cut.pli)),
                    unsafe_allow_html=True)
        q2.metric("LOEUF", f"{c.get('oe_lof_upper', 0):.2f}")
        q3.markdown(cutoffs.tile_html("Missense Z", f"{c.get('mis_z', 0):.2f}",
                                      *cut.tone(c.get("mis_z"), cut.mis_z)), unsafe_allow_html=True)
        q4.metric("Missense o/e", f"{c.get('oe_mis', 0):.2f}",
                  f"CI upper {c.get('oe_mis_upper', 0):.2f}", delta_color="off")

# ---- 7. in silico --------------------------------------------------------------------------------
st.header("7 · Consequence and in-silico predictions")
show_error(cur, "insilico")
ann = cur.annotation
if ann:
    st.markdown(f"**{ann.transcript}**{' (MANE Select)' if ann.mane else ''}: `{ann.hgvsc}` "
                f"`{predicted_p(ann.hgvsp)}`  \n"
                f"{', '.join(ann.consequences)} · exon {ann.exon or '–'} · intron {ann.intron or '–'}")
    cut = cutoffs.for_vcep(cur.vcep)
    i1, i2, i3, i4 = st.columns(4)
    i1.markdown(cutoffs.tile_html("REVEL", f"{ann.revel:.3f}" if ann.revel is not None else "n/a",
                                  *cut.revel_tone(ann.revel)), unsafe_allow_html=True)
    am_label = "AlphaMissense" + (f" ({ann.alphamissense_class.replace('_', ' ')})" if ann.alphamissense_class else "")
    i2.markdown(cutoffs.tile_html(am_label, f"{ann.alphamissense:.3f}" if ann.alphamissense is not None else "n/a",
                                  *cut.alphamissense_tone(ann.alphamissense)), unsafe_allow_html=True)
    i3.markdown(cutoffs.tile_html("SpliceAI max Δ", f"{ann.spliceai_max:.2f}" if ann.spliceai_max is not None
                                  else "n/a", *cut.spliceai_tone(ann.spliceai_max)), unsafe_allow_html=True)
    i4.markdown(cutoffs.tile_html("CADD phred", f"{ann.cadd_phred:g}" if ann.cadd_phred is not None else "n/a",
                                  *cut.cadd_tone(ann.cadd_phred)), unsafe_allow_html=True)
    st.caption(f"SpliceAI detail: {ann.spliceai_summary}. Red: the value meets a pathogenic cut-off; green: a "
               "benign one; amber: a caution; grey: no cut-off met. Cut-offs are ClinGen's Supporting-level "
               "calibrations (REVEL and CADD: Pejaver 2022, PMID 36413997; AlphaMissense: Bergquist 2025, "
               "PMID 40084623; SpliceAI: Walker 2023, PMID 37352859) unless the VCEP gives its own. REVEL (or "
               "SpliceAI) drives PP3/BP4, never above Supporting; AlphaMissense and CADD are shown for agreement.")

# ---- 8. protein ----------------------------------------------------------------------------------
st.header("8 · Protein function and domains")
show_error(cur, "protein")
p = cur.protein
if p:
    st.markdown(f"[UniProt {p.accession}]({p.url}) ({p.length} aa) · [DECIPHER protein view]({p.decipher_url})")
    (st.warning if p.residue_check.startswith("WARNING") else st.caption)(p.residue_check)
    st.markdown(f"**Function.** {p.function}")
    if p.features_at_position:
        st.markdown("**Features covering this residue:** " + "; ".join(
            f"{f['type']} *{f['description']}* ({f['start']}–{f['end']})" for f in p.features_at_position))
    if p.same_residue_variants:
        st.markdown("**UniProt variants at this residue**")
        for x in p.same_residue_variants:
            st.markdown(f"- **{x['change']}** ({x['id']}): {x['description']}. {pm_links(x['pmids'])}")
    st.markdown(f"Disease-annotated UniProt variants within ±10 residues: **{p.nearby_disease_variants}**")
    with st.expander("All annotated regions"):
        st.dataframe([{k: f[k] for k in ("type", "start", "end", "description")} for f in p.all_regions],
                     hide_index=True, use_container_width=True)
    with st.expander(f"General function literature for {cur.gene} ({len(p.domain_literature)})"):
        for a in p.domain_literature:
            st.markdown(f"- [{a.citation}]({a.url})")

# ---- 8b. domains ---------------------------------------------------------------------------------
st.subheader("Domains")
show_error(cur, "domains", "domains_clinvar", "nmd")
dm = cur.domains
if dm:
    if dm.domains:
        try:
            st.image(domain_plot.render(dm, cur.gene, domain_plot.variant_label(cur.annotation)), width="stretch")
            st.caption("Coloured boxes are Pfam/UniProt domains; the black outline marks the variant's domain. "
                       "Ticks show ClinVar missense variants: P/LP above the protein, B/LB below. The bottom "
                       "track shows where a premature stop is predicted to escape nonsense-mediated decay (solid: "
                       "last exon or last 50 nt of the penultimate exon; hatched: first 150 coding nt, possible "
                       "escape by re-initiation), computed from the MANE transcript's exons; ▼ marks a "
                       "frameshift's new stop codon. Compare with DECIPHER's NMD-escape track via the link above.")
        except Exception as e:  # the picture is optional; never fail the page over it
            st.caption(f"The domain graph could not be drawn ({type(e).__name__}).")
    for line in dm.summary():
        st.markdown(f"- {line}")
    for n in dm.notes:
        st.caption(n)
    m = dm.missense
    if m:
        st.caption(
            f"ClinVar missense classified P/LP or B/LB on {m.transcript or 'the curation transcript'}"
            + (f"; {m.skipped_other_transcript} named on another transcript were left out" if m.skipped_other_transcript else "")
            + ("; capped at 1,500 per class" if m.capped else "")
            + ". Enrichment = P/LP per residue in the domain ÷ P/LP per residue across the protein. "
              "VCEP PM1 rules take precedence over these counts.")
    with st.expander(f"Domain table ({len(dm.domains)})"):
        st.dataframe(
            [{"": "📍" if d.contains_variant else "", "Domain": d.label, "Source": d.source,
              "Residues": d.span, "ClinVar P/LP": len(d.plp), "ClinVar B/LB": len(d.blb),
              "P/LP enrichment": round(d.enrichment, 1) if d.enrichment is not None else None,
              "PubMed papers": ("too general" if d.too_general else d.pubmed_count),
              "Search": f"https://pubmed.ncbi.nlm.nih.gov/?term={quote(d.pubmed_query)}" if d.pubmed_query else None,
              "Link": d.url} for d in dm.domains],
            hide_index=True, use_container_width=True,
            column_config={"Search": st.column_config.LinkColumn(display_text="PubMed"),
                           "Link": st.column_config.LinkColumn(display_text="source"),
                           "P/LP enrichment": st.column_config.NumberColumn(format="%.1f×")})
    with st.expander("Domain literature"):
        target = dm.focus or ([dm.nearest] if dm.nearest else [])
        if target:
            title = " + ".join(d.label for d in target)
            st.markdown(f"**Literature on the variant's domain: {title}**" if dm.focus
                        else f"**Literature on the nearest domain: {title}**")
            for d in target:
                if d.plp or d.blb:
                    st.markdown(f"*{d.label}* ClinVar P/LP: {', '.join(d.plp) or 'none'}  \n"
                                f"*{d.label}* ClinVar B/LB: {', '.join(d.blb) or 'none'}")
            if dm.focus_queries:
                st.markdown("Found in PubMed " + "; ".join(
                    f"[{n} by {label}](https://pubmed.ncbi.nlm.nih.gov/?term={quote(q)})" for label, q, n in dm.focus_queries))
            if dm.category_counts:
                st.markdown("**What the papers cover:** " + " · ".join(f"{k} {v}" for k, v in dm.category_counts.items()))
            if dm.literature_residues:
                st.markdown("**Residues in this domain reported in these papers:** " + ", ".join(
                    f"{r} ({pm_links(sorted(set(pm))[:3])})" for r, pm in sorted(
                        dm.literature_residues.items(), key=lambda kv: int(re.sub(r"\D", "", kv[0]) or 0))))
            st.dataframe(
                [{"Names variant": "✅" if x.names_variant else "", "Year": x.article.year, "Title": x.article.title,
                  "Covers": ", ".join(x.categories), "Residues": ", ".join(x.residues),
                  "Key sentence": x.key_sentence, "Found by": ", ".join(x.found_by), "PubMed": x.article.url}
                 for x in dm.focus_papers],
                hide_index=True, use_container_width=True,
                column_config={"PubMed": st.column_config.LinkColumn(display_text="open"),
                               "Key sentence": st.column_config.TextColumn(width="large")})


# ---- 9. databases --------------------------------------------------------------------------------
st.header("9 · ClinVar, LOVD and same-codon variants")
show_error(cur, "clinvar", "clinvar_codon", "lovd")
if cur.clinvar:
    for r in cur.clinvar:
        st.markdown(f"**[ClinVar VCV {r.variation_id}]({r.url})**: **{r.aggregate}** · {r.review_status}  \n"
                    + " · ".join(f"{k}: {n}" for k, n in r.by_classification.most_common()))
        cats = {}
        for s in r.submissions:
            cats.setdefault(s.classification or "not provided", []).append(s)
        for cls, subs in cats.items():
            with st.expander(f"{cls} ({len(subs)})", expanded=False):
                st.dataframe([{"Submitter": s.submitter, "Review status": s.review_status,
                               "Last evaluated": s.last_evaluated or s.submitted, "Condition": s.condition,
                               "Affected": s.affected_status, "Origin": s.origin, "Method": s.method,
                               "Codes mentioned": ", ".join(s.criteria), "PMIDs": ", ".join(s.pmids),
                               "SCV": s.scv} for s in subs], hide_index=True, use_container_width=True)
else:
    st.info("Not in ClinVar.")
if cur.codon:
    st.markdown("**Other ClinVar variants at the same residue** (PS1 / PM5)")
    st.dataframe([{"Change": c.protein_change, "Classification": c.classification, "Review status": c.review_status,
                   "Same amino acid": "yes" if c.same_aa_change else "", "Variation": c.title}
                  for c in cur.codon], hide_index=True, use_container_width=True)
st.subheader(f"LOVD ({len(cur.lovd)})")
if cur.lovd:
    by = {}
    for e in cur.lovd:
        by[e.effect_reported or "not stated"] = by.get(e.effect_reported or "not stated", 0) + 1
    st.markdown(" · ".join(f"{k}: {n}" for k, n in by.items()))
    st.dataframe([{"LOVD ID": e.lovd_id, "DNA": e.dna, "Protein": e.protein, "Reported": e.effect_reported,
                   "Concluded": e.effect_concluded, "Owner": e.owner, "Created": e.created,
                   "Link": e.url} for e in cur.lovd], hide_index=True, use_container_width=True,
                 column_config={"Link": st.column_config.LinkColumn()})
else:
    st.info("No LOVD shared-database entries for this variant.")

# ---- 10. literature ------------------------------------------------------------------------------
if ENABLE_HGMD_MASTERMIND:
    st.header("10 · HGMD / Mastermind and literature")
    with st.form("lit"):
        st.markdown("HGMD Professional has no public API. Paste what you see there: one row per entry with the "
                    "accession, class and PMIDs, e.g. `CM910349  DM  Malignant hyperthermia  PMID:1774074`.")
        hgmd_text = st.text_area("HGMD entries", height=110, key="w_hgmd")
        c1, c2 = st.columns(2)
        mm_token = c1.text_input("Mastermind API token (optional)", type="password", key="w_mm_token")
        mm_text = c2.text_area("…or paste a Mastermind export / PMID list", height=80, key="w_mm_text")
        lit_go = st.form_submit_button("Categorise literature", type="primary")
    if lit_go:
        with st.spinner("Fetching and categorising articles…"):
            cur.step_literature(hgmd_text=hgmd_text, mastermind_token=mm_token, mastermind_text=mm_text)
        st.session_state.lit_done = True
        st.session_state.pop("narrative", None)
    show_error(cur, "mastermind")
    for h in cur.hgmd:
        st.markdown(f"- HGMD **{h.accession}** · {h.hgmd_class} ({HGMD_CLASSES.get(h.hgmd_class, 'class not given')}) "
                    f"· {h.phenotype} · {pm_links(h.pmids)}")
    if cur.mastermind_pmids:
        st.markdown(f"Mastermind: {len(cur.mastermind_pmids)} PMIDs")
else:
    st.header("10 · Literature")
show_error(cur, "literature")
items = cur.literature
named = [i for i in items if i.mentions_variant]
st.markdown(f"**{len(items)} articles** collected from all steps; **{len(named)}** name this variant in the title "
            "or abstract.")
if items:
    counts = {}
    for i in named:
        for c in i.categories:
            counts[c] = counts.get(c, 0) + 1
    if counts:
        st.markdown("Articles naming the variant, by category: " +
                    " · ".join(f"{k} **{v}**" for k, v in sorted(counts.items(), key=lambda x: -x[1])))
    only = st.toggle("Only articles that name this variant", value=True)
    st.dataframe(
        [{"PMID": f"https://pubmed.ncbi.nlm.nih.gov/{i.article.pmid}/", "Year": i.article.year,
          "Title": i.article.title, "Categories": ", ".join(i.categories), "Informs": ", ".join(i.informs),
          "Names variant": "yes" if i.mentions_variant else "", "Found via": "; ".join(i.sources)}
         for i in (named if only else items)],
        hide_index=True, use_container_width=True,
        column_config={"PMID": st.column_config.LinkColumn(display_text=r"https://pubmed\.ncbi\.nlm\.nih\.gov/(\d+)/")},
    )

# ---- 11. criteria --------------------------------------------------------------------------------
st.header("11 · Suggested criteria")
if cur.needs_vcep_choice:
    st.info(f"Choose the VCEP rule set in section 4 first: {len(cur.vceps)} cover {cur.gene} and the criteria depend "
            "on which one applies.")
    st.stop()
a = acmg.assess(cur)
st.markdown(f"**Criteria met:** {a.summary_codes or 'none'}")
for n in a.notes:
    (st.warning if n.startswith("WARNING") else st.caption)(n)
for status, title in (("met", "Applied"), ("consider", "Needs your review")):
    group = [c for c in a.criteria if c.status == status]
    if not group:
        continue
    st.subheader(f"{STATUS_ICON[status]} {title} ({len(group)})")
    for c in group:
        with st.expander(f"{'⚠️ ' if c.warning else ''}**{c.label}**: {c.reasoning[:110]}"
                         f"{'…' if len(c.reasoning) > 110 else ''}", expanded=status == "met" or bool(c.warning)):
            if c.warning:
                st.warning(c.warning)
            st.markdown(c.reasoning)
            if c.refs:
                st.markdown("**References:** " + ", ".join(
                    f"[{r}]({r})" if r.startswith("http") else r for r in c.refs))
            if c.vcep_text:
                st.caption(f"VCEP specification: {c.vcep_text}")
rest = [c for c in a.criteria if c.status in ("not met", "not applicable")]
with st.expander(f"Not met / not applicable ({len(rest)})"):
    st.dataframe([{"Criterion": ("⚠️ " if c.warning else "") + c.label, "Status": c.status,
                   "Reasoning": (f"WARNING: {c.warning} " if c.warning else "") + c.reasoning} for c in rest],
                 hide_index=True, use_container_width=True)
st.caption("✅ applied automatically · 🔎 needs curator review of the listed evidence · decision support only, "
           "not a clinical report.")

from claudecurate import llm  # noqa: E402  (imported late so the app runs without the SDK configured)

st.divider()
st.subheader("Report")
if llm.available():
    zdr = llm.zdr_confirmed()
    agreed = True
    if not zdr:
        st.warning(llm.retention_note(), icon=":material/info:")
        agreed = st.checkbox("I understand: send this curation's evidence, including the variant, to Anthropic",
                             key="w_claude_ok")
    if st.button("Add a reasoned summary written by Claude", disabled=not agreed,
                 help="Sends the collected evidence (including the variant) to the Anthropic API."):
        with st.spinner("Claude is reviewing the evidence…"):
            st.session_state.narrative = llm.narrative(cur, a)
    if zdr:
        st.caption(llm.retention_note())
    if st.session_state.get("narrative"):
        st.markdown(st.session_state.narrative)
else:
    st.caption("A Claude-written summary of this evidence can be added here. " + llm.SETUP_MESSAGE)


def make_report(cur=cur, a=a, narrative=st.session_state.get("narrative")) -> bytes:
    """Built only when the button is clicked, then deleted from server memory shortly after the download."""
    data = report_docx.build(cur, a, narrative)
    privacy.purge_download(data)
    return data


st.download_button(
    "Download Word report and erase this curation", make_report,
    # A generic name, so browser download history does not record the gene or variant.
    file_name="variant_curation_report.docx",
    mime="application/vnd.openxmlformats-officedocument.wordprocessingml.document",
    type="primary", icon=":material/download:", on_click=wipe_curation,
)
st.caption("The report is built in memory. Downloading it erases the curation from this session; nothing is "
           "kept on the server.")
