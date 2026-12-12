"""Unit tests that need no network: parsers and the criteria engine on synthetic evidence."""

from pathlib import Path

import pytest

from claudecurate import acmg
from claudecurate.curation import Curation, _words
from claudecurate.sources import clinvar, cspec, literature, panelapp
from claudecurate.sources.gnomad import Frequencies, GnomadResult
from claudecurate.sources.insilico import Annotation, revel_strength
from claudecurate.variant import Variant, parse_variant


@pytest.fixture(autouse=True)
def _no_network(monkeypatch):
    """Offline tests: Ensembl calls in the variant reader fail as if unreachable (the reader then skips them)."""
    from claudecurate import variant
    from claudecurate.http import SourceError

    def offline(*_a, **_k):
        raise SourceError("offline")
    monkeypatch.setattr(variant, "get_json", offline)

FIX = Path(__file__).parent / "fixtures"


# ---- input parsing ---------------------------------------------------------------------------

@pytest.mark.parametrize("text", ["19-38457545-C-T", "chr19:38457545 C>T", "19:g.38457545C>T", "chr19_38457545_C_T",
                                  "19 38457545 C T", "chr19:38,457,545 C>T"])
def test_parse_coordinate_forms(text):
    v = parse_variant(text)
    assert (v.chrom, v.pos, v.ref, v.alt) == ("19", 38457545, "C", "T")
    assert v.gnomad_id == "19-38457545-C-T"


def test_parse_mito_and_indel():
    assert parse_variant("chrM:3243 A>G").chrom == "MT"
    v = parse_variant("17-43124027-ACT-A")
    assert (v.ref, v.alt, v.is_snv) == ("ACT", "A", False)


def test_parse_rejects_nonsense():
    with pytest.raises(ValueError):
        parse_variant("RYR1 somewhere")


# ---- PanelApp ------------------------------------------------------------------------------------

def test_panelapp_reviews_parsed_from_page():
    reviews = panelapp.parse_reviews((FIX / "panelapp_ryr1_141.html").read_text())
    assert [r.reviewer.split(" (")[0] for r in reviews] == ["Bryony Thompson", "Zornitza Stark", "Crystle Lee"]
    first = reviews[0]
    assert first.rating.startswith("Green")
    assert "gain-of-function" in first.comments[0][0]
    assert first.publications == ["22473935", "30611313", "8220422", "12112081"]
    assert first.current_diagnostic
    assert "23553484" in reviews[2].comments[0][0]


@pytest.mark.parametrize("moi,codes", [
    ("BOTH monoallelic and biallelic, autosomal or pseudoautosomal", {"AD", "AR"}),
    ("MONOALLELIC, autosomal or pseudoautosomal, NOT imprinted", {"AD"}),
    ("BIALLELIC, autosomal or pseudoautosomal", {"AR"}),
    ("X-LINKED: hemizygous mutation in males, biallelic mutations in females", {"XL", "AR"}),
])
def test_inheritance_codes(moi, codes):
    assert panelapp.inheritance_codes(moi) == codes


# ---- CSpec ---------------------------------------------------------------------------------------

@pytest.mark.parametrize("text,value", [
    ("Popmax allele frequency >0.0038 (0.38%)", 0.0038),
    ("filtering allele frequency ... is **≥0.0000486** **for AD variants**", 0.0000486),
    ("FAF is above 0.1% (FAF > 0.001) in gnomAD", 0.001),
    ("no numbers here", None),
])
def test_frequency_threshold_parsing(text, value):
    assert cspec._first_frequency(text) == value


# ---- ClinVar / HGMD text ---------------------------------------------------------------------------

def test_extract_acmg_codes():
    assert clinvar.extract_criteria("ACMG codes:PS4M, PM2, PM5, PP3, PP5") == ["PS4M", "PM2", "PM5", "PP3", "PP5"]
    assert clinvar.extract_criteria("applied PVS1_Strong and PM2_Supporting") == ["PVS1_STRONG", "PM2_SUPPORTING"]


def test_parse_hgmd_rows():
    rows = literature.parse_hgmd("CM910349\tDM\tMalignant hyperthermia\tPMID:1774074\n"
                                 "CM035591  DM?  Central core disease  12937085")
    assert [(r.accession, r.hgmd_class, r.pmids) for r in rows] == [
        ("CM910349", "DM", ["1774074"]), ("CM035591", "DM?", ["12937085"])]
    assert "Malignant hyperthermia" in rows[0].phenotype


def test_words_stemming():
    assert "myopathy" in _words("Congenital Myopathies") and "myopathy" in _words("myopathy_Paediatric")


# ---- criteria engine on synthetic evidence -------------------------------------------------------

def _ann(**kw):
    base = dict(gene="GENE1", transcript="NM_000001.1", mane=True, hgvsc="NM_000001.1:c.100C>T",
                hgvsp="NP_000001.1:p.Arg34Cys", consequences=["missense_variant"], impact="MODERATE",
                exon="2/10", intron=None, protein_pos=34, ref_aa="R", alt_aa="C", revel=0.5,
                alphamissense=0.5, alphamissense_class="ambiguous", spliceai={"DS_AG": 0, "DS_AL": 0,
                                                                              "DS_DG": 0, "DS_DL": 0.01})
    base.update(kw)
    return Annotation(**base)


def _gnomad(found=True, ac=0, an=1_600_000, faf=None, hom=0, groups=None):
    f = Frequencies(ac=ac, an=an, homozygotes=hom, faf95_grpmax=faf, faf95_grpmax_group="nfe" if faf else None,
                    groups=groups or [{"id": "nfe", "ac": ac, "an": an}])
    return GnomadResult(variant_id="1-1-C-T", found=found, joint=f if found else None,
                        constraint={"oe_lof_upper": 0.3, "mis_z": 3.5})


def _cur(ann, gn, moi="AD"):
    cur = Curation("GENE1")
    cur.annotation, cur.gnomad = ann, gn
    cur.validity = []
    from claudecurate.sources.clingen import ValidityCuration
    cur.validity = [ValidityCuration("disease", "MONDO:1", moi, "Definitive", "GCEP", "SOP10", "2024", "")]
    return cur


def by(a, code):
    return [c for c in a.criteria if c.code == code]


def test_absent_missense_high_revel():
    a = acmg.assess(_cur(_ann(revel=0.95), _gnomad(found=False)))
    assert by(a, "PM2")[0].status == "met" and by(a, "PM2")[0].strength == "Supporting"
    assert by(a, "PP3")[0].status == "met" and by(a, "PP3")[0].strength == "Supporting"
    assert "capped at Supporting" in by(a, "PP3")[0].reasoning
    assert by(a, "BP4")[0].status == "not met"
    assert a.points == 2 and a.classification == "Uncertain significance"


def test_common_variant_is_ba1():
    a = acmg.assess(_cur(_ann(revel=0.1), _gnomad(ac=200_000, faf=0.12, groups=[{"id": "nfe", "ac": 200_000,
                                                                               "an": 1_600_000}])))
    assert by(a, "BA1")[0].status == "met"
    assert a.classification.startswith("Benign")


def test_revel_bands():
    assert revel_strength(0.95) == ("Strong", None)
    assert revel_strength(0.80) == ("Moderate", None)
    assert revel_strength(0.65) == ("Supporting", None)
    assert revel_strength(0.50) == (None, None)
    assert revel_strength(0.20) == (None, "Supporting")
    assert revel_strength(0.01) == (None, "Strong")


def test_computational_capped_at_supporting():
    for score, code in ((0.95, "PP3"), (0.01, "BP4")):
        a = acmg.assess(_cur(_ann(revel=score), _gnomad(found=False)))
        assert by(a, code)[0].status == "met" and by(a, code)[0].strength == "Supporting"
        assert "capped at Supporting" in by(a, code)[0].reasoning


def test_alphamissense_cadd_colours():
    from claudecurate import cutoffs
    k = cutoffs.for_vcep(None)
    assert k.alphamissense_tone(0.95)[0] == cutoffs.PATHOGENIC
    assert k.alphamissense_tone(0.10)[0] == cutoffs.BENIGN
    assert k.alphamissense_tone(0.50)[0] == cutoffs.NEUTRAL
    assert k.cadd_tone(30)[0] == cutoffs.PATHOGENIC
    assert k.cadd_tone(15)[0] == cutoffs.BENIGN
    assert k.cadd_tone(24)[0] == cutoffs.NEUTRAL


def test_spliceai_blocks_bp4_for_missense():
    a = acmg.assess(_cur(_ann(revel=0.1, spliceai={"DS_AG": 0.5, "DS_AL": 0, "DS_DG": 0, "DS_DL": 0}),
                         _gnomad(found=False)))
    assert by(a, "BP4")[0].status == "not met"
    assert by(a, "PP3")[0].status == "met"


def test_nonsense_mid_gene_gets_pvs1():
    ann = _ann(consequences=["stop_gained"], hgvsp="p.Arg34Ter", alt_aa="*", revel=None, exon="3/10")
    a = acmg.assess(_cur(ann, _gnomad(found=False)))
    pvs1 = by(a, "PVS1")[0]
    assert pvs1.status == "met" and pvs1.strength == "Very Strong"
    assert by(a, "PP3")[0].status == "not applicable"
    assert a.classification == "Likely pathogenic"  # PVS1 (8) + PM2_Supporting (1)


def test_nonsense_last_exon_needs_review():
    ann = _ann(consequences=["stop_gained"], alt_aa="*", revel=None, exon="10/10")
    a = acmg.assess(_cur(ann, _gnomad(found=False)))
    assert by(a, "PVS1")[0].status == "consider"


def test_vcep_thresholds_override_defaults():
    vcep = cspec.VCEPSpec("GN999", "Test VCEP", "Released", "1.0", "", "1", ["GENE1"], [])
    vcep.criteria["BA1"] = cspec.CriterionSpec("BA1", "", {"Stand Alone": ("Applicable", "FAF > 0.001")})
    vcep.criteria["PM2"] = cspec.CriterionSpec("PM2", "", {"Moderate": ("Not applicable", ""),
                                                           "Supporting": ("Not applicable", "")})
    cur = _cur(_ann(), _gnomad(ac=5000, faf=0.002))
    cur.vcep, cur.vceps = vcep, [vcep]
    a = acmg.assess(cur)
    assert by(a, "BA1")[0].status == "met"  # 0.002 > VCEP 0.001, though below the SVI 5%


def test_vcep_can_switch_a_criterion_off():
    vcep = cspec.VCEPSpec("GN999", "Test VCEP", "Released", "1.0", "", "1", ["GENE1"], [])
    vcep.criteria["PM2"] = cspec.CriterionSpec("PM2", "", {"Supporting": ("Not applicable", "")})
    cur = _cur(_ann(), _gnomad(found=False))
    cur.vcep, cur.vceps = vcep, [vcep]
    assert by(acmg.assess(cur), "PM2")[0].status == "not applicable"


def test_pm1_from_vcep_residue_ranges():
    vcep = cspec.VCEPSpec("GN999", "Test VCEP", "Released", "1.0", "u", "1", ["GENE1"], [])
    vcep.criteria["PM1"] = cspec.CriterionSpec("PM1", "", {
        "Moderate": ("Applicable with VCEP specification", "Residues 1-552 and 2,101-2,458"),
        "Supporting": ("Applicable", "Residues 4,631-4,991")})
    cur = _cur(_ann(protein_pos=2200), _gnomad(found=False))
    cur.vcep, cur.vceps = vcep, [vcep]
    pm1 = by(acmg.assess(cur), "PM1")[0]
    assert pm1.status == "met" and pm1.strength == "Moderate"
    cur.annotation = _ann(protein_pos=4700)
    assert by(acmg.assess(cur), "PM1")[0].strength == "Supporting"


def test_pm5_and_ps1_from_same_codon():
    cur = _cur(_ann(), _gnomad(found=False))
    cur.codon = [
        clinvar.CodonVariant("1", "x", "R34H", "Pathogenic", "criteria provided, multiple submitters", False),
        clinvar.CodonVariant("2", "y", "R34C", "Likely pathogenic", "criteria provided, single submitter", True),
    ]
    a = acmg.assess(cur)
    assert by(a, "PM5")[0].status == "met"
    assert by(a, "PS1")[0].status == "met"


def test_points_to_classes():
    a = acmg.Assessment([acmg.Criterion("PVS1", "Very Strong", "met", ""),
                         acmg.Criterion("PS3", "Strong", "met", "")], None, [])
    assert a.points == 12 and a.classification == "Pathogenic"
    b = acmg.Assessment([acmg.Criterion("BS1", "Strong", "met", ""),
                         acmg.Criterion("BP4", "Supporting", "met", "")], None, [])
    assert b.points == -5 and b.classification == "Likely benign"


def test_prose_residue_change_detected():
    ann = _ann(protein_pos=614, ref_aa="R", alt_aa="C")
    low = "a substitution of cysteine for arginine 614 in the ryanodine receptor"
    assert literature._names_residue_change(low, ann)
    assert not literature._names_residue_change("arginine 614 is conserved", ann)
    assert not literature._names_residue_change("cysteine for arginine 6140", ann)


def test_invite_list_matching():
    from claudecurate.auth import is_invited
    emails, domains = {"curator@lab.org"}, {"hospital.org"}
    assert is_invited("Curator@Lab.org ", emails, domains)
    assert is_invited("anyone@hospital.org", emails, domains)
    assert not is_invited("curator@lab.org.evil.com", emails, domains)
    assert not is_invited("someone@notlab.org", emails, domains)
    assert not is_invited(None, emails, domains)
    assert not is_invited("", emails, domains)


def test_word_report_builds_without_personal_metadata():
    import io
    from docx import Document
    from claudecurate import report_docx
    cur = _cur(_ann(), _gnomad(found=False))
    cur.variant = parse_variant("19-38457545-C-T")
    a = acmg.assess(cur)
    data = report_docx.build(cur, a, "## Summary\n\n- **PM2** applies.")
    doc = Document(io.BytesIO(data))
    cp = doc.core_properties
    assert cp.author == "" and cp.last_modified_by == "" and cp.comments == ""
    text = "\n".join(p.text for p in doc.paragraphs)
    assert "Variant curation" in text


def test_hgmd_mastermind_hidden_by_default(monkeypatch):
    import importlib
    from claudecurate import config
    monkeypatch.delenv("CLAUDECURATE_ENABLE_HGMD_MASTERMIND", raising=False)
    assert importlib.reload(config).ENABLE_HGMD_MASTERMIND is False
    monkeypatch.setenv("CLAUDECURATE_ENABLE_HGMD_MASTERMIND", "1")
    assert importlib.reload(config).ENABLE_HGMD_MASTERMIND is True
    monkeypatch.delenv("CLAUDECURATE_ENABLE_HGMD_MASTERMIND")
    importlib.reload(config)


def test_silence_drops_logs_and_hides_exception_messages(capsys):
    import logging
    import sys
    import threading
    from claudecurate import privacy
    saved = (sys.excepthook, threading.excepthook)
    try:
        privacy.silence()
        logging.getLogger("streamlit.anything").error("SECRET-VARIANT")
        try:
            raise ValueError("SECRET-VARIANT")
        except ValueError as e:
            sys.excepthook(type(e), e, e.__traceback__)
        err = capsys.readouterr().err
        assert "SECRET" not in err and "ValueError" in err
    finally:
        logging.disable(logging.NOTSET)
        sys.excepthook, threading.excepthook = saved


def test_purge_removes_report_from_streamlit_memory():
    # Fails loudly if a Streamlit upgrade changes the internals that purge relies on.
    from streamlit.runtime.media_file_manager import MediaFileManager
    from streamlit.runtime.media_file_storage import MediaFileKind
    from streamlit.runtime.memory_media_file_storage import MemoryMediaFileStorage
    from claudecurate import privacy
    mgr = MediaFileManager(MemoryMediaFileStorage("/media"))
    keep = mgr._storage.load_and_get_id(b"other", "text/plain", MediaFileKind.DOWNLOADABLE, "a.txt")
    fid = mgr._storage.load_and_get_id(b"report", "application/x", MediaFileKind.DOWNLOADABLE, "r.docx")
    assert privacy._purge_from(mgr, b"report") == 1
    assert fid not in mgr._storage._files_by_id and keep in mgr._storage._files_by_id


def test_cli_will_not_take_variant_from_a_pipe(monkeypatch, capsys):
    import io
    import logging
    import sys
    import threading
    from claudecurate import cli
    saved = (sys.excepthook, threading.excepthook)
    monkeypatch.setattr("sys.stdin", io.StringIO(""))
    try:
        with pytest.raises(SystemExit):
            cli.main(["-o", "x.docx"])
    finally:
        logging.disable(logging.NOTSET)
        sys.excepthook, threading.excepthook = saved
    assert "run in a terminal" in capsys.readouterr().err


def test_clean_clinvar_style_names():
    from claudecurate.variant import _clean
    assert _clean("NM_000540.3(RYR1):c.1840C>T (p.Arg614Cys)") == "NM_000540.3:c.1840C>T"
    assert _clean(" NM_007294.4(BRCA1):c.68_69del (p.Glu23fs) ") == "NM_007294.4:c.68_69del"


def test_bare_hgvs_needs_a_gene():
    with pytest.raises(ValueError, match="needs a gene"):
        parse_variant("c.1840C>T")


def _fake_genome(monkeypatch, seq: str):
    import re as _re
    from claudecurate import variant

    def fake(url, *a, **k):
        lo, hi = map(int, _re.search(r":(\d+)\.\.(\d+):1", url).groups())
        return {"seq": seq[lo - 1:hi]}
    monkeypatch.setattr(variant, "get_json", fake)


def test_indel_left_aligned_like_gnomad(monkeypatch):
    from claudecurate.variant import Variant, normalise
    _fake_genome(monkeypatch, "GG" + "CAT" * 3 + "GG")     # positions 1-13
    v = normalise(Variant("7", 8, "TCAT", "T"))             # right-most copy of a CAT deletion
    assert (v.pos, v.ref, v.alt) == (2, "GCAT", "G")


def test_reference_mismatch_is_caught(monkeypatch):
    _fake_genome(monkeypatch, "A" * 50)
    with pytest.raises(ValueError, match="not C"):
        parse_variant("7-20-C-T")


# ---- domains -------------------------------------------------------------------------------------

def test_domain_search_terms_avoid_ambiguous_words():
    from claudecurate.sources.domains import search_terms
    assert search_terms("MIR 1", "Ryanodine receptor 1", "RYR1") == ["MIR domain"]         # not bare "MIR" (microRNA)
    assert search_terms("RyR domain", "Ryanodine receptor 1", "RYR1") == []               # the gene family itself
    assert search_terms("B30.2/SPRY 1", "", "RYR1") == ["B30.2/SPRY", "B30.2 domain", "SPRY domain"]
    assert search_terms("Interaction with FKBP1A", "", "RYR1")[0] == "FKBP1A"


def test_residues_checked_against_sequence():
    from claudecurate.sources.domains import residues_in_range
    seq = "M" * 613 + "R" + "M" * 100
    text = "The R614C and Arg614His mutations, unlike G614S or R9999C, and the S2 subunit at 3 mM"
    assert residues_in_range(text, seq, 600, 700) == ["R614C", "R614H"]


def test_key_sentence_prefers_variant_then_domain():
    from claudecurate.sources.domains import key_sentence
    abstract = "Channels open. The SPRY domain binds partners. R614C alters gating strongly. We conclude more work."
    assert key_sentence(abstract, ["R614C", "SPRY domain"]) == "R614C alters gating strongly."
    assert key_sentence(abstract, ["nothing here"]) == "We conclude more work."


def test_domain_analysis_places_variant_and_counts_clinvar(monkeypatch):
    from claudecurate.sources import domains
    from claudecurate.sources.clinvar import MissenseMap
    from claudecurate.sources.ncbi import Article
    monkeypatch.setattr(domains, "pfam_domains", lambda acc: [
        domains.Domain("RIH domain", "Pfam", "PF01365", 443, 635), domains.Domain("SPRY domain", "Pfam", "PF00622", 660, 794)])
    monkeypatch.setattr(domains, "esearch", lambda db, q, retmax=0, sort=None: (3, ["1"] if retmax else []))
    monkeypatch.setattr(domains, "fetch_articles", lambda ids: {"1": Article(
        "1", title="RYR1 R614C in the N-terminal domain", abstract="Cryo-EM structure shows R614C destabilises it.", year="2020")})
    seq = "A" * 613 + "R" + "A" * 1386
    ann = _ann(protein_pos=614, ref_aa="R", alt_aa="C")
    mm = MissenseMap("NM_1", [(600, "A600T", "P/LP"), (614, "R614H", "P/LP"), (620, "A620V", "P/LP"),
                              (700, "A700V", "B/LB"), (1500, "A1500T", "P/LP")], {"P/LP": 4, "B/LB": 1})
    regions = [{"type": "Domain", "start": 581, "end": 797, "description": "B30.2/SPRY 1"},
               {"type": "Region", "start": 1, "end": 20, "description": "Disordered"}]
    dm = domains.analyse("RYR1", "P1", seq, "Ryanodine receptor 1", regions, ann, mm)
    assert [d.label for d in dm.focus] == ["RIH domain", "B30.2/SPRY 1"]          # UniProt SPRY1 kept, Disordered dropped
    rih = dm.focus[0]
    assert (len(rih.plp), len(rih.blb)) == (3, 0) and rih.enrichment == pytest.approx((3 / 193) / (4 / 2000))
    assert dm.window_plp == ["A600T", "R614H", "A620V"] and dm.window_blb == []
    paper = dm.focus_papers[0]
    assert paper.names_variant and paper.residues == ["R614C"] and "Structure" in paper.categories
    cur = _cur(ann, _gnomad(found=False))
    cur.domains = dm
    pm1 = by(acmg.assess(cur), "PM1")[0]
    assert pm1.status == "consider" and "hotspot without benign variation" in pm1.reasoning


# ---- backup sources and the domain graph -------------------------------------------------------------
def test_myvariant_ids():
    from claudecurate.sources.myvariant import hgvs_id
    assert hgvs_id(Variant("19", 38457545, "C", "T", "GRCh38", "")) == "chr19:g.38457545C>T"
    assert hgvs_id(Variant("7", 117559590, "ATCT", "A", "GRCh38", "")) == "chr7:g.117559591_117559593del"
    assert hgvs_id(Variant("1", 100, "A", "AGG", "GRCh38", "")) == "chr1:g.100_101insGG"
    assert hgvs_id(Variant("1", 100, "AC", "GT", "GRCh38", "")) == "chr1:g.100_101delinsGT"


MV = {"dbnsfp": {"aa": {"ref": "R", "alt": "C", "pos": [614]}, "revel": {"score": [0.927]},
                 "alphamissense": {"score": [0.96], "pred": ["P"]}, "cadd": {"phred": 25.9}},
      "snpeff": {"ann": [{"genename": "RYR1", "feature_id": "NM_000540.2", "effect": "missense_variant",
                          "hgvs_c": "c.1840C>T", "hgvs_p": "p.Arg614Cys", "rank": "17", "total": "106"}]},
      "clinvar": {"variant_id": 12968, "hgvs": {"coding": ["NM_000540.3:c.1840C>T"]},
                  "rcv": [{"accession": "RCV1", "clinical_significance": "Pathogenic", "number_submitters": 3,
                           "review_status": "reviewed by expert panel", "conditions": {"name": "MHS"}},
                          {"accession": "RCV2", "clinical_significance": "drug response", "conditions": {"name": "x"}},
                          {"accession": "RCV3", "clinical_significance": "Likely pathogenic", "number_submitters": 1,
                           "review_status": "criteria provided, single submitter", "conditions": {"name": "CCD"}}]}}


def test_myvariant_annotation_and_clinvar():
    from claudecurate.sources import myvariant
    v = Variant("19", 38457545, "C", "T", "GRCh38", "")
    a = myvariant.annotation(v, "RYR1", MV)
    assert a.transcript == "NM_000540.3" and a.hgvsp == "p.Arg614Cys" and a.protein_pos == 614
    assert (a.revel, a.alphamissense, a.alphamissense_class, a.cadd_phred) == (0.927, 0.96, "likely_pathogenic", 25.9)
    assert a.consequences == ["missense_variant"] and a.exon == "17/106" and a.spliceai == {}
    (r,) = myvariant.clinvar_records(v, MV)
    assert r.aggregate == "Pathogenic for 1 of 2 conditions (also: 1 Likely pathogenic)"
    assert r.review_status == "reviewed by expert panel" and len(r.submissions) == 3


def test_backup_used_only_when_primary_fails():
    from claudecurate.curation import Curation
    c = Curation(gene="RYR1")
    assert c._with_backup("x", lambda: 1, lambda: 2, "backup") == 1 and "x" not in c.notes

    def boom():
        raise RuntimeError("Ensembl is not answering")
    assert c._with_backup("x", boom, lambda: 2, "Used the backup.") == 2
    assert "x" not in c.errors and c.notes["x"].endswith("Used the backup.")
    assert c._with_backup("x", boom, boom, "n") is None and "backup source failed too" in c.errors["x"]


def test_domain_plot_draws_png():
    from claudecurate import domain_plot
    from claudecurate.sources.clinvar import MissenseMap
    from claudecurate.sources.domains import Domain, DomainAnalysis
    doms = [Domain("RIH domain", "Pfam", "PF1", 443, 635), Domain("SPRY domain", "Pfam", "PF2", 660, 794),
            Domain("Transmembrane", "UniProt", "Transmembrane", 4500, 4520)]
    doms[0].contains_variant = True
    dm = DomainAnalysis(accession="P1", length=5038, variant_pos=614, domains=doms, focus=[doms[0]], nearest=None,
                        missense=MissenseMap("NM_1", [(614, "R614H", "P/LP"), (700, "A700V", "B/LB")], {}))
    png = domain_plot.render(dm, "RYR1", "p.Arg614Cys", dpi=60)
    assert png.startswith(b"\x89PNG")
    from claudecurate.sources.nmd import NmdRegions
    dm.nmd, dm.ptc = NmdRegions("ENST1", 5038, (4991, 5038), (1, 50), exons=106), 5000
    assert domain_plot.render(dm, "RYR1", "p.Arg614fs", dpi=60).startswith(b"\x89PNG")
    assert any(line.startswith("NMD:") and "residue 5000" in line for line in dm.summary())


# ---- transcript summary, cut-offs, decimals ----------------------------------------------------------
def test_transcript_summary_prefers_mane_then_clinvar():
    from claudecurate.sources.clinvar import ClinVarRecord
    cur = _cur(_ann(), _gnomad())
    ts = cur.transcript_summary()
    assert (ts.line, ts.basis) == ("NM_000001.1:c.100C>T p.(Arg34Cys)", "MANE Select")
    cur.annotation = _ann(mane=False, transcript="NM_999.1", hgvsc="NM_999.1:c.5C>T", hgvsp="NP_9.1:p.Arg2Cys")
    cur.clinvar = [ClinVarRecord("1", "NM_000002.3(GENE1):c.200C>T (p.Arg67Cys)", "Pathogenic", "", "", [])]
    ts = cur.transcript_summary()
    assert ts.line == "NM_000002.3:c.200C>T p.(Arg67Cys)" and ts.basis.startswith("ClinVar")
    cur.clinvar = []
    assert cur.transcript_summary().basis.startswith("Ensembl VEP")


def test_lab_cutoffs_and_vcep_override():
    from claudecurate import cutoffs
    k = cutoffs.for_vcep(None)
    assert (k.revel.value, k.spliceai.value, k.mis_z.value, k.pli.value) == (0.644, 0.2, 2.0, 0.1)
    assert k.revel_tone(0.644)[0] == "pathogenic" and k.revel_tone(0.641)[0] == "neutral"
    assert k.revel_tone(0.2)[0] == "benign" and "ClinGen" in k.revel.source
    assert k.revel_tone(0.5)[0] == "neutral" and k.tone(0.05, k.pli)[0] == "caution"
    vcep = cspec.VCEPSpec("GN999", "Test VCEP", "Released", "1.0", "", "1", ["GENE1"], [])
    vcep.criteria["PP3"] = cspec.CriterionSpec("PP3", "", {"Supporting": ("Applicable", "REVEL score ≥0.75")})
    k = cutoffs.for_vcep(vcep)
    assert k.revel.value == 0.75 and "GN999" in k.revel.source and k.spliceai.source == "ClinGen, Walker 2023" and k.revel.from_vcep


def test_engine_uses_lab_cutoffs():
    a = acmg.assess(_cur(_ann(revel=0.641), _gnomad(found=False)))
    assert by(a, "PP3")[0].status == "not met"                   # ClinGen cut-off is 0.644
    assert by(acmg.assess(_cur(_ann(revel=0.644), _gnomad(found=False))), "PP3")[0].status == "met"
    gn = _gnomad(found=False)
    gn.constraint = {"mis_z": 2.5, "pli": 0.05}
    a = acmg.assess(_cur(_ann(), gn))
    assert by(a, "PP2") and by(a, "PP2")[0].status == "consider"  # missense Z > 2
    null = _ann(consequences=["stop_gained"], exon="2/10", revel=None)
    pvs1 = by(acmg.assess(_cur(null, gn)), "PVS1")[0]
    assert pvs1.status == "consider" and "tolerates loss of function" in pvs1.reasoning


def test_frequencies_as_decimals():
    from claudecurate.cutoffs import decimal
    assert decimal(1.23e-5) == "0.0000123" and decimal(0.0512) == "0.0512" and decimal(None) == "n/a"


# ---- PubMed case reports, only without ClinGen / VCEP / GeneReviews ------------------------------------
def test_case_reports_only_when_nothing_curated(monkeypatch):
    from claudecurate.sources import case_reports
    from claudecurate.sources.ncbi import Article
    calls = []
    monkeypatch.setattr(case_reports, "esearch", lambda db, q, retmax=0, sort=None: (calls.append(q) or (3, ["1", "2", "3"])))
    monkeypatch.setattr(case_reports, "fetch_articles", lambda ids: {
        "1": Article("1", title="SRSF1 haploinsufficiency causes a developmental disorder", year="2023",
                     abstract="We describe 17 individuals with de novo SRSF1 variants and intellectual disability."),
        "2": Article("2", title="SRSF1-mediated splicing of PAH variants", year="2022",
                     abstract="Patients with PAH variants; SRSF1-mediated splicing was studied in cells."),
        "3": Article("3", title="SRSF1 in breast cancer", year="2021",
                     abstract="Somatic SRSF1 mutations in tumours of patients.")})
    cur = Curation("SRSF1")
    from claudecurate.sources.clingen import ValidityCuration
    cur.validity = [ValidityCuration("d", "MONDO:1", "AD", "Definitive", "GCEP", "SOP10", "2024", "")]
    cur.step_case_reports()
    assert cur.case_reports is None and not calls and "ClinGen" in cur.case_reports_reason
    cur.validity = []
    cur.errors["genereviews"] = "down"
    cur.step_case_reports()
    assert cur.case_reports is None and not calls and "could not be reached" in cur.case_reports_reason
    del cur.errors["genereviews"]
    cur.step_case_reports()
    cr = cur.case_reports
    assert len(calls) == 1 and cr.total == 3
    assert [r.article.pmid for r in cr.patient_reports] == ["1"] and {r.article.pmid for r in cr.other} == {"2", "3"}
    assert cr.counts["De novo"] == 1 and "1 describes a patient" in cr.summary()[0]


# ---- ClinGen generic frequency rules -----------------------------------------------------------------
def test_generic_pm2_and_dependent_warnings():
    rare = acmg.assess(_cur(_ann(), _gnomad(ac=1, faf=None)))           # one allele: FAF not calculable
    assert by(rare, "PM2")[0].status == "met" and not by(rare, "PM2")[0].warning
    cur = _cur(_ann(), _gnomad(ac=300, faf=0.0001))
    a = acmg.assess(cur)
    pm2 = by(a, "PM2")[0]
    assert pm2.status == "not met" and "0.00001" in pm2.reasoning and pm2.warning
    for code in ("PS4", "PS1", "PM5"):
        for c in by(a, code):
            if c.status in ("met", "consider"):
                assert c.warning.startswith("PM2 not met")


def test_ba1_clingen_exception_list():
    gn = _gnomad(ac=90000, faf=0.12)
    gn.caid = "CA113797"                                                # HFE p.His63Asp
    cur = _cur(_ann(), gn)
    cur.gene = "HFE"
    ba1 = by(acmg.assess(cur), "BA1")[0]
    assert ba1.status == "not met" and "exception list" in ba1.reasoning
    gn.caid = "CA1"
    assert by(acmg.assess(_cur(_ann(), gn)), "BA1")[0].status == "met"


def test_pvs1_flags_splicing_and_queries_without_curation():
    from claudecurate.sources.clingen import ValidityCuration
    sp = _ann(consequences=["synonymous_variant"], revel=None, spliceai={"DS_AG": 0, "DS_AL": 0.45, "DS_DG": 0, "DS_DL": 0})
    pvs1 = by(acmg.assess(_cur(sp, _gnomad(found=False))), "PVS1")[0]
    assert pvs1.status == "consider" and "splicing decision tree" in pvs1.reasoning and not pvs1.warning
    stop = _ann(consequences=["stop_gained"], exon="2/10", revel=None)
    assert by(acmg.assess(_cur(stop, _gnomad(found=False))), "PVS1")[0].status == "met"
    cur = _cur(stop, _gnomad(found=False))
    cur.validity = []                                                  # no ClinGen, VCEP or GeneReviews
    pvs1 = by(acmg.assess(cur), "PVS1")[0]
    assert pvs1.status == "consider" and pvs1.warning.startswith("PVS1 queried")
    cur.validity = [ValidityCuration("d", "MONDO:1", "AD", "Definitive", "GCEP", "SOP10", "2024", "")]
    assert by(acmg.assess(cur), "PVS1")[0].status == "met"


def test_gnomad_link_is_a_50bp_region():
    gn = GnomadResult(variant_id="7-117559590-ATCT-A", found=True)
    assert gn.region == "7-117559565-117559618"
    assert gn.url == "https://gnomad.broadinstitute.org/region/7-117559565-117559618?dataset=gnomad_r4"


def test_approximate_protein_position():
    from claudecurate.sources.position import from_hgvsc
    assert from_hgvsc("NM_1.1:c.1840+5G>A", 5038).residue == 614
    assert from_hgvsc("NM_1.1:c.1841-12T>C", 5038).residue == 614
    assert from_hgvsc("NM_1.1:c.-44_-41dup", 5038).residue == 1
    assert from_hgvsc("NM_1.1:c.*120A>G", 5038).residue == 5038


def test_approximate_position_from_genome(monkeypatch):
    from claudecurate.sources import position
    tx = {"is_canonical": 1, "id": "ENST1", "strand": -1, "Translation": {"start": 1000, "end": 1299},
          "Exon": [{"start": 1000, "end": 1099}, {"start": 1200, "end": 1299}]}
    monkeypatch.setattr(position, "get_json", lambda url, params=None: {"seq_region_name": "1", "Transcript": [tx]})
    a = position.from_genome("G", "1", 1150, 100)          # intron, minus strand: nearer exon 1 edge 1099 / exon 2 1200
    assert a.residue in (34, 33) and "ENST1" in a.how     # 1200 is cds 100 -> codon 34
    assert position.from_genome("G", "1", 1299, 100).residue == 1   # first coding base on the minus strand


def test_vcep_suggested_from_panel_and_needs_choice(monkeypatch):
    from claudecurate.sources import panelapp as pa
    mh = cspec.VCEPSpec("GN012", "Malignant Hyperthermia Susceptibility Variant Curation Expert Panel", "Released",
                        "1", "", "1", ["RYR1"], [{"mondo": "MONDO:0018493", "moi": []}])
    cm = cspec.VCEPSpec("GN150", "Congenital Myopathies Variant Curation Expert Panel", "Released", "2", "", "1",
                        ["RYR1"], [{"mondo": "MONDO:0019952", "moi": ["Autosomal dominant inheritance"]}])
    monkeypatch.setattr(cspec, "find_vceps", lambda g: [cm, mh])
    monkeypatch.setattr(cspec, "load_criteria", lambda v: None)
    monkeypatch.setattr(pa, "panel_description", lambda pid: "Genes that cause malignant hyperthermia susceptibility.")
    cur = Curation("RYR1")
    entry = pa.PanelEntry("RYR1", 3378, "Malignant Hyperthermia Susceptibility", "", "Green", "MONOALLELIC", [], [],
                          "", None, [], [], "1", ["Malignant hyperthermia"])
    cur.panel = pa.PanelContext(entry=entry, reviews=[])
    cur.step_vcep()
    assert cur.vcep_suggested == "GN012" and cur.needs_vcep_choice
    ranked = cur.vcep_suggestions()
    assert ranked[0].vcep.svi_id == "GN012" and "hyperthermia" in ranked[0].reason
    cur.choose_vcep("GN150")
    assert cur.vcep.svi_id == "GN150" and not cur.needs_vcep_choice


def test_read_link():
    from claudecurate.link import read_link
    assert read_link({}) is None
    assert read_link({"gene": "ryr1", "variant": " 19-38457545-C-T "}) == ("RYR1", "19-38457545-C-T", "GRCh38")
    assert read_link({"gene": "RYR1", "chrom": "chr19", "pos": "38457545", "ref": "C", "alt": "T",
                      "build": "hg19"}) == ("RYR1", "19-38457545-C-T", "GRCh37")
    assert read_link({"GENE": "CFTR", "hgvs": "NM_000492.4:c.1521_1523del"})[1] == "NM_000492.4:c.1521_1523del"


def test_link_fragment():
    from claudecurate.link import link_fragment, read_link
    assert link_fragment(None) == {} and read_link(link_fragment("")) is None
    f = link_fragment("gene=RYR1&variant=NM_000540.3%3Ac.1840C%3ET&assembly=hg19")
    assert read_link(f) == ("RYR1", "NM_000540.3:c.1840C>T", "GRCh37")


def test_nmd_regions_plus_and_minus_strand():
    from claudecurate.sources.nmd import regions_from_exons
    # + strand: three exons of 100 bp at 1000, 2000, 3000; CDS from 1001 to 3060 (inclusive)
    exons = [(1000, 1099), (2000, 2099), (3000, 3099)]
    r = regions_from_exons(exons, 1001, 3060, 1)
    # transcript: CDS starts at mRNA 2, ends at 261 -> 260 nt, 85 aa + stop; last junction at mRNA 200
    assert r.protein_length == 85
    assert r.escape == (51, 85)            # codon 51 starts at mRNA 152, wholly within 50 nt of the junction (200)
    assert r.start_proximal == (1, 50)
    assert "escape" in r.where(60) and "undergo" not in r.where(60)
    # the same gene on the - strand gives the same answer
    flip = [(10000 - e, 10000 - s) for s, e in exons]
    r2 = regions_from_exons(flip, 10000 - 3060, 10000 - 1001, -1)
    assert (r2.protein_length, r2.escape, r2.start_proximal) == (85, (51, 85), (1, 50))
    # single exon: no junction, no NMD anywhere
    assert regions_from_exons([(1, 400)], 10, 309, 1).escape == (1, 99)


def test_ptc_residue():
    from claudecurate.sources.nmd import ptc_residue
    fs = _ann(hgvsp="NP_1:p.Gln1756ProfsTer74", consequences=["frameshift_variant"], protein_pos=1756)
    assert ptc_residue(fs) == 1829
    stop = _ann(hgvsp="NP_1:p.Arg100Ter", consequences=["stop_gained"], protein_pos=100)
    assert ptc_residue(stop) == 100
    assert ptc_residue(_ann(revel=0.5)) is None


def test_claude_summary_sends_only_zdr_eligible_features(monkeypatch):
    from claudecurate import llm
    cur = _cur(_ann(), _gnomad())
    a = acmg.assess(cur)
    sent = {}

    class Stream:
        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def get_final_message(self):
            block = type("B", (), {"type": "text", "text": "Summary."})()
            return type("M", (), {"stop_reason": "end_turn", "content": [block]})()

    class Messages:
        def stream(self, **kw):
            sent.update(kw)
            return Stream()

    client = type("C", (), {"messages": Messages()})()
    monkeypatch.delenv(llm.ZDR_SETTING, raising=False)
    assert "not confirmed" in llm.retention_note()
    assert llm.narrative(cur, a, client).startswith("Summary.")
    monkeypatch.setenv(llm.ZDR_SETTING, "true")
    assert "zero-data-retention arrangement" in llm.retention_note()
    assert not {"betas", "fallbacks", "tools", "container", "mcp_servers"} & set(sent)
    assert sent["model"] == llm.MODEL and "fable" not in sent["model"] and "mythos" not in sent["model"]
