"""End-to-end checks against the real services.  Run with:  pytest -m live"""

import pytest

from claudecurate import acmg, report
from claudecurate.curation import Curation

pytestmark = pytest.mark.live


def test_ryr1_r614c_malignant_hyperthermia_context():
    cur = Curation("RYR1")
    cur.set_variant("NM_000540.3:c.1840C>T")
    cur.step_gene()
    panel = next(p for p in cur.gene_summary.panels if p.panel_name == "Malignant Hyperthermia Susceptibility")
    cur.step_panel(panel.panel_id)
    cur.step_validity()
    cur.step_vcep()
    cur.step_gnomad()
    cur.step_insilico()
    cur.step_protein()
    cur.step_databases()
    cur.step_literature()
    assert not cur.errors, cur.errors

    assert cur.vcep.svi_id == "GN012"  # the MHS VCEP, not a congenital myopathy rule set
    assert cur.annotation.hgvsp.endswith("p.Arg614Cys") and cur.annotation.mane
    assert cur.gnomad.found and cur.gnomad.joint.ac > 0
    assert any("expert panel" in r.review_status for r in cur.clinvar)
    assert any(c.protein_change == "R614H" for c in cur.codon)

    a = acmg.assess(cur)
    met = {c.label for c in a.met}
    assert {"PP3_Moderate", "PM5"} <= met
    assert "BA1" not in met and "BS1" not in met
    assert "## 11. Suggested ACMG/AMP criteria" in report.render(cur, a)
