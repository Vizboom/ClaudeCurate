"""Feature switches."""

import os

# HGMD paste-in and Mastermind token/export input. The code paths (sources/literature.py parse_hgmd,
# mastermind_articles, Curation.step_literature arguments) are kept; the UI and CLI hide them unless
# this is switched on with CLAUDECURATE_ENABLE_HGMD_MASTERMIND=1.
ENABLE_HGMD_MASTERMIND = os.environ.get("CLAUDECURATE_ENABLE_HGMD_MASTERMIND") == "1"
