# ClaudeCurate

A step-by-step ACMG/AMP variant curation tool. Start from a gene symbol and a genomic coordinate; ClaudeCurate
gathers the gene-level and variant-level evidence in a fixed order, applies the relevant ClinGen VCEP rule set
where one exists, and suggests criteria with the reasoning and references behind each.

> **Decision support only.** Every suggested criterion must be confirmed by a qualified curator. Case-level
> criteria (PS2, PS3, PS4, PM3, PP1…) are never applied automatically: the tool lists the evidence it found for
> you to score.

## The curation steps

| # | Step | Source |
|---|------|--------|
| 1 | Gene summary; **you choose the panel (context)** to curate against | [PanelApp Australia](https://panelapp-aus.org) API |
| 2 | Inheritance, phenotypes, mode of pathogenicity, reviewer comments and PMIDs for that panel | PanelApp Australia (API + gene page) |
| 3 | Gene-disease validity: classification, inheritance, evidence summary, PMIDs | [ClinGen](https://search.clinicalgenome.org/kb/gene-validity) |
| 4 | VCEP rule set: criteria specifications and frequency thresholds, used in step 11 | [CSpec registry](https://cspec.genome.network/cspec/ui/svi/) |
| 5 | GeneReviews chapters (with abstracts) | NCBI E-utilities (PubMed / Bookshelf) |
| 6 | AC, AN, AF, homozygotes, grpmax FAF95, QC flags; gene pLI / LOEUF / missense Z | [gnomAD v4](https://gnomad.broadinstitute.org) GraphQL |
| 7 | REVEL, AlphaMissense, SpliceAI (plus CADD, BayesDel), MANE Select HGVS | [Ensembl VEP REST](https://rest.ensembl.org) |
| 8 | Protein function, domains at the residue, disease variants at/near the residue, literature | UniProt, DECIPHER links, PubMed |
| 9 | Submissions grouped by classification (submitter, date, condition, affected status, codes, PMIDs); same-codon variants for PS1/PM5 | ClinVar, LOVD (Global Variome shared) |
| 10 | Your HGMD / Mastermind input; every PMID collected so far categorised (functional, case, segregation, de novo…) | Curator input, Mastermind API, PubMed |
| 11 | Suggested criteria with reasoning and references; provisional classification (Bayesian points); optional Claude-written summary | Rule engine + VCEP specification + Claude |

## Running it

Python 3.10 or newer.

```bash
pip install -e .
```

```bash
streamlit run app.py
```

Then enter a gene and a variant in the sidebar. Accepted variant forms: `19-38457545-C-T`, `chr19:38457545 C>T`,
`19:g.38457545C>T`, or a transcript HGVS such as `NM_000540.3:c.1840C>T`. GRCh37 coordinates are lifted to GRCh38
automatically.

### Command line

```bash
claudecurate RYR1 19-38457545-C-T
```

```bash
claudecurate RYR1 19-38457545-C-T --panel "Malignant Hyperthermia Susceptibility" --hgmd hgmd.txt -o report.md
```

Without `--panel` it lists the gene's panels and stops, so the context is always an explicit choice. Other options:
`--assembly GRCh37`, `--vcep GN012`, `--mastermind-token`, `--mastermind-file`, `--claude`.

### Optional settings

| Setting | What it does |
|---|---|
| `NCBI_API_KEY` | Raises the NCBI rate limit from 3 to 10 requests/second (also settable in the app sidebar). |
| `ant auth login` or `ANTHROPIC_API_KEY` | Enables the Claude-written curation summary in step 11. |
| Mastermind API token | Entered in step 10; otherwise paste a Mastermind export or PMID list. |
| `CLAUDECURATE_CACHE` | Cache directory (default `~/.cache/claudecurate`; responses are cached for 1 to 30 days). |

## How the criteria are suggested

* **VCEP first.** If CSpec has a rule set for the gene, its thresholds and applicability replace the defaults.
  A gene can have several VCEPs with very different thresholds (RYR1: malignant hyperthermia vs congenital
  myopathy), so the rule set is matched to the chosen panel's disease and inheritance. You can override the
  choice in step 4, and the tool warns when other rule sets exist.
* **Frequency:** BA1 / BS1 / PM2_Supporting from the joint grpmax FAF95, VCEP numbers where given (including
  their BA1 exclusion lists), else ClinGen SVI defaults.
* **Computational:** REVEL bands from Pejaver et al. 2022 (PMID 36413997) or the VCEP's own REVEL cut-offs;
  SpliceAI ≥ 0.2 / ≤ 0.1 from Walker et al. 2023 (PMID 37536282). AlphaMissense is shown for concordance.
* **PVS1:** NMD prediction from exon position, following Abou Tayoun et al. 2018 (PMID 30192042); canonical
  splice and start-loss variants are flagged for the decision tree.
* **PM1** from VCEP residue ranges; **PS1 / PM5** from ClinVar variants at the same residue; **PM4**, **BP7**,
  **PP2** and **BS2** pointers.
* **Points** follow Tavtigian et al. 2020 (PMID 32720330). ClinVar assertions are evidence pointers only (no PP5 /
  BP6). The tool warns when its suggestion conflicts with an expert-panel ClinVar assertion.

## Limits

* **HGMD Professional** has no public API and its licence does not allow scraping, so its entries are pasted in.
* **DECIPHER**'s API needs an institutional key; domains come from UniProt (which DECIPHER also uses), with
  DECIPHER links.
* The **Mastermind API** call could not be tested from the development environment, which Cloudflare blocks. The
  paste route works either way.
* Literature categorisation reads titles and abstracts with keyword rules: it points you at papers, it does not
  score them.
* SNVs and small indels on GRCh38 nuclear chromosomes; no CNV or structural-variant support.

## Tests

```bash
pytest
```

```bash
pytest -m live
```

The first runs offline unit tests; the second runs an end-to-end curation against the live services.
