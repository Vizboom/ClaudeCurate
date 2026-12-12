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
| 8 | Protein function; **domain map** with ClinVar P/LP vs B/LB density per domain; literature on every domain and a close reading of the variant's own domain (what the papers cover, the key sentence, residues reported there) | UniProt, InterPro/Pfam, ClinVar, PubMed |
| 9 | Submissions grouped by classification (submitter, date, condition, affected status, codes, PMIDs); same-codon variants for PS1/PM5 | ClinVar, LOVD (Global Variome shared) |
| 10 | Every PMID collected so far categorised (functional, case, segregation, de novo…) | PubMed |
| 11 | Suggested criteria with reasoning and references; optional Claude-written summary; **Word report** | Rule engine + VCEP specification + Claude |

## Running it

Python 3.10 or newer.

```bash
pip install -e .
```

```bash
streamlit run app.py
```

Then enter a gene and a variant in the sidebar. The variant can be written any of these ways:
* Coordinates: `19-38457545-C-T`, `chr19:38457545 C>T` or `19:g.38457545C>T`.
* HGVS: `NM_000540.3:c.1840C>T`, `RYR1:c.1840C>T` or `RYR1:p.Arg614Cys`.
* A ClinVar-style name: `NM_000540.3(RYR1):c.1840C>T (p.Arg614Cys)`.
* Against the gene you entered: `c.1840C>T`, `p.Arg614Cys` or `R614C`.
* An rsID.

Processing:
* GRCh37 coordinates are lifted to GRCh38.
* Coordinates are checked against the reference genome, so a position given on the wrong build is caught at the
  start, with a hint, rather than giving empty gnomAD, ClinVar and in-silico results.
* Indels are left-aligned the way gnomAD and ClinVar store them.

The sidebar shows whether each data source is answering: one small fixed request per source (a ping, an empty
query, one public record), shared by all users and refreshed every five minutes or on **Refresh status**.
**Full test** runs the real lookups with a fixed public variant (CFTR p.Phe508del), never yours; use it if a
section comes back empty on a hosted copy. The NCBI API key is set in the app's secrets, not on the page.

### Command line

```bash
claudecurate -o report.docx
```

It asks for the gene, the variant and then the panel, choosing from the gene's PanelApp panels, so nothing
about the query is kept in your shell history. For scripts, everything can be given as arguments instead:

```bash
claudecurate RYR1 19-38457545-C-T --panel "Malignant Hyperthermia Susceptibility" -o report.docx
```

Without `--panel` and outside a terminal, it lists the gene's panels and stops, so the context is always an
explicit choice. With a panel,
`-o` is required: a `.docx` path writes the Word report, a `.md` path writes Markdown. Nothing else is written.
Other options: `--assembly GRCh37`, `--vcep GN012`, `--claude`.

### Optional settings

| Setting | What it does |
|---|---|
| `NCBI_API_KEY` or secrets `[ncbi] api_key` | Raises the NCBI rate limit from 3 to 10 requests/second. Recommended on shared hosting, where NCBI counts every app on the same IP address together. |
| `ant auth login` or `ANTHROPIC_API_KEY` | Enables the Claude-written curation summary in step 11. |
| `CLAUDECURATE_ANTHROPIC_ZDR = "true"` | Set once Anthropic has confirmed zero data retention for the organisation that owns the key. Until then the summary still works, but the page says standard retention applies and asks the curator to tick a box before anything is sent. On Streamlit Cloud, put both at the top of the secrets, above every `[section]`. |
| `CLAUDECURATE_AUTH=off` | Skips sign-in (local use only). |
| `CLAUDECURATE_ENABLE_HGMD_MASTERMIND=1` | Turns the dormant HGMD / Mastermind input back on (see below). |

## Opening a curation from a spreadsheet

The app reads a gene and variant from its link and starts straight away, so a column of links in Excel or
Google Sheets opens each variant in one click:

```
https://claudecurate.streamlit.app/#gene=RYR1&variant=19-38457545-C-T
https://claudecurate.streamlit.app/#gene=RYR1&chrom=19&pos=38457545&ref=C&alt=T&assembly=GRCh37
```

* The details go after **`#`**, not `?`. Browsers never send the part after `#` to a web server, so the gene
  and variant don't appear in any server, proxy or hosting access log. A few lines of JavaScript in the page
  read them, remove them from the address bar and the history entry, and pass them to the app over its
  websocket. Links that use `?` are refused with a message, because a `?` puts the variant in the request
  line that servers log.
* `variant` takes anything the input box takes (coordinates, HGVS, p. change, rsID); `chrom`, `pos`, `ref`,
  `alt` can be given instead. `assembly` (or `build`) accepts GRCh38/hg38 (the default) or GRCh37/hg19.
* In Excel, with the gene in A2 and the variant in B2:
  `=HYPERLINK("https://claudecurate.streamlit.app/#gene="&A2&"&variant="&ENCODEURL(B2),"Curate")`.
  `ENCODEURL` matters for HGVS (`>`), spaces and `:`.
* The link itself stays in the spreadsheet. If your organisation uses a link scanner in Office (such as
  Microsoft Defender Safe Links), it may record the full link, `#` part included, when you click it.
* Sign-in cannot carry a link through: if you are signed out, sign in, then click the link again.

## Privacy: a Word report, then nothing kept

The app keeps no record of what was curated.

* **Output is a Word document.** The *Download Word report and erase this curation* button hands you the
  `.docx` and wipes the gene, variant, panel choice and all gathered evidence from the session in the same click.
  *Clear curation* in the sidebar wipes without downloading. The file is always called
  `variant_curation_report.docx`, so your downloads list doesn't name the variant, and its author and editor
  fields are blank.
* **No disk cache and no logs.**
  * Responses are held in memory only for the length of the curation. The only thing shared between sessions
    is two public lists that say nothing about any query: ClinGen's validity list and CSpec's rule-set list.
  * Every log message is switched off at start-up (`claudecurate/privacy.py`), Streamlit's own included.
  * If the app crashes, the host's console shows only the error type, never the message or traceback,
    because those can contain the variant.
  * Error messages on screen name only the service, never the URL.
* **The report leaves server memory shortly after you download it.**
  * The Word file is built only when you click the button.
  * Its download link stops working after 20 seconds, because the file is then deleted from server memory.
  * Streamlit on its own would keep the file for a while longer.
* **Nothing in the browser.** The input boxes have autofill turned off, so the browser doesn't remember what was
  typed. The app stores nothing in browser storage. A session left open is dropped 60 seconds after its
  browser tab closes.
* **Command line.** `claudecurate -o report.docx` asks for the gene, variant and panel, so they don't end up
  in your shell history or the process list. Passing them as arguments still works, but then your shell
  records them.
* Tested: a full curation, then the download. Afterwards:
  * the server log held nothing;
  * no files had been written;
  * the browser storage and the page held nothing;
  * the report link returned 404.

  Re-tested after spreadsheet links were added: a curation started from a `#` link, through panel, VCEP
  choice and download, plus a refused `?` link and an unreadable variant. No request to the server carried the
  variant, the server printed only its start-up lines, and a search of every file changed on the machine during
  the run found the variant nowhere.

  A deliberately crashing page with a marker in its error message leaked the marker five times into the log
  without silencing, and zero times with it.
* **What the app cannot erase:**
  * The public services it queries see each request and may log it: PanelApp, ClinGen, NCBI, gnomAD, Ensembl,
    UniProt, ClinVar and LOVD.
  * The optional Claude summary sends the evidence, including the variant, to Anthropic, only when a curator
    clicks the button. Until `CLAUDECURATE_ANTHROPIC_ZDR` is set (do that once Anthropic has put the key's
    organisation on zero data retention, arranged through Anthropic's sales team, per organisation),
    Anthropic's standard commercial API retention applies: the page says so and the button stays disabled
    until the curator ticks a box. The report states which terms the summary was sent under.
    The request uses only ZDR-eligible features (the Messages API with adaptive thinking and effort; no beta
    features, files, batches or tools) and a model ZDR allows. Under ZDR, Anthropic stores neither the
    evidence nor the summary after replying, except where the law requires it or its safety systems flag a
    request (kept up to 2 years). See
    [Anthropic's API and data retention page](https://platform.claude.com/docs/en/manage-claude/api-and-data-retention).
    Chatting with Claude on claude.ai is not covered by API ZDR, so don't paste patient variants there.
  * Your sign-in provider (Auth0) logs who signed in and when, but not what they curated.
  * Your hosting provider's access logs record that someone used the app. They don't record which variant,
    because queries travel inside the app's websocket, and spreadsheet links carry it after `#`, which is
    never sent to the server.
  * The report's download link appears once in those access logs, as a random hash that can't be turned back
    into the variant, and it stops working after 20 seconds.
  * Python can't securely overwrite memory. Erased data is released for reuse, not scrubbed.
  * Whatever you do with the downloaded file afterwards is up to you.

## Invite-only access

The website is closed by default. Visitors sign in through an identity provider using Streamlit's built-in
OIDC login. The app then admits only email addresses on your invite list, and only if the provider has verified
them. Anyone else is shown "not invited" and a sign-out button. If sign-in isn't configured, the app stays
locked.

1. **Create a sign-in client.** Either provider works:
   * **Auth0 (recommended).** It can do passwordless email: people get a one-time code by email, with no
     account or password needed.
     1. Create a free tenant.
     2. Add a *Regular Web Application*.
     3. Enable *Passwordless → Email* and switch off sign-ups from other connections.
     4. Set *Allowed Callback URLs* to `https://YOUR-APP-ADDRESS/oauth2callback`.
   * **Google.** Create an OAuth client ID (web application) with the same redirect URI. Invitees then sign in
     with a Google account on the invited address.
2. **Add the secrets.**
   1. Copy `.streamlit/secrets.toml.example` to `.streamlit/secrets.toml`, or paste its contents into your
      host's secrets settings.
   2. Fill in the client ID and secret, a random `cookie_secret`, and the invite list under `[access]`.
   3. Never commit the real file; it is already in `.gitignore`.
3. **Invite or remove people** by editing `allowed_emails`. You can also use `allowed_domains`, or the
   `CLAUDECURATE_ALLOWED_EMAILS` environment variable (comma-separated).

**Where to host it.**
* Streamlit Community Cloud is free and deploys from this GitHub repository. A private repository makes the
  app private, and its sharing settings can also restrict viewers to invited emails.
* Any host that runs a Python web app with websockets works too, such as Render, Fly.io, Azure App Service or
  a hospital VM. Run `streamlit run app.py` there.
* Use HTTPS in either case.

For local use only, `CLAUDECURATE_AUTH=off streamlit run app.py` skips sign-in and shows a warning.

## Domains and their literature (step 8)

A small graph of the protein comes first: Pfam/UniProt domains in colour, the variant marked with its
protein change, ClinVar missense variants as ticks (P/LP above, B/LB below) and the predicted NMD-escape
regions underneath. The same picture goes into
the Word report. The domain table and the literature sit in expanders below it.

* **Domain map.** Pfam domains from InterPro, plus UniProt's named features: interaction regions, motifs and
  transmembrane helices.
* **ClinVar counts per domain.** For each domain: its ClinVar P/LP and B/LB missense variants, and the P/LP
  density relative to the whole protein ("enrichment"). P/LP and B/LB variants within ±15 residues of the
  variant are counted too.
* **PubMed counts per domain** for the gene.
* **The variant's domain is read closely.** Its papers are found three ways:
  * by the domain's name;
  * by the ClinVar variants that lie in it (e.g. `R614C`, `Arg614Cys`);
  * by the region of the protein (N-terminal, central or C-terminal).

  Each paper is tagged as structure, mechanism, disease variants, functional study of variants, interaction or
  review. The sentence that matters is quoted. Residues the abstracts report inside the domain are listed,
  checked against the protein sequence.
* **NMD-escape track.** Under the domains, a track shows where a premature stop codon is predicted to escape
  nonsense-mediated decay, from the exons of the transcript the curation uses (the annotated MANE transcript,
  else MANE Select, else Ensembl canonical; one Ensembl request):
  * solid: the last exon and the last 50 nt of the penultimate exon (Nagy & Maquat 1998; Abou Tayoun 2018);
  * hatched: the first 150 coding nt, where re-initiation may rescue the protein (Lindeboom 2016);
  * ▼: a frameshift's new stop codon, which is where NMD is decided, not the variant itself.

  DECIPHER shows a similar track, but it blocks automated access and its API needs a registered key, so the
  regions are computed here with the same exon-junction rule. The DECIPHER protein link sits above the graph
  for comparison.
* **Feeds PVS1.** For a nonsense or frameshift variant, PVS1 uses where the premature stop falls: in the
  escape region it becomes "consider, Strong / Moderate"; elsewhere it is met at Very Strong; in the
  start-proximal region it asks you to check for a downstream start codon.
* **Feeds PM1.** When no VCEP PM1 rule places the residue, these counts become a PM1 "consider" note. A VCEP that
  does not use PM1 is respected.

## Case reports when nothing curated exists

If the gene has no ClinGen gene-disease validity curation, no VCEP and no GeneReviews chapter, step 5 also
searches PubMed once for the gene with clinical-genetics terms (case report, de novo, heterozygous,
exome sequencing, proband…) and reads the 200 most recent abstracts. It counts the papers that describe
patients with variants in the gene: how many fit the curation context, the inheritance and zygosity they
mention, family or segregation data, and any that name the variant. Each count links to its PMIDs; papers the
filter left out are listed separately so you can check them. The scan does not run when any curated source
exists, or when one of the three could not be reached, because it costs extra PubMed queries.

## Transcript, cut-offs and frequencies

* The title shows the variant on its **MANE Select** transcript with the c. and the predicted p. in brackets,
  e.g. `NM_000540.3:c.1840C>T p.(Arg614Cys)`. Without MANE Select it uses ClinVar's transcript for the variant,
  then the Ensembl VEP transcript, and says which.
* Scores are coloured against the cut-offs the criteria use: red meets a pathogenic cut-off, green a benign
  one, amber a caution, grey none. In-silico cut-offs follow ClinGen's general recommendations
  ([ClinGen variant classification guidance](https://www.clinicalgenome.org/tools/clingen-variant-classification-guidance/)):
  REVEL PP3 ≥0.644, BP4 ≤0.290 and CADD PP3 ≥25.3, BP4 ≤22.7 (Pejaver 2022, PMID 36413997); AlphaMissense
  PP3 ≥0.792, BP4 ≤0.169 (Bergquist 2025, PMID 40084623); SpliceAI PP3 ≥0.2 and BP4 ≤0.1 (Walker 2023,
  PMID 37352859). PP3 and BP4 are never weighted above Supporting, even where a score reaches a Moderate or
  Strong calibration or a VCEP allows more; the reasoning notes when a score was capped. Gene-constraint
  flags are lab defaults: missense Z >2 (PP2 to consider), pLI ≤0.1 (LoF-tolerant). A VCEP that gives its own
  number replaces the default, and the page names the source. All are in `claudecurate/cutoffs.py`.
* Allele frequencies, groupmax AF and groupmax FAF95 are shown as decimals. Groupmax leaves out the
  bottlenecked groups (Amish, Ashkenazi Jewish, Finnish, Middle Eastern), as gnomAD does.

## Frequency, PVS1 and positions without a VCEP

* **Frequency** (no VCEP): BA1 when the grpmax FAF is above 0.05 (Ghosh 2018), except variants on ClinGen's
  BA1 exception list. ClinGen's gnomAD v4 guidance (June 2025) advises against strict absence, so dominant
  PM2_Supporting compares the grpmax FAF with a threshold: the tool uses 0.00001 because ClinGen gives no
  number without a VCEP; set a calculated threshold where disease prevalence is known. BS1 is offered for review
  above a screening value, with a pointer to the calculated (Whiffin) approach.
* **PM2 not met**: PS4, PS1, PM5 and PM2 carry a warning (amber in the report), because that evidence assumes
  a rare variant.
* **PVS1**: truncating and canonical splice variants are assessed as before; other variants with a SpliceAI
  score at or above the cut-off, or a splice-region consequence, are flagged for the ClinGen splicing decision
  tree. If the gene has no ClinGen gene-disease validity curation, VCEP or GeneReviews chapter, PVS1 is never
  applied automatically: it is queried with a warning that loss of function is not an established mechanism.
* **gnomAD link**: opens the gnomAD region ±25 bp around the variant, so differently normalised or named
  entries show too; the variant page is linked beside it.
* **Domain map without a protein change** (intronic, UTR, upstream): the variant is placed at the nearest
  codon, from its c. position or, failing that, the Ensembl canonical transcript's exons, and drawn with a
  dashed line marked "approximate".

## Backup sources

Shared cloud hosts are sometimes rate-limited or blocked by Ensembl or NCBI. If Ensembl VEP fails, the
in-silico step falls back to myvariant.info (dbNSFP: REVEL, AlphaMissense, CADD, BayesDel; snpEff:
consequence). If the ClinVar lookup fails, ClinVar is read from myvariant.info at condition (RCV) level,
without individual submitters. A yellow note says whenever a backup was used. There is no backup for
SpliceAI or LOVD. **Full test** in the sidebar tests every source, the backup included.

## How the criteria are suggested

* **VCEP first.** If CSpec has a rule set for the gene, its thresholds and applicability replace the defaults.
  A gene can have several VCEPs with very different thresholds (RYR1: malignant hyperthermia vs congenital
  myopathy), so when there is more than one the tool suggests one and asks you to choose:
  * The suggestion scores the words each VCEP's disease shares with the PanelApp panel's name, disorders and
    phenotypes (counted twice) and with the panel's description, then prefers a matching inheritance and a
    Released rule set. Each option shows why it scored (e.g. "panel shares hyperthermia, malignant").
  * In the app, step 4 lists the rule sets with the suggestion starred, and the criteria and report (step 11)
    stay locked until you click **Use this rule set**.
  * In the CLI, `--vcep GN012` picks one; otherwise it prompts, or, with no terminal, uses the suggestion.
  * The report notes which rule set was used, whether you chose it, and what was suggested. An unconfirmed
    pick is marked with a WARNING.
* **Frequency:** BA1 / BS1 / PM2_Supporting from the joint grpmax FAF95, VCEP numbers where given (including
  their BA1 exclusion lists), else ClinGen SVI defaults.
* **Computational:** REVEL at the Supporting cut-offs of Pejaver et al. 2022 (PMID 36413997) or the VCEP's own
  REVEL cut-offs; SpliceAI ≥ 0.2 / ≤ 0.1 from Walker et al. 2023 (PMID 37352859). PP3 and BP4 are capped at
  Supporting. AlphaMissense and CADD are coloured against their ClinGen calibrations for concordance only.
* **PVS1:** NMD prediction from exon position, following Abou Tayoun et al. 2018 (PMID 30192042); canonical
  splice and start-loss variants are flagged for the decision tree.
* **PM1** from VCEP residue ranges; **PS1 / PM5** from ClinVar variants at the same residue; **PM4**, **BP7**,
  **PP2** and **BS2** pointers.
* No overall classification is given: the page lists the criteria met and the curator classifies. ClinVar
  assertions are evidence pointers only (no PP5 / BP6). The tool warns when its suggestion conflicts with an expert-panel ClinVar assertion.

## Limits

* **DECIPHER**'s API needs an institutional key; domains come from UniProt (which DECIPHER also uses), with
  DECIPHER links.
* **HGMD / Mastermind input is switched off.** The code is still in place, with no visible effects:
  * `literature.parse_hgmd` (paste parsing), `literature.mastermind_articles` (API or pasted export), and the
    step 10 form and CLI options.
  * `CLAUDECURATE_ENABLE_HGMD_MASTERMIND=1` brings back the form in step 10 and the CLI options `--hgmd`,
    `--mastermind-token` and `--mastermind-file`.
  * HGMD Professional has no public API and its licence forbids scraping, so its entries would be pasted in.
  * The Mastermind API call was never tested live, because Cloudflare blocked it from the development
    environment.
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
