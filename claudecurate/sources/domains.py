"""Step 8b: protein domains, the literature on each, and a close reading of the domain the variant sits in.

Domains come from InterPro's Pfam matches (positions on the UniProt canonical isoform), topped up with
UniProt's own named features (interaction regions, motifs, transmembrane helices). Each domain gets:

* ClinVar's classified missense variants inside it (P/LP vs B/LB) and how dense the P/LP ones are
  compared with the protein as a whole: the evidence a curator weighs for PM1 (mutational hot spot or
  well-established functional domain without benign variation);
* a gene-specific PubMed count, so you can see which domains are well studied.

For the domain(s) containing the variant, the most relevant papers are read: each is tagged (structure,
mechanism, disease variants, functional study of variants, interaction, review), the sentence that discusses
the domain is quoted, and residues the abstracts report inside the domain are listed, checked against the
protein sequence so that stray numbers are not mistaken for variants.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import re
from dataclasses import dataclass, field

from ..http import SourceError, get_json
from .clinvar import MissenseMap
from .insilico import AA3, Annotation
from .ncbi import Article, esearch, fetch_articles
from .position import ApproxPosition

INTERPRO = "https://www.ebi.ac.uk/interpro/api"

# UniProt feature types worth showing as domains (single-residue sites are shown elsewhere).
UNIPROT_TYPES = {"Domain", "Region", "Motif", "Zinc finger", "DNA binding", "Transmembrane", "Intramembrane",
                 "Coiled coil", "Repeat"}
SKIP_REGIONS = re.compile(r"^(disordered|.*compositional|\d+( x .*)?|\d+;\s*truncated)$", re.I)

DOMAIN_CATEGORIES = [
    ("Structure", r"cryo-?EM|crystal structure|X-ray|NMR structure|structural|\bstructure\b|resolution|molecular dynamics|"
                  r"homology model"),
    ("Mechanism / function", r"\bmechanism|\bgating\b|regulat|activat|conformation|allosteric|channel opening|"
                             r"catalytic|binding pocket|signal(l)?ing"),
    ("Disease variants", r"\bmutations?\b|\bvariants?\b|patients?|patholog|disease-associated|hotspot|hot spot"),
    ("Functional study of variants", r"\bfunctional\b|in vitro|\bassay|expressed in|HEK ?293|knock-?in|"
                                     r"electrophysiolog|patch[- ]clamp|calcium release|\[3H\]ryanodine|"
                                     r"thermal stability|transfect"),
    ("Interaction / binding", r"interact|\bbinds?\b|binding (site|partner)|complex with|association with"),
    ("Review", r"\breview\b"),
]

_AA1 = "ACDEFGHIKLMNPQRSTVWY"
_THREE = "|".join(v for k, v in AA3.items() if k in _AA1)
_ONE_FROM_THREE = {v: k for k, v in AA3.items() if k in _AA1}
_RESIDUE_RX = re.compile(
    rf"\b(?:p\.)?(?:(?P<r3>{_THREE})-?(?P<p3>\d{{1,5}})(?P<a3>{_THREE}|Ter|del|fs|\*)?"
    rf"|(?P<r1>[{_AA1}])(?P<p1>\d{{2,5}})(?P<a1>[{_AA1}*X])(?![a-z0-9]))"
)


@dataclass
class Domain:
    name: str
    source: str            # "Pfam" or "UniProt"
    accession: str         # PF..., or the UniProt feature type
    start: int
    end: int
    url: str = ""
    copy: str = ""         # "2 of 3" for repeated domains
    contains_variant: bool = False
    distance: int = 0      # residues from the variant (0 when inside)
    plp: list[str] = field(default_factory=list)
    blb: list[str] = field(default_factory=list)
    enrichment: float | None = None   # P/LP per residue here ÷ P/LP per residue over the whole protein
    pubmed_count: int | None = None
    pubmed_query: str = ""
    too_general: bool = False

    @property
    def label(self) -> str:
        return f"{self.name}{f' ({self.copy})' if self.copy else ''}"

    @property
    def span(self) -> str:
        return f"{self.start}–{self.end}"

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass
class DomainPaper:
    article: Article
    categories: list[str]
    key_sentence: str
    residues: list[str]          # residues the abstract reports inside the domain, e.g. R614C
    names_variant: bool
    found_by: list[str] = field(default_factory=list)


if TYPE_CHECKING:
    from .nmd import NmdRegions


@dataclass
class DomainAnalysis:
    accession: str
    length: int
    variant_pos: int | None
    domains: list[Domain]
    focus: list[Domain]                    # domains that contain the variant
    nearest: Domain | None                 # closest domain when the variant is in none
    focus_query: str = ""
    focus_count: int = 0
    focus_queries: list[tuple[str, str, int]] = field(default_factory=list)   # (how, PubMed query, hits)
    focus_papers: list[DomainPaper] = field(default_factory=list)
    literature_residues: dict[str, list[str]] = field(default_factory=dict)  # residue change -> PMIDs
    missense: MissenseMap | None = None
    window: int = 15
    window_plp: list[str] = field(default_factory=list)
    window_blb: list[str] = field(default_factory=list)
    gene_papers: int = 0
    notes: list[str] = field(default_factory=list)
    position_note: str = ""                # set when the position is approximate (no protein change)
    nmd: "NmdRegions | None" = None        # regions where a premature stop escapes NMD
    ptc: int | None = None                 # residue of the premature stop (nonsense or frameshift)

    @property
    def approximate(self) -> bool:
        return bool(self.position_note)

    @property
    def category_counts(self) -> dict[str, int]:
        out: dict[str, int] = {}
        for p in self.focus_papers:
            for c in p.categories:
                out[c] = out.get(c, 0) + 1
        return dict(sorted(out.items(), key=lambda kv: -kv[1]))

    def summary(self) -> list[str]:
        """Plain-language findings, for the app, the report and the Claude summary."""
        lines = []
        pos = self.variant_pos
        if pos is None:
            return ["No protein position for this variant, so it cannot be placed in a domain."]
        if self.position_note:
            lines.append(f"Approximate position (no protein change): {self.position_note}. Domain placement is a "
                         "guide only.")
        if self.nmd:
            line = f"NMD: {self.nmd.summary}."
            if self.ptc:
                line += f" The premature stop (residue {self.ptc}) falls {self.nmd.where(self.ptc)}."
            if self.length and self.nmd.protein_length != self.length:
                line += (f" The transcript encodes {self.nmd.protein_length} aa and UniProt {self.length} aa, so the "
                         "regions are scaled onto the UniProt protein in the map.")
            lines.append(line)
        if self.focus:
            lines.append(f"Residue {pos} lies in " + "; ".join(
                f"{d.label} {d.span} ({d.source}{' ' + d.accession if d.source == 'Pfam' else ''})"
                for d in self.focus) + ".")
        elif self.nearest:
            lines.append(f"Residue {pos} is not inside an annotated domain; the nearest is {self.nearest.label} "
                         f"{self.nearest.span}, {self.nearest.distance} residues away.")
        else:
            lines.append("No domains are annotated for this protein.")
        m = self.missense
        if m:
            total_plp = sum(1 for v in m.variants if v[2] == "P/LP")
            total_blb = sum(1 for v in m.variants if v[2] == "B/LB")
            for d in self.focus:
                enr = f", {d.enrichment:.1f}× the protein-wide P/LP density" if d.enrichment is not None else ""
                lines.append(f"ClinVar missense in {d.label}: {len(d.plp)} P/LP and {len(d.blb)} B/LB{enr} "
                             f"(protein-wide {total_plp} P/LP, {total_blb} B/LB).")
            lines.append(f"Within ±{self.window} residues of {pos}: {len(self.window_plp)} P/LP and "
                         f"{len(self.window_blb)} B/LB ClinVar missense variants"
                         + (f" (B/LB: {', '.join(self.window_blb[:8])})" if self.window_blb else "") + ".")
        if self.focus_papers:
            cats = ", ".join(f"{k.lower()} {v}" for k, v in self.category_counts.items())
            how = "; ".join(f"{n} by {label}" for label, _, n in self.focus_queries)
            named = sum(p.names_variant for p in self.focus_papers)
            lines.append(f"Domain literature in PubMed ({how}); the {len(self.focus_papers)} most relevant were read: "
                         f"{cats}. {named} of them name this variant.")
        if self.literature_residues:
            res = sorted(self.literature_residues, key=lambda r: int(re.sub(r"\D", "", r) or 0))
            lines.append("Residues reported in the domain literature: " + ", ".join(res[:30])
                         + (" …" if len(res) > 30 else "") + ".")
        return lines


# ---- gathering -------------------------------------------------------------------------------------

def pfam_domains(accession: str) -> list[Domain]:
    data = get_json(f"{INTERPRO}/entry/pfam/protein/uniprot/{accession}", {"page_size": 200}, allow_404=True) or {}
    out = []
    for r in data.get("results", []):
        meta = r.get("metadata", {})
        frags = sorted((f["start"], f["end"]) for prot in r.get("proteins", [])
                       for loc in prot.get("entry_protein_locations", []) for f in loc.get("fragments", []))
        name = _tidy_pfam_name(meta.get("name", ""))
        for i, (s, e) in enumerate(frags, 1):
            out.append(Domain(name, "Pfam", meta.get("accession", ""), s, e,
                              url=f"https://www.ebi.ac.uk/interpro/entry/pfam/{meta.get('accession', '')}/",
                              copy=f"{i} of {len(frags)}" if len(frags) > 1 else ""))
    return out


def _tidy_pfam_name(name: str) -> str:
    return re.sub(r"\s+(family|repeat)$", "", name.strip())


def uniprot_domains(regions: list[dict], accession: str) -> list[Domain]:
    out = []
    for f in regions:
        if f["type"] not in UNIPROT_TYPES:
            continue
        desc = (f.get("description") or "").strip()
        if f["type"] in ("Transmembrane", "Intramembrane"):
            n = re.search(r"Name=(\w+)", desc)
            desc = f"{f['type']} helix{' ' + n.group(1) if n else ''}" if f["type"] == "Transmembrane" else \
                f"Intramembrane ({desc.split(';')[0] or 'segment'})"
        if not desc or SKIP_REGIONS.match(desc):
            continue
        out.append(Domain(desc, "UniProt", f["type"], f["start"], f["end"],
                          url=f"https://www.uniprot.org/uniprotkb/{accession}/entry#family_and_domains"))
    return out


def _merge(pfam: list[Domain], uni: list[Domain]) -> list[Domain]:
    """Keep every Pfam domain; add UniProt features unless they repeat a Pfam domain of the same name."""
    out = list(pfam)
    for u in uni:
        key = _key_words(u.name)
        dup = any(key & _key_words(p.name) and _overlap(u, p) > 0.8 for p in pfam)
        if not dup:
            out.append(u)
    return sorted(out, key=lambda d: (d.start, -d.length))


def _key_words(name: str) -> set[str]:
    words = {w for w in re.split(r"[^a-z0-9]+", name.lower()) if len(w) > 2}
    return words - {"domain", "repeat", "family", "protein", "the", "and", "with"}


def _overlap(a: Domain, b: Domain) -> float:
    """Shared length over the longer of the two, so a wider UniProt domain is not swallowed by a Pfam core."""
    inter = min(a.end, b.end) - max(a.start, b.start) + 1
    return max(0, inter) / max(a.length, b.length)


def search_terms(name: str, protein_name: str = "", gene: str = "") -> list[str]:
    """PubMed phrases for a domain name: 'B30.2/SPRY 1' -> "B30.2/SPRY", "B30.2 domain", "SPRY domain".

    Bare acronyms are only searched as "X domain" ("MIR" alone finds microRNA papers), the gene family's own
    name is dropped ("RyR domain" would match every RYR1 paper), and so is the protein's name.
    """
    partner = re.match(r"^Interaction with\s+(.+)$", name, re.I)
    base = re.sub(r"\s+\d+$|\s*;.*$", "", partner[1] if partner else name).strip()
    aliases = re.findall(r"\(([^()]+)\)", base)                      # "Zinc finger, C3HC4 type (RING finger)"
    base = re.sub(r"\s*\([^()]*\)", "", base).strip()

    def acronym(s: str) -> bool:
        return " " not in s and len(s) <= 6

    def family(s: str) -> bool:
        return bool(gene) and s.lower().split()[0].rstrip("0123456789") in gene.lower()

    terms = []
    if partner or (not acronym(base) and not family(base)):
        terms.append(base)                         # "Selectivity filter", "EF-hand", an interaction partner
    for alias in aliases:
        if not family(alias):
            terms.append(alias)                    # "RING finger", "BRCT"
            first = alias.split()[0]
            if acronym(first) and first.isupper():
                terms.append(f"{first} domain")     # "RING domain", "BRCT domain"
    for piece in re.split(r"[/,]", base):
        core = re.sub(r"\b(domain|family|protein|repeat|motif|associated|type)\b", "", piece, flags=re.I).strip(" ,-")
        core = re.sub(r"\s+", " ", core)
        if len(core) < 3 or len(core.split()) > 2 or family(core) or core.lower() in protein_name.lower():
            continue  # long phrases are already searched whole
        terms.append(f"{core} domain")
    seen, out = set(), []
    for term in terms:
        low = term.lower()
        if low not in seen and low not in protein_name.lower():
            seen.add(low)
            out.append(term)
    return out


def _query(gene: str, terms: list[str]) -> str:
    return f"{gene}[tiab] AND (" + " OR ".join(f'"{t}"[tiab]' for t in terms) + ")"


def analyse(gene: str, accession: str, sequence: str, protein_name: str, regions: list[dict],
            ann: Annotation | None, missense: MissenseMap | None, focus_papers: int = 20,
            window: int = 15, approx: "ApproxPosition | None" = None) -> DomainAnalysis:
    notes = []
    try:
        pfam = pfam_domains(accession)
    except SourceError as e:
        pfam = []
        notes.append(f"InterPro/Pfam unavailable ({e}); domains are from UniProt only.")
    domains = _merge(pfam, uniprot_domains(regions, accession))
    pos = ann.protein_pos if ann else None
    if not pos and approx:
        pos = approx.residue
    length = len(sequence)

    # place the variant
    for d in domains:
        d.contains_variant = bool(pos and d.start <= pos <= d.end)
        d.distance = 0 if d.contains_variant or not pos else min(abs(pos - d.start), abs(pos - d.end))
    focus = [d for d in domains if d.contains_variant]
    nearest = None if focus or not pos or not domains else min(domains, key=lambda d: d.distance)

    # ClinVar density per domain
    win_plp, win_blb = [], []
    if missense and missense.variants:
        total_plp = sum(1 for v in missense.variants if v[2] == "P/LP")
        for d in domains:
            d.plp = [c for p, c, k in missense.variants if k == "P/LP" and d.start <= p <= d.end]
            d.blb = [c for p, c, k in missense.variants if k == "B/LB" and d.start <= p <= d.end]
            if total_plp and length:
                d.enrichment = (len(d.plp) / d.length) / (total_plp / length)
        if pos:
            win_plp = [c for p, c, k in missense.variants if k == "P/LP" and abs(p - pos) <= window]
            win_blb = [c for p, c, k in missense.variants if k == "B/LB" and abs(p - pos) <= window]

    # how well studied each domain is, in this gene
    gene_papers, _ = esearch("pubmed", f"{gene}[tiab]", retmax=0)
    by_name: dict[str, tuple[int, str]] = {}
    for d in domains:
        if d.source == "UniProt" and d.accession in ("Transmembrane", "Intramembrane") and not d.contains_variant:
            continue  # helix-by-helix counts add little; the variant's own helix is still searched
        terms = search_terms(d.name, protein_name, gene)
        if not terms:
            continue
        q = _query(gene, terms)
        if q not in by_name:
            try:
                n, _ = esearch("pubmed", q, retmax=0)
            except SourceError:
                continue
            by_name[q] = (n, q)
        d.pubmed_count, d.pubmed_query = by_name[q]
        d.too_general = bool(gene_papers and d.pubmed_count > 0.3 * gene_papers and d.pubmed_count > 50)

    analysis = DomainAnalysis(accession, length, pos, domains, focus, nearest, missense=missense, window=window,
                              window_plp=win_plp, window_blb=win_blb, gene_papers=gene_papers, notes=notes,
                              position_note=approx.how if (approx and pos == approx.residue and not
                                                           (ann and ann.protein_pos)) else "")

    # close reading of the variant's domain(s): papers found three ways
    target = focus or ([nearest] if nearest else [])
    if target:
        lo, hi = min(d.start for d in target), max(d.end for d in target)
        name_terms = list(dict.fromkeys(t for d in target if not d.too_general
                                        for t in search_terms(d.name, protein_name, gene)))
        queries = []
        if name_terms:
            queries.append(("domain name", _query(gene, name_terms), 10))
        changes = list(dict.fromkeys(c for d in target for c in d.plp + d.blb))
        if changes:
            queries.append(("ClinVar variants in the domain", _residue_query(gene, changes[:40]), 15))
        if pos and length:
            queries.append(("region of the protein", _region_query(gene, pos, length), 8))
        ids_found: dict[str, list[str]] = {}
        for label, q, n in queries:
            try:
                count, ids = esearch("pubmed", q, retmax=n, sort="relevance")
            except SourceError:
                continue
            analysis.focus_queries.append((label, q, count))
            for i in ids:
                ids_found.setdefault(i, []).append(label)
        analysis.focus_count = sum(c for _, _, c in analysis.focus_queries)
        analysis.focus_query = " OR ".join(f"({q})" for _, q, _ in analysis.focus_queries)
        arts = fetch_articles(list(ids_found))
        terms = name_terms + [_region_word(pos, length)] if pos and length else name_terms
        region = _region_word(pos, length) if pos and length else ""
        for pmid, found_by in ids_found.items():
            a = arts.get(pmid)
            if not a:
                continue
            text = f"{a.title}. {a.abstract}"
            if "ClinVar variants in the domain" not in found_by:
                words = (name_terms if "domain name" in found_by else []) + ([region] if "region of the protein" in found_by else [])
                if not any(_same_sentence(text, gene, w) for w in words):
                    continue  # mentions the gene and the domain word, but the domain belongs to another protein
            paper = read_paper(a, terms, sequence, lo, hi, ann)
            paper.found_by = found_by
            analysis.focus_papers.append(paper)
            for r in paper.residues:
                analysis.literature_residues.setdefault(r, []).append(pmid)
        rank = {"ClinVar variants in the domain": 0, "domain name": 1, "region of the protein": 2}
        analysis.focus_papers.sort(key=lambda p: (
            not p.names_variant, not p.residues, min(rank.get(f, 3) for f in p.found_by),
            -len(p.residues), -(int(p.article.year) if p.article.year.isdigit() else 0)))
    return analysis


def _residue_query(gene: str, changes: list[str]) -> str:
    """'R614C' -> "R614C" OR "Arg614Cys" (as written in abstracts)."""
    forms = []
    for c in changes:
        m = re.match(r"([A-Z])(\d+)([A-Z*])$", c)
        if not m:
            continue
        forms += [c, f"{AA3.get(m[1], '')}{m[2]}{AA3.get(m[3], '')}"]
    return f"{gene}[tiab] AND (" + " OR ".join(f'"{f}"[tiab]' for f in dict.fromkeys(forms) if f) + ")"


_MODIFIER = r"[- ]?(?:associated|interacting|binding|like|related|c[- ]?termin\w*|n[- ]?termin\w*)\b"


def _same_sentence(text: str, gene: str, word: str) -> bool:
    """A sentence naming the gene itself (not 'BRCA1-associated…' or 'BRCA1 C terminus') and the domain word."""
    w = re.escape(word.lower()).replace("\\-", "[- ]?")
    g = re.escape(gene.lower())
    for s in re.split(r"(?<=[.!?])\s+", text):
        low = s.lower()
        own = [m for m in re.finditer(rf"\b{g}\b", low) if not re.match(_MODIFIER, low[m.end():])]
        if own and re.search(w, low):
            return True
    return False


def _region_word(pos: int, length: int) -> str:
    frac = pos / length
    return "N-terminal" if frac < 0.25 else "C-terminal" if frac > 0.75 else "central"


def _region_query(gene: str, pos: int, length: int) -> str:
    w = _region_word(pos, length)
    phrases = [f"{w} domain", f"{w} region", f"{w} hotspot", f"{w} hot spot"]
    if w != "central":
        phrases.append(f"{w.replace('-', ' ')} domain")
    return f"{gene}[tiab] AND (" + " OR ".join(f'"{p}"[tiab]' for p in phrases) + ")"


def read_paper(a: Article, terms: list[str], sequence: str, lo: int, hi: int, ann: Annotation | None) -> DomainPaper:
    from .literature import _names_residue_change, variant_terms
    text = f"{a.title}. {a.abstract}"
    cats = [name for name, rx in DOMAIN_CATEGORIES if re.search(rx, text, re.I)]
    if any(pt in ("Review", "Systematic Review") for pt in a.pub_types) and "Review" not in cats:
        cats.insert(0, "Review")
    residues = residues_in_range(text, sequence, lo, hi)
    vterms = variant_terms(ann)
    needles = vterms + residues + [_three_letter(r) for r in residues] + terms
    return DomainPaper(a, cats or ["Other"], key_sentence(a.abstract or a.title, needles), residues,
                       _mentions(text, vterms) or _names_residue_change(text.lower(), ann))


def _three_letter(change: str) -> str:
    m = re.match(r"([A-Z])(\d+)(.*)$", change)
    return f"{AA3.get(m[1], '')}{m[2]}{AA3.get(m[3], m[3])}" if m else change


def key_sentence(abstract: str, needles: list[str], limit: int = 320) -> str:
    """The sentence that matters: first one naming any needle (variant, residues, domain), else a conclusion."""
    sentences = [s.strip() for s in re.split(r"(?<=[.!?])\s+(?=[A-Z(])", abstract) if s.strip()]
    hit = ""
    for needle in needles:
        n = needle.lower()
        hit = next((s for s in sentences if n and n in s.lower()), "")
        if hit:
            break
    if not hit:
        hit = next((s for s in sentences if re.search(r"\b(conclu|suggest|demonstrat|reveal|indicat)", s, re.I)), "")
    if len(hit) > limit:
        hit = hit[:limit].rsplit(" ", 1)[0] + "…"
    return hit


def residues_in_range(text: str, sequence: str, lo: int, hi: int) -> list[str]:
    """Residue changes in [lo, hi] whose reference amino acid matches the protein sequence."""
    found = []
    for m in _RESIDUE_RX.finditer(text):
        if m["r3"]:
            ref, pos, alt = _ONE_FROM_THREE.get(m["r3"]), int(m["p3"]), m["a3"] or ""
            alt = {"Ter": "*", "*": "*", "del": "del", "fs": "fs"}.get(alt, _ONE_FROM_THREE.get(alt, ""))
        else:
            ref, pos, alt = m["r1"], int(m["p1"]), m["a1"].replace("X", "*")
        if not ref or not (lo <= pos <= hi) or pos > len(sequence) or sequence[pos - 1] != ref:
            continue
        found.append(f"{ref}{pos}{alt}")
    return list(dict.fromkeys(found))


def _mentions(text: str, terms: list[str]) -> bool:
    low = text.lower()
    return any(re.search(r"(?<![\w.])" + re.escape(t.lower()) + r"(?![\w])", low) for t in terms)
