"""Regions of the protein where a premature stop codon is predicted to escape nonsense-mediated decay (NMD).

Computed from the Ensembl canonical transcript's exon structure (the MANE Select transcript for almost every
gene), one Ensembl request. DECIPHER blocks automated access, so its own NMD-escape track is not read; this uses
the same exon-junction rule that track and the PVS1 decision tree rest on:

* **Predicted escape (3′ rule):** a stop codon in the last exon, or within the last 50 nt of the penultimate
  exon (upstream of the last exon-exon junction), is predicted to escape NMD (Nagy & Maquat 1998, PMID 9601485;
  Abou Tayoun et al. 2018, PMID 30192042).
* **Possible escape (start-proximal):** a stop codon within the first 150 nt of the coding sequence may escape
  NMD by downstream translation re-initiation (Lindeboom et al. 2016, PMID 27618451). Shown separately because
  it is less reliable.

Positions are given in protein residues so they can be drawn on the domain map. A stop codon caused by a
frameshift lies downstream of the variant itself, so the region that matters is where the new stop falls.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

from ..http import get_json

ENSEMBL = "https://rest.ensembl.org"
JUNCTION_NT = 50          # nt upstream of the last exon-exon junction that still escape
START_PROXIMAL_NT = 150   # first coding nt where re-initiation may rescue the transcript
REFS = "Nagy & Maquat 1998 (PMID 9601485); Abou Tayoun 2018 (PMID 30192042); Lindeboom 2016 (PMID 27618451)"


@dataclass
class NmdRegions:
    transcript: str
    protein_length: int                       # from the transcript's coding sequence
    escape: tuple[int, int] | None            # residues predicted to escape NMD (3′ rule)
    start_proximal: tuple[int, int] | None    # residues that may escape by re-initiation
    exons: int = 0
    notes: list[str] = field(default_factory=list)

    def where(self, residue: int | None) -> str:
        """Which region a stop codon at this residue falls in, in words."""
        if residue is None:
            return ""
        if self.escape and self.escape[0] <= residue <= self.escape[1]:
            return "in the region predicted to escape NMD (last exon or last 50 nt of the penultimate exon)"
        if self.start_proximal and self.start_proximal[0] <= residue <= self.start_proximal[1]:
            return "in the start-proximal region (first 150 coding nt), where NMD may be escaped by re-initiation"
        return "in the region predicted to undergo NMD"

    @property
    def summary(self) -> str:
        parts = [f"{self.transcript} ({self.exons} exons, {self.protein_length} aa)"]
        if self.escape:
            parts.append(f"predicted NMD escape: residues {self.escape[0]}–{self.escape[1]}")
        else:
            parts.append("no 3′ NMD-escape region within the coding sequence")
        if self.start_proximal:
            parts.append(f"possible escape by re-initiation: residues {self.start_proximal[0]}–{self.start_proximal[1]}")
        return "; ".join(parts)


def regions_from_exons(exons: list[tuple[int, int]], cds_start: int, cds_end: int, strand: int,
                       transcript: str = "") -> NmdRegions | None:
    """NMD regions from a transcript's exons (genomic, 1-based inclusive) and its coding start and end."""
    exons = sorted(exons, reverse=strand < 0)          # 5′ → 3′ along the transcript
    if not exons:
        return None

    def mrna(pos: int) -> int | None:
        """Position along the spliced transcript (1-based) of a genomic base inside an exon."""
        off = 0
        for s, e in exons:
            if s <= pos <= e:
                return off + ((pos - s) if strand > 0 else (e - pos)) + 1
            off += e - s + 1
        return None

    first, last = (cds_start, cds_end) if strand > 0 else (cds_end, cds_start)  # first / last coding base
    m_first, m_last = mrna(first), mrna(last)
    if m_first is None or m_last is None:
        return None
    cds_len = m_last - m_first + 1
    aa = cds_len // 3 - 1                               # stop codon excluded
    if aa < 1:
        return None

    def residue(m: int) -> int:                         # transcript position → residue
        return min(max(math.ceil((m - m_first + 1) / 3), 1), aa)

    escape = None
    if len(exons) == 1:
        escape = (1, aa)                                # no junction: no NMD
    else:
        last_junction = sum(e - s + 1 for s, e in exons[:-1])   # transcript position of the last junction
        cut = last_junction - JUNCTION_NT + 1                    # first base that escapes
        if cut <= m_last:
            # the first codon lying wholly within the last 50 nt before the junction, or anything after it
            first = math.ceil((cut - m_first) / 3) + 1 if cut > m_first else 1
            escape = (min(first, aa), aa)
    start = (1, min(START_PROXIMAL_NT // 3, aa))
    if escape and start[1] >= escape[0]:                # tiny gene: the 3′ rule already covers it
        start = (1, escape[0] - 1) if escape[0] > 1 else None
    return NmdRegions(transcript, aa, escape, start, exons=len(exons))


def nmd_regions(gene: str, refseq: str | None = None) -> NmdRegions | None:
    """NMD regions on the transcript the curation uses (one Ensembl request).

    Picks the Ensembl transcript whose MANE RefSeq match is `refseq` (the transcript VEP annotated), else the
    MANE Select transcript, else Ensembl's canonical one.
    """
    d = get_json(f"{ENSEMBL}/lookup/symbol/homo_sapiens/{gene}",
                 {"expand": 1, "mane": 1, "content-type": "application/json"})
    coding = [t for t in d.get("Transcript", []) if t.get("Translation")]

    def mane(t, kind=None, ref=None):
        return any((kind is None or m.get("type") == kind) and
                   (ref is None or str(m.get("refseq_match", "")).split(".")[0] == ref.split(".")[0])
                   for m in t.get("MANE") or [])

    tx = (next((t for t in coding if refseq and mane(t, ref=refseq)), None)
          or next((t for t in coding if mane(t, "MANE_Select")), None)
          or next((t for t in coding if t.get("is_canonical")), None))
    if not tx:
        return None
    tl = tx["Translation"]
    r = regions_from_exons([(e["start"], e["end"]) for e in tx["Exon"]], tl["start"], tl["end"], tx["strand"],
                           transcript=tx["id"])
    if r:
        m = next((m for m in tx.get("MANE") or []), None)
        if m:
            r.transcript = f"{tx['id']} / {m.get('refseq_match')} ({m.get('type', '').replace('_', ' ')})"
    return r


_FS = re.compile(r"fs(?:Ter|\*)(\d+)")


def ptc_residue(ann) -> int | None:
    """The residue of the premature stop codon: the variant itself for a nonsense change, and for a frameshift
    the new stop that HGVS gives (p.Arg614fsTer12 -> 614 + 12 - 1 = 625). None for anything else."""
    if not ann or not ann.protein_pos:
        return None
    cons = set(ann.consequences)
    if "stop_gained" in cons:
        return ann.protein_pos
    if "frameshift_variant" in cons:
        m = _FS.search(ann.hgvsp or "")
        return ann.protein_pos + int(m.group(1)) - 1 if m else None
    return None
