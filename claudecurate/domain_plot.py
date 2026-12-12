"""A small protein diagram: domains along the protein, the variant marked, ClinVar missense as ticks.

Rendered with matplotlib to PNG bytes in memory (nothing written to disk), so the same picture goes into the
app and the Word report.
"""

from __future__ import annotations

import io
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

from .sources.domains import Domain, DomainAnalysis  # noqa: E402

# Reference categorical palette (dataviz skill), fixed order; families past six fold to grey.
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
OTHER = "#b4b4b4"
BACKBONE = "#e3e3e3"
TEXT = "#191919"
TEXT_2 = "#666666"
PLP, BLB = "#6b6b6b", "#b0b0b0"
NMD_ESCAPE = "#6f4e9c"     # muted purple: outside the domain palette, reads on white
NMD_Y, NMD_H = -1.42, 0.16  # the NMD track, under the domains


def family(d: Domain) -> str:
    name = re.sub(r"\s+\d+$", "", d.name).strip()
    if d.source == "UniProt" and d.accession in ("Transmembrane", "Intramembrane"):
        return "Transmembrane / pore"
    return name


def shown_domains(dm: DomainAnalysis) -> list[Domain]:
    """Pfam domains, plus UniProt features that no Pfam domain already covers (helices, sites, regions)."""
    pfam = [d for d in dm.domains if d.source == "Pfam"]
    extra = [d for d in dm.domains if d.source == "UniProt"
             and not any(min(d.end, p.end) - max(d.start, p.start) > 0.5 * d.length for p in pfam)]
    return sorted(pfam + extra, key=lambda d: d.start)


def _lanes(domains: list[Domain], length: int) -> list[tuple[Domain, int]]:
    """Two lanes: a domain overlapping one already in lane 0 goes to lane 1; a third overlap is dropped."""
    gap = length * 0.004
    ends = [-1.0, -1.0]
    out = []
    for d in domains:
        for lane in (0, 1):
            if d.start > ends[lane] + gap:
                ends[lane] = d.end
                out.append((d, lane))
                break
    return out


def variant_label(ann) -> str:
    """p. if there is a protein change, else the c. change (for intronic / UTR variants)."""
    if not ann:
        return ""
    if ann.hgvsp and ann.protein_pos:
        return ann.hgvsp.split(":")[-1]
    return ann.hgvsc.split(":")[-1] if ann.hgvsc else ""


def render(dm: DomainAnalysis, gene: str, variant_label: str = "", dpi: int = 200) -> bytes:
    length = dm.length or max((d.end for d in dm.domains), default=1)
    placed = _lanes(shown_domains(dm), length)
    two_lanes = any(lane for _, lane in placed)

    fams: list[str] = []
    for d, _ in placed:
        f = family(d)
        if f not in fams:
            fams.append(f)
    colour = {f: (SERIES[i] if i < len(SERIES) else OTHER) for i, f in enumerate(fams)}

    nmd = dm.nmd
    fig, ax = plt.subplots(figsize=(10, (2.5 if two_lanes else 2.1) + (0.3 if nmd else 0)), dpi=dpi)
    fig.patch.set_facecolor("white")
    ax.set_xlim(-length * 0.01, length * 1.01)
    bottom = -1.55 if not nmd else -1.95
    ax.set_ylim(bottom, 2.1 if not two_lanes else 2.4)
    ax.axis("off")

    # NMD track: where a premature stop escapes nonsense-mediated decay (scaled onto the UniProt length)
    if nmd:
        k = length / nmd.protein_length if nmd.protein_length else 1.0
        ax.add_patch(plt.Rectangle((0, NMD_Y), length, NMD_H, facecolor=BACKBONE, edgecolor="none", zorder=2))
        if nmd.start_proximal:
            a, b = nmd.start_proximal
            ax.add_patch(plt.Rectangle(((a - 1) * k, NMD_Y), max((b - a + 1) * k, length * 0.004), NMD_H,
                                       facecolor="white", edgecolor=NMD_ESCAPE, hatch="////", linewidth=0.6,
                                       zorder=3))
        if nmd.escape:
            a, b = nmd.escape
            ax.add_patch(plt.Rectangle(((a - 1) * k, NMD_Y), max((b - a + 1) * k, length * 0.004), NMD_H,
                                       facecolor=NMD_ESCAPE, edgecolor="white", linewidth=0.8, zorder=3))
        ax.text(-length * 0.012, NMD_Y + NMD_H / 2, "NMD escape", ha="right", va="center", fontsize=6.5,
                color=TEXT_2)

    # ClinVar missense ticks: P/LP above, B/LB below the protein
    m = dm.missense
    if m and m.variants:
        plp = [p for p, _, k in m.variants if k == "P/LP" and p <= length]
        blb = [p for p, _, k in m.variants if k == "B/LB" and p <= length]
        ax.vlines(plp, 0.42, 0.72, color=PLP, linewidth=0.6, alpha=0.55)
        ax.vlines(blb, -0.72, -0.42, color=BLB, linewidth=0.6, alpha=0.75)
        ax.text(-length * 0.012, 0.57, f"ClinVar P/LP ({len(plp)})", ha="right", va="center", fontsize=6.5, color=TEXT_2)
        ax.text(-length * 0.012, -0.57, f"ClinVar B/LB ({len(blb)})", ha="right", va="center", fontsize=6.5, color=TEXT_2)

    # backbone
    ax.add_patch(FancyBboxPatch((0, -0.09), length, 0.18, boxstyle="round,pad=0,rounding_size=0.09",
                                linewidth=0, facecolor=BACKBONE, mutation_aspect=1 / (length / 40)))
    # domains: lane 0 on the backbone, lane 1 just below it
    for d, lane in placed:
        y, h = (-0.3, 0.6) if lane == 0 else (-1.05, 0.32)
        c = colour[family(d)]
        edge = TEXT if d.contains_variant else "white"
        ax.add_patch(FancyBboxPatch((d.start, y), d.length, h, boxstyle="round,pad=0,rounding_size=0.06",
                                    linewidth=1.4 if d.contains_variant else 1.0, edgecolor=edge, facecolor=c,
                                    mutation_aspect=1 / (length / 40), zorder=3))

    # the variant
    pos = dm.variant_pos
    if pos:
        top = 1.15
        ax.vlines(pos, -0.32, top, color=TEXT, linewidth=1.6, zorder=5,
                  linestyles="dashed" if dm.approximate else "solid")
        if nmd:  # a faint guide down to the NMD track, so it is clear which region the variant sits in
            ax.vlines(pos, NMD_Y, -0.32, color=TEXT, linewidth=0.7, alpha=0.45, zorder=4, linestyles="dotted")
        ax.plot([pos], [top], marker="o", markersize=7, color=TEXT, markeredgecolor="white", markeredgewidth=1.5,
                zorder=6)
        frac = pos / length
        ha = "left" if frac < 0.15 else "right" if frac > 0.85 else "center"
        label = variant_label or f"residue {pos}"
        if dm.approximate:
            label = f"{variant_label + ' ' if variant_label else ''}≈ residue {pos} (approximate)"
        ax.text(pos, top + 0.22, label, ha=ha, va="bottom", fontsize=8.5, color=TEXT, fontweight="bold", zorder=6)

    # a frameshift's new stop codon lies downstream of the variant: mark it on the NMD track
    if nmd and pos and dm.ptc and dm.ptc != pos:
        k = length / nmd.protein_length if nmd.protein_length else 1.0
        x = min(dm.ptc * k, length)
        ax.plot([x], [NMD_Y + NMD_H / 2], marker="v", markersize=6, color=TEXT, markeredgecolor="white",
                markeredgewidth=1, zorder=6)
        ax.text(x, NMD_Y + NMD_H + 0.06, f"new stop {dm.ptc}", ha="right" if x > length * 0.9 else "center",
                va="bottom", fontsize=6.3, color=TEXT, zorder=6)

    # ends
    ends_y = (-1.42 if not two_lanes else -1.5) if not nmd else -1.82
    ax.text(0, ends_y, "1", ha="left", va="center", fontsize=6.5, color=TEXT_2)
    ax.text(length, ends_y, f"{length} aa", ha="right", va="center", fontsize=6.5, color=TEXT_2)
    ax.set_title(f"{gene} protein domains", loc="left", fontsize=9, color=TEXT, pad=2)

    # legend: one swatch per family, the variant's domains in bold
    in_variant = {family(d) for d in dm.focus}
    keyed = fams[:len(SERIES)]
    rest = fams[len(SERIES):]
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=colour[f], edgecolor="none") for f in keyed]
    labels = [(f[:38] + "…" if len(f) > 39 else f) for f in keyed]
    if rest:  # folded families share one grey key, named only if the variant sits in one
        handles.append(plt.Rectangle((0, 0), 1, 1, facecolor=OTHER, edgecolor="none"))
        hit = [f for f in rest if f in in_variant]
        labels.append(f"Other features ({len(rest)})" + (f", incl. {hit[0][:30]}" if hit else ""))
        keyed = keyed + ["__other__" if not hit else hit[0]]
    if nmd:
        handles.append(plt.Rectangle((0, 0), 1, 1, facecolor=NMD_ESCAPE, edgecolor="none"))
        labels.append("Predicted NMD escape")
        keyed = keyed + ["__nmd__"]
        if nmd.start_proximal:
            handles.append(plt.Rectangle((0, 0), 1, 1, facecolor="white", edgecolor=NMD_ESCAPE, hatch="////",
                                         linewidth=0.6))
            labels.append("Possible escape (re-initiation)")
            keyed = keyed + ["__nmd2__"]
    leg = fig.legend(handles, labels, loc="lower center", ncol=min(4, max(1, len(labels))), fontsize=6.8,
                     frameon=False, handlelength=1.1, handleheight=0.9, columnspacing=1.4,
                     bbox_to_anchor=(0.5, -0.02))
    for text, f in zip(leg.get_texts(), keyed):
        text.set_color(TEXT)
        if f in in_variant:
            text.set_fontweight("bold")
    rows = (len(labels) + 3) // 4
    fig.subplots_adjust(left=0.11, right=0.99, top=0.9, bottom=0.08 + 0.075 * rows)
    fig.set_figheight(fig.get_figheight() + 0.18 * rows)

    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, facecolor="white")
    plt.close(fig)
    return buf.getvalue()
