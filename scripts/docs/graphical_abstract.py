#!/usr/bin/env python
"""Cell Press style graphical abstract for the final report.

Built to the Cell Press artboard spec: 4 x 4 in at 300 dpi = 1200 x 1200 px,
one single panel read top to bottom, no text larger than 12 pt or smaller than
5 pt, headings 8 pt, labels 6 pt, annotations 5 pt, lines no thinner than 1 pt,
arrow heads equilateral and of constant size, no boxes, no axes, no vertical
text, colourblind-safe muted colours of similar luminance.

    envs/chromatin-venv/bin/python scripts/docs/graphical_abstract.py
"""

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle, Arc

SANS = "Liberation Sans"          # metric-compatible with Arial
matplotlib.rcParams["font.family"] = SANS
matplotlib.rcParams["pdf.fonttype"] = 42

INK   = "#333333"                 # dark grey body text, "classy"
MUTED = "#8C8C8C"                 # annotation grey
FAINT = "#BFBFBF"                 # section labels, baselines
RULE  = "#DDDDDD"
TEAL  = "#2F7B8C"                 # between guides  (other)
OCHRE = "#B3862F"                 # within one guide (same)
RUST  = "#A8513C"                 # the guide's own share
PALE  = "#E4E4E4"                 # the gene's share

H, LBL, ANN, TAG = 8, 6, 5, 5     # heading, label, annotation, section tag


def arrow(ax, a, b, color=INK, lw=1.0, scale=5.0, style="-|>"):
    ax.add_patch(FancyArrowPatch(
        a, b, arrowstyle="%s,head_length=%.2f,head_width=%.2f" % (style, 0.38, 0.33),
        mutation_scale=scale * 2.4, lw=lw, color=color,
        shrinkA=0, shrinkB=0, joinstyle="miter", capstyle="butt"))


def tag(ax, y, text):
    ax.text(0.055, y, text, fontsize=TAG, color=FAINT, weight="bold",
            ha="left", va="center")


def main(out):
    fig = plt.figure(figsize=(4, 4), dpi=300)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    # ------------------------------------------------ 1. the question
    tag(ax, 0.962, "T H E   Q U E S T I O N")
    ax.text(0.055, 0.918, "Perturb-seq pools four guide RNAs into one gene response.",
            fontsize=H, color=INK, ha="left", va="center")
    ax.text(0.055, 0.880, "How much of it belongs to the gene, and how much to one guide?",
            fontsize=H, color=INK, ha="left", va="center")

    # promoter schematic: four guides crowded at one transcription start
    y0 = 0.788
    ax.plot([0.075, 0.185], [y0, y0], lw=1.0, color=FAINT, solid_capstyle="butt")
    ax.add_patch(Rectangle((0.185, y0 - 0.010), 0.145, 0.020,
                           facecolor=PALE, edgecolor="none"))
    ax.text(0.2575, y0, "target gene", fontsize=ANN, color=MUTED,
            ha="center", va="center")
    # the transcription start: one elbow, one head
    ax.plot([0.174, 0.174], [y0 + 0.006, y0 + 0.042], lw=1.0, color=MUTED,
            solid_capstyle="butt")
    arrow(ax, (0.174, y0 + 0.042), (0.212, y0 + 0.042), color=MUTED, lw=1.0, scale=3.0)
    ax.text(0.164, y0 + 0.042, "TSS", fontsize=ANN, color=MUTED,
            ha="right", va="center")
    for i in range(4):
        x = 0.178 + i * 0.0075
        ax.plot([x, x], [y0 - 0.032, y0 - 0.008], lw=1.2, color=TEAL,
                solid_capstyle="butt")
    ax.plot([0.176, 0.202], [y0 - 0.040, y0 - 0.040], lw=1.0, color=FAINT)
    ax.text(0.189, y0 - 0.064, "four guides, a median 32.5 bp apart",
            fontsize=ANN, color=MUTED, ha="center", va="center")

    arrow(ax, (0.372, y0), (0.436, y0), color=INK, lw=1.2, scale=5.0)
    ax.text(0.404, y0 + 0.024, "pooled", fontsize=ANN, color=MUTED,
            ha="center", va="center", style="italic")

    prof = [.30, .62, .18, .74, .40, .25, .55, .88, .33, .20, .48, .70, .26, .58, .36]
    for i, v in enumerate(prof):
        x = 0.478 + i * 0.0145
        ax.plot([x, x], [y0 - 0.034, y0 - 0.034 + v * 0.068], lw=1.1,
                color=PALE if i % 3 else FAINT, solid_capstyle="butt")
    ax.text(0.580, y0 + 0.054, "one \u201cgene response\u201d", fontsize=LBL,
            color=INK, ha="center", va="center")
    ax.text(0.580, y0 - 0.064, "used to train virtual-cell models",
            fontsize=ANN, color=MUTED, ha="center", va="center", style="italic")

    ax.plot([0.055, 0.945], [0.706, 0.706], lw=1.0, color=RULE)

    # ------------------------------------------------ 2. the yardstick
    tag(ax, 0.670, "T H E   Y A R D S T I C K")
    ax.text(0.055, 0.626, "Judge two guides not against zero, but against how well",
            fontsize=H, color=INK, ha="left", va="center")
    ax.text(0.055, 0.588, "one guide reproduces itself from its own cells.",
            fontsize=H, color=INK, ha="left", va="center")

    ox, oy = 0.120, 0.448
    ax.plot([ox], [oy], marker="o", ms=2.6, color=INK, zorder=5)
    ax.text(ox, oy - 0.022, "controls", fontsize=ANN, color=MUTED,
            ha="center", va="top")
    arrow(ax, (ox, oy), (ox + 0.148, oy + 0.091), color=OCHRE, lw=1.2, scale=4.2)
    arrow(ax, (ox, oy), (ox + 0.163, oy + 0.062), color=OCHRE, lw=1.2, scale=4.2)
    arrow(ax, (ox, oy), (ox + 0.160, oy - 0.071), color=TEAL, lw=1.2, scale=4.2)
    # one arc at a single radius, split where the guides change: the small
    # ochre piece is one guide against itself, the long teal piece is the
    # angle to a different guide
    ax.add_patch(Arc((ox, oy), 0.400, 0.400, theta1=20.8, theta2=31.6,
                     lw=1.2, color=OCHRE))
    ax.add_patch(Arc((ox, oy), 0.400, 0.400, theta1=-23.9, theta2=20.3,
                     lw=1.2, color=TEAL))
    ax.text(0.345, 0.565, "same", fontsize=LBL, color=OCHRE, ha="left", va="center")
    ax.text(0.345, 0.542, "one guide, two cell samples", fontsize=ANN,
            color=MUTED, ha="left", va="center", style="italic")
    ax.text(0.352, 0.432, "other", fontsize=LBL, color=TEAL, ha="left", va="center")
    ax.text(0.352, 0.409, "two guides of one gene", fontsize=ANN,
            color=MUTED, ha="left", va="center", style="italic")

    ax.text(0.655, 0.500, "E  =  other  \u2212  same", fontsize=H, color=INK,
            ha="left", va="center")
    ax.text(0.655, 0.470, "the excess left once sampling", fontsize=ANN,
            color=MUTED, ha="left", va="center")
    ax.text(0.655, 0.449, "noise is subtracted", fontsize=ANN,
            color=MUTED, ha="left", va="center")
    ax.text(0.655, 0.410, "reagent share  =  E / other", fontsize=LBL,
            color=INK, ha="left", va="center")
    ax.text(0.655, 0.381, "distance is 1 \u2212 cosine over 50", fontsize=ANN,
            color=MUTED, ha="left", va="center", style="italic")
    ax.text(0.655, 0.360, "programmes, 60 + 60 cells", fontsize=ANN,
            color=MUTED, ha="left", va="center", style="italic")

    ax.plot([0.055, 0.945], [0.330, 0.330], lw=1.0, color=RULE)

    # ------------------------------------------------ 3. the finding
    tag(ax, 0.294, "W H A T   W E   F O U N D")
    ax.text(0.055, 0.250, "A median 13% of the between-guide distance is reagent, not noise.",
            fontsize=H, color=INK, ha="left", va="center")

    x0, wbar, hbar = 0.215, 0.500, 0.028
    ax.text(x0 + wbar * 0.55, 0.214, "the gene", fontsize=ANN, color=MUTED,
            ha="center", va="center")
    ax.text(x0 + wbar + 0.012, 0.214, "the guide", fontsize=ANN, color=RUST,
            ha="left", va="center")
    for yb, share, name, note in [
            (0.183, 0.131, "CRISPRi", "16 genes, 4 guides each"),
            (0.139, 0.015, "CRISPRko", "the same cells, the same laboratory")]:
        ax.add_patch(Rectangle((x0, yb - hbar / 2), wbar * (1 - share), hbar,
                               facecolor=PALE, edgecolor="none"))
        ax.add_patch(Rectangle((x0 + wbar * (1 - share), yb - hbar / 2),
                               wbar * share, hbar, facecolor=RUST, edgecolor="none"))
        ax.text(x0 - 0.012, yb, name, fontsize=LBL, color=INK, ha="right", va="center")
        ax.text(x0 + wbar + 0.012, yb, "%.1f%%" % (share * 100), fontsize=LBL,
                color=RUST, ha="left", va="center")
        ax.text(x0 + 0.010, yb, note, fontsize=ANN, color=MUTED,
                ha="left", va="center", style="italic")
    ax.text(x0, 0.106, "paired Wilcoxon p = 0.0005 over the 12 genes measured both ways",
            fontsize=ANN, color=MUTED, ha="left", va="center", style="italic")

    arrow(ax, (0.072, 0.062), (0.072, 0.086), color=RUST, lw=1.1, scale=3.2)
    ax.text(0.092, 0.080, "Doubling the cells lowers the noise floor",
            fontsize=ANN, color=INK, ha="left", va="center")
    ax.text(0.092, 0.059, "but not E, so the share grows to 20%.",
            fontsize=ANN, color=INK, ha="left", va="center")
    ax.plot([0.500, 0.500], [0.054, 0.090], lw=1.0, color=RULE)
    ax.text(0.527, 0.080, "Nothing predicts which guide differs: of",
            fontsize=ANN, color=INK, ha="left", va="center")
    ax.text(0.527, 0.059, "502 factors a median of zero tell them apart.",
            fontsize=ANN, color=INK, ha="left", va="center")

    ax.text(0.5, 0.022, "Report per-guide responses alongside the pooled gene label.",
            fontsize=H, color=INK, ha="center", va="center")

    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    here = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    main(os.path.join(here, "docs", "fig", "graphical_abstract.png"))
