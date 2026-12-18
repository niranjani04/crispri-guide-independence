#!/usr/bin/env python
"""Graphical abstract for the final report.

Drawn in the visual language of the authors' own figures (Nat. Commun. 16, 9885,
2025; Chem. Sci. 16, 17184, 2025): ruled panel boxes with bold (a) (b) (c)
letters, dashed sub-groups, saturated fills with dark outlines, dimension
arrows, a labelled colour bar, framed axes with ticks, and a key strip.

Sizing follows the Cell Press artboard: 4 x 4 in at 300 dpi = 1200 x 1200 px,
nothing above 12 pt or below 5 pt, lines at least 1 pt.

Every number is read from the committed result tables:
  results/chromatin/guide_tss_annotation.csv          guide coordinates
  results/responses/per_guide_programme_vectors.csv   per-guide knockdown
  results/responses/pairwise_agreement_60_60.csv      same / other / E

    envs/chromatin-venv/bin/python scripts/docs/graphical_abstract.py
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle, Wedge, FancyBboxPatch
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable

SANS = "Liberation Sans"
matplotlib.rcParams.update({
    "font.family": SANS, "pdf.fonttype": 42,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 2.4, "ytick.major.size": 2.4,
})

INK, GREY, FAINT = "#1A1A1A", "#5A5A5A", "#9A9A9A"
BLUE, RED = "#1F5FA9", "#C0392B"
LBLUE, LRED, BAND = "#D6E4F5", "#FADBD8", "#F2F2F2"
WSAME, WOTHER = "#ECECEC", "#C4C4C4"   # the two wedges of (b)
# Red and blue are reserved for CRISPRi and CRISPR knockout. Knockdown in
# (a) is a quantity, not a category, so it gets a neutral ramp.
CMAP = LinearSegmentedColormap.from_list("kd", ["#F5F5F5", "#9A9A9A", "#262626"])

H, LB, AN = 7, 6, 5          # heading, label, annotation


TITLES = []


def panel(bg, x, y, w, h, letter, title):
    bg.add_patch(Rectangle((x, y), w, h, facecolor="white", edgecolor=INK,
                           lw=0.8, zorder=1))
    bg.text(x + 0.012, y + h - 0.016, "(%s)" % letter, fontsize=H, weight="bold",
            color=INK, ha="left", va="top", zorder=4)
    art = bg.text(x + 0.047, y + h - 0.016, title, fontsize=H, weight="bold",
                  color=INK, ha="left", va="top", zorder=4)
    TITLES.append((bg, art, y + h - 0.038))


def rule_titles(fig):
    """Underline each panel title to its measured width. Estimating the width
    from the character count left the rule short of the end of the title."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    for bg, art, yline in TITLES:
        b = art.get_window_extent(renderer=r)
        x0, _ = inv.transform((b.x0, b.y0))
        x1, _ = inv.transform((b.x1, b.y1))
        bg.plot([x0, x1], [yline, yline], lw=0.8, color=INK, zorder=4)


def check_bounds(fig, pad=8):
    """Report any text that runs off the canvas. Drawn text is laid out by the
    renderer, so this is the only reliable way to catch an overflow."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    w, h = fig.get_size_inches() * fig.dpi
    bad = []
    for ax in fig.axes:
        items = list(ax.texts)
        if not ax.axison:
            for item in items:
                b = item.get_window_extent(renderer=r)
                if b.x0 < pad or b.x1 > w - pad or b.y0 < pad or b.y1 > h - pad:
                    bad.append((item.get_text()[:48].replace("\n", " / "),
                                round(b.x0), round(b.x1)))
            continue
        if ax.get_xlabel():
            items.append(ax.xaxis.label)
        if ax.get_ylabel():
            items.append(ax.yaxis.label)
        items += [lb for lb in ax.get_xticklabels() + ax.get_yticklabels()
                  if lb.get_text()]
        for item in items:
            b = item.get_window_extent(renderer=r)
            if b.x0 < pad or b.x1 > w - pad or b.y0 < pad or b.y1 > h - pad:
                bad.append((item.get_text()[:48].replace("\n", " / "),
                            round(b.x0), round(b.x1)))
    if bad:
        print("WARNING  %d text item(s) cross the canvas edge:" % len(bad))
        for s, x0, x1 in bad:
            print("   x %d-%d  %r" % (x0, x1, s))
    else:
        print("bounds check: no text crosses the canvas edge")
    return bad


def load():
    here = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    t = pd.read_csv(os.path.join(here, "results/chromatin/guide_tss_annotation.csv"))
    t["spacer"] = t["Guide"].str.split("_").str[-1]
    g = t[t["target_gene_label"] == "PDHA1"][["spacer", "start", "end",
                                              "nearest_target_tss_pos"]]
    v = pd.read_csv(os.path.join(here, "results/responses/per_guide_programme_vectors.csv"))
    v = v[v["target_gene"] == "PDHA1"][["spacer", "target_log2_ratio_vs_calibration"]]
    g = g.merge(v, on="spacer")
    tss = g["nearest_target_tss_pos"].iloc[0]
    g["x0"] = g["start"] - tss
    g["x1"] = g["end"] - tss
    g = g.sort_values("x0").reset_index(drop=True)

    p = pd.read_csv(os.path.join(here, "results/responses/pairwise_agreement_60_60.csv"))
    out = {}
    for mod in ("crispri", "crisprko"):
        d0 = p[(p["modality"] == mod) & (p["n_guides_in_target"] == 4)]
        rows = []
        for name, d in d0.groupby("target_gene"):
            s = pd.concat([d[["spacer_a", "same_a_mean"]].rename(
                               columns={"spacer_a": "g", "same_a_mean": "s"}),
                           d[["spacer_b", "same_b_mean"]].rename(
                               columns={"spacer_b": "g", "same_b_mean": "s"})])
            rows.append((name, s.groupby("g")["s"].first().mean(),
                         d["other_mean"].mean(), d["excess_mean"].mean()))
        r = pd.DataFrame(rows, columns=["target", "same", "other", "E"])
        r["share"] = 100 * r["E"] / r["other"]
        out[mod] = r
    return here, g, out


def main():
    here, g, agr = load()
    ci, ko = agr["crispri"], agr["crisprko"]
    dec = ci[ci["same"] <= 0.75].sort_values("share", ascending=False).reset_index(drop=True)
    kod = ko[ko["same"] <= 0.75]

    fig = plt.figure(figsize=(4, 4), dpi=300)
    bg = fig.add_axes([0, 0, 1, 1]); bg.set_xlim(0, 1); bg.set_ylim(0, 1); bg.axis("off")
    bg.add_patch(Rectangle((0.012, 0.012), 0.976, 0.976, facecolor="none",
                           edgecolor=FAINT, lw=0.8))
    bg.text(0.5, 0.965, "How much of a pooled Perturb-seq gene response "
                        "belongs to the guide?",
            fontsize=H + 1, weight="bold", color=INK, ha="center", va="center")

    # ---------------------------------------------------------------- (a)
    panel(bg, 0.030, 0.620, 0.940, 0.312, "a",
          "Four guides, one promoter, four different knockdowns")
    bg.text(0.077, 0.878, "the two pairs are single-nucleotide frame shifts, yet a "
                          "1 bp shift moves the knockdown by up to 0.55 log\u2082",
            fontsize=AN, color=GREY, ha="left", va="center")
    ax = fig.add_axes([0.140, 0.668, 0.620, 0.168])
    kd = g["target_log2_ratio_vs_calibration"].values
    norm = Normalize(vmin=2.0, vmax=3.8)      # on |knockdown|: deeper = darker
    ax.plot([-22, 52], [4.45, 4.45], lw=1.0, color=INK, solid_capstyle="butt")
    ax.plot([0, 0], [4.45, 5.05], lw=1.0, color=INK, solid_capstyle="butt")
    ax.add_patch(FancyArrowPatch((0, 5.05), (10, 5.05),
                                 arrowstyle="-|>,head_length=0.40,head_width=0.32",
                                 mutation_scale=8, lw=1.0, color=INK,
                                 shrinkA=0, shrinkB=0))
    ax.text(12, 5.05, "PDHA1 transcription start", fontsize=AN, color=INK,
            ha="left", va="center")
    for i in range(len(g)):
        y = 3 - i
        ax.add_patch(Rectangle((g["x0"][i], y - 0.30), g["x1"][i] - g["x0"][i], 0.60,
                               facecolor=CMAP(norm(-kd[i])), edgecolor=INK, lw=0.6))
        ax.text(-20.5, y, "g%d" % (i + 1), fontsize=AN, color=INK,
                ha="left", va="center")
        ax.text(44.0, y, "%.2f" % kd[i], fontsize=AN, color=INK,
                ha="left", va="center")
    mids = ((g["x0"] + g["x1"]) / 2.0).values
    ax.annotate("", xy=(mids.min(), -1.00), xytext=(mids.max(), -1.00),
                arrowprops=dict(arrowstyle="<|-|>,head_length=0.40,head_width=0.32",
                                mutation_scale=7, lw=0.9, color=INK,
                                shrinkA=0, shrinkB=0))
    ax.text(mids.mean(), -1.62, "30 bp", fontsize=AN, weight="bold", color=INK,
            ha="center", va="center")
    ax.set_xlim(-22, 52); ax.set_ylim(-2.1, 5.5)
    ax.set_yticks([]); ax.set_xticks([-20, 0, 20, 40])
    ax.tick_params(labelsize=AN, pad=1.5)
    ax.set_xlabel("position relative to the transcription start (bp)",
                  fontsize=AN, labelpad=1.0)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)

    cax = fig.add_axes([0.812, 0.690, 0.015, 0.118])
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=CMAP), cax=cax)
    cax.invert_yaxis()                      # deeper knockdown at the top
    cb.outline.set_linewidth(0.8)
    cb.set_ticks([2.5, 3.0, 3.5])
    cb.ax.set_yticklabels(["\u22122.5", "\u22123.0", "\u22123.5"])
    cb.ax.tick_params(labelsize=AN, pad=1.2, width=0.8, length=2.0)
    bg.text(0.820, 0.828, "log\u2082", fontsize=AN, color=INK,
            ha="center", va="bottom")
    bg.text(0.820, 0.812, "knockdown", fontsize=AN, color=INK,
            ha="center", va="bottom")

    # ---------------------------------------------------------------- (b)
    panel(bg, 0.030, 0.162, 0.455, 0.440, "b", "The yardstick")
    bx = fig.add_axes([0.030, 0.162, 0.455, 0.378]); bx.set_xlim(0, 1)
    bx.set_ylim(0, 1); bx.axis("off")
    ox, oy = 0.17, 0.47
    bx.add_patch(Wedge((ox, oy), 0.60, 22, 48, width=0.60, facecolor=WSAME,
                       edgecolor="none", zorder=1))
    bx.add_patch(Wedge((ox, oy), 0.60, -28, 22, width=0.60, facecolor=WOTHER,
                       edgecolor="none", zorder=1))
    for ang, col in ((48, INK), (22, INK), (-28, INK)):
        a = np.deg2rad(ang)
        bx.add_patch(FancyArrowPatch((ox, oy), (ox + 0.56 * np.cos(a),
                                                oy + 0.56 * np.sin(a)),
                                     arrowstyle="-|>,head_length=0.40,head_width=0.32",
                                     mutation_scale=9, lw=1.2, color=col,
                                     shrinkA=0, shrinkB=0, zorder=3))
    bx.plot([ox], [oy], marker="o", ms=3.4, color=INK, zorder=4)
    bx.text(ox - 0.01, oy - 0.07, "control\ncells", fontsize=AN, color=INK,
            ha="center", va="top", linespacing=1.1)
    for x, y, word, gloss in (
            (0.620, 0.92, "same", "one guide,\ntwo cell samples"),
            (0.700, 0.37, "other", "two guides of\nthe same gene")):
        bx.text(x, y, word, fontsize=LB, weight="bold", color=INK,
                ha="left", va="center")
        bx.text(x, y - 0.075, gloss, fontsize=AN, color=GREY,
                ha="left", va="center", linespacing=1.15)
    bx.add_patch(FancyBboxPatch((0.060, 0.030), 0.880, 0.135,
                                boxstyle="round,pad=0.010,rounding_size=0.02",
                                facecolor="white", edgecolor=INK, lw=0.8,
                                linestyle=(0, (3, 2))))
    bx.text(0.5, 0.128, "E  =  other  \u2212  same", fontsize=LB + 1,
            weight="bold", color=INK, ha="center", va="center")
    bx.text(0.5, 0.066, "reagent share  =  E / other", fontsize=AN,
            color=INK, ha="center", va="center")

    # ---------------------------------------------------------------- (c)
    panel(bg, 0.515, 0.162, 0.455, 0.440, "c", "What belongs to the reagent")
    cx = fig.add_axes([0.632, 0.276, 0.288, 0.234])
    names = list(dec["target"]) + ["CRISPRko"]
    vals = list(dec["share"]) + [float(kod["share"].median())]
    cols = [RED] * len(dec) + [BLUE]
    ypos = np.arange(len(names))[::-1]
    cx.barh(ypos, vals, height=0.60, color=cols, edgecolor=INK, lw=0.6, zorder=3)
    med = float(dec["share"].median())
    cx.axvline(med, lw=0.9, color=INK, ls=(0, (3, 2)), zorder=4)
    cx.set_ylim(-0.65, 4.95)
    cx.text(med + 1.2, 4.62, "median %.1f%%" % med, fontsize=AN,
            color=INK, ha="left", va="center")
    for y, v in zip(ypos, vals):
        cx.text(v + 1.0, y, "%.1f" % v, fontsize=AN, color=INK,
                ha="left", va="center")
    cx.set_yticks(ypos); cx.set_yticklabels(names, fontsize=AN)
    cx.set_xlim(0, 44); cx.set_xticks([0, 10, 20, 30, 40])
    cx.tick_params(labelsize=AN, pad=1.5)
    cx.set_xlabel("reagent share, E / other (%)", fontsize=AN, labelpad=1.0)
    for s in ("top", "right"):
        cx.spines[s].set_visible(False)
    bg.text(0.534, 0.192, "The four targets precise enough to decide, plus\n"
                          "the same measurement on knockout, the same cells.",
            fontsize=AN, color=GREY, ha="left", va="center", linespacing=1.3)

    # ---------------------------------------------------------------- key
    bg.add_patch(Rectangle((0.030, 0.104), 0.940, 0.046, facecolor=BAND,
                           edgecolor=INK, lw=0.8))
    bg.add_patch(Rectangle((0.044, 0.120), 0.015, 0.013, facecolor=RED,
                           edgecolor=INK, lw=0.6))
    bg.text(0.066, 0.1265, "CRISPRi", fontsize=AN, color=INK, ha="left", va="center")
    bg.add_patch(Rectangle((0.152, 0.120), 0.015, 0.013, facecolor=BLUE,
                           edgecolor=INK, lw=0.6))
    bg.text(0.174, 0.1265, "CRISPR knockout", fontsize=AN, color=INK,
            ha="left", va="center")
    bg.text(0.352, 0.1265, "16 genes \u00d7 4 guides \u00b7 K562 day 14 \u00b7 "
                           "60 + 60 cells per guide",
            fontsize=AN, color=GREY, ha="left", va="center")

    bg.add_patch(Rectangle((0.030, 0.026), 0.940, 0.068, facecolor=INK,
                           edgecolor=INK, lw=0.8))
    bg.text(0.5, 0.074, "Guides of one gene are not replicates.",
            fontsize=H, weight="bold", color="white", ha="center", va="center")
    bg.text(0.5, 0.045, "Report the per-guide responses, not only the pooled label.",
            fontsize=LB, color="white", ha="center", va="center")

    rule_titles(fig)
    check_bounds(fig)
    out = os.path.join(here, "docs", "fig", "graphical_abstract.png")
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    print("wrote", out)
    print("PDHA1 spacers (bp from TSS, log2 KD):",
          [(int(a), int(b), round(k, 2)) for a, b, k in zip(g["x0"], g["x1"], kd)])
    print("decidable:", dict(zip(dec["target"], dec["share"].round(1))),
          "| median %.1f | CRISPRko %.1f" % (med, float(kod["share"].median())))


if __name__ == "__main__":
    main()
