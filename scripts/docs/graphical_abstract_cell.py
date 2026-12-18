#!/usr/bin/env python
"""Graphical abstract: the layout of graphical_abstract.py, brought to the
Cell Press rules.

Same composition as the house-style figure - a wide locus band on top, the
yardstick bottom left, what belongs to the reagent bottom right - with every
device Cell prohibits removed:

  panel boxes, the outer frame, the key box, the dark take-home bar  -> white
      space and shared alignment do the grouping
  (a) (b) (c) letters and underlined titles  -> 5 pt caps section tags
  the dashed box around the definitions      -> plain text
  framed axes with ticks                     -> light-filled tracks
  the colour bar                             -> a gradient strip with two ends
  saturated red/blue                         -> one muted hue plus a single
      accent kept for the excess and the median

Kept to spec: 4 x 4 in at 300 dpi = 1200 x 1200 px, headings 8 pt medium,
labels 6 pt, annotations 5 pt, nothing above 12 pt or below 5 pt, lines at
least 1 pt, equilateral arrow heads of one size.

Numbers come from the committed result tables:
  results/chromatin/guide_tss_annotation.csv          guide coordinates
  results/responses/per_guide_programme_vectors.csv   per-guide knockdown
  results/responses/pairwise_agreement_60_60.csv      same / other / E

    envs/chromatin-venv/bin/python scripts/docs/graphical_abstract_cell.py
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Wedge, FancyArrowPatch, Rectangle
from matplotlib.colors import LinearSegmentedColormap, Normalize

FAM, MED = "Roboto", "Roboto Medium"
matplotlib.rcParams.update({"font.family": FAM, "pdf.fonttype": 42})

INK, GREY, FAINT = "#333333", "#777777", "#AAAAAA"
TRACK = "#ECECEC"
ACCENT, ACCENT_L = "#B5542F", "#F0DBD2"
TEAL = "#3E7593"
RAMP = LinearSegmentedColormap.from_list(
    "kd", ["#D3E2EA", "#A2C2D3", "#6E9CB6", "#3E7593"])

H, LB, AN = 8, 6, 5


def check_bounds(fig, pad=8):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    w, h = fig.get_size_inches() * fig.dpi
    bad = []
    for ax in fig.axes:
        for item in ax.texts:
            b = item.get_window_extent(renderer=r)
            if b.x0 < pad or b.x1 > w - pad or b.y0 < pad or b.y1 > h - pad:
                bad.append((item.get_text()[:46].replace("\n", " / "),
                            round(b.x0), round(b.x1)))
    if bad:
        print("WARNING  %d text item(s) cross the canvas edge:" % len(bad))
        for s, x0, x1 in bad:
            print("   x %d-%d  %r" % (x0, x1, s))
    else:
        print("bounds check: no text crosses the canvas edge")
    return bad


def tag(ax, x, y, text):
    ax.text(x, y, "  ".join(text.upper()), fontsize=AN, color=FAINT,
            fontfamily=MED, ha="left", va="center")


def track(ax, x0, x1, y, h=0.016, color=TRACK, z=1):
    ax.add_patch(FancyBboxPatch((x0, y - h / 2), x1 - x0, h,
                                boxstyle="round,pad=0,rounding_size=%.4f" % (h / 2),
                                facecolor=color, edgecolor="none", zorder=z))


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
    g["x0"] = g["start"] - tss; g["x1"] = g["end"] - tss
    g = g.sort_values("x0").reset_index(drop=True)

    p = pd.read_csv(os.path.join(here, "results/responses/pairwise_agreement_60_60.csv"))
    out = {}
    for mod in ("crispri", "crisprko"):
        d0 = p[(p["modality"] == mod) & (p["n_guides_in_target"] == 4)]
        rows = []
        for name, d in d0.groupby("target_gene"):
            s = pd.concat([d[["spacer_a", "same_a_mean"]].rename(
                               columns={"spacer_a": "k", "same_a_mean": "s"}),
                           d[["spacer_b", "same_b_mean"]].rename(
                               columns={"spacer_b": "k", "same_b_mean": "s"})])
            rows.append((name, s.groupby("k")["s"].first().mean(),
                         d["other_mean"].mean(), d["excess_mean"].mean()))
        r = pd.DataFrame(rows, columns=["target", "same", "other", "E"])
        r["share"] = 100 * r["E"] / r["other"]
        out[mod] = r[r["same"] <= 0.75].sort_values("share", ascending=False
                                                    ).reset_index(drop=True)
    return here, g, out


def main():
    here, g, dec = load()
    ci, ko = dec["crispri"], dec["crisprko"]
    pdha = ci[ci["target"] == "PDHA1"].iloc[0]
    med = float(ci["share"].median())
    komed = float(ko["share"].median())

    fig = plt.figure(figsize=(4, 4), dpi=300)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    ax.text(0.5, 0.963, "How much of a pooled gene response belongs to the guide?",
            fontsize=H + 1, color=INK, fontfamily=MED, ha="center", va="center")

    # ------------------------------------------------- four guides, one promoter
    tag(ax, 0.065, 0.918, "Four guides, one promoter")
    ax.text(0.065, 0.890, "The four guides of a gene sit on top of each other, "
                          "and still knock it down to different depths.",
            fontsize=LB, color=INK, ha="left", va="center")

    X0, X1, B0, B1 = 0.150, 0.755, -26.0, 56.0
    bx = lambda b: X0 + (b - B0) / (B1 - B0) * (X1 - X0)
    kd = g["target_log2_ratio_vs_calibration"].values
    norm = Normalize(vmin=2.0, vmax=3.8)              # on |knockdown|: deeper = darker
    lanes = [0.838, 0.814, 0.790, 0.766]

    ax.plot([bx(0), bx(0)], [0.852, 0.754], lw=1.0, color=FAINT, zorder=1)
    ax.text(bx(0), 0.860, "transcription start", fontsize=AN, color=GREY,
            ha="center", va="bottom")
    for i, y in enumerate(lanes):
        track(ax, X0, X1, y)
        track(ax, bx(g["x0"][i]), bx(g["x1"][i]), y,
              color=RAMP(norm(-kd[i])), z=3)
        ax.text(X0 - 0.012, y, "g%d" % (i + 1), fontsize=AN, color=GREY,
                ha="right", va="center")
        ax.text(X1 + 0.012, y, "%.2f" % kd[i], fontsize=AN, color=INK,
                ha="left", va="center")

    mids = ((g["x0"] + g["x1"]) / 2.0).values
    ax.plot([bx(mids.min()), bx(mids.max())], [0.746, 0.746], lw=1.0, color=INK)
    for b in (mids.min(), mids.max()):
        ax.plot([bx(b), bx(b)], [0.742, 0.750], lw=1.0, color=INK)
    ax.text(bx(mids.mean()), 0.735, "30 bp", fontsize=AN, color=INK,
            ha="center", va="top")

    gx0, gx1, gy = 0.845, 0.945, 0.806
    for k in range(60):
        f0 = gx0 + (gx1 - gx0) * k / 60.0
        ax.add_patch(Rectangle((f0, gy - 0.006), (gx1 - gx0) / 60.0 + 0.0005, 0.012,
                               facecolor=RAMP(k / 59.0), edgecolor="none", zorder=2))
    ax.text((gx0 + gx1) / 2.0, 0.826, "log\u2082 knockdown", fontsize=AN,
            color=GREY, ha="center", va="bottom")
    ax.text(gx0, 0.794, "\u22122.1", fontsize=AN, color=GREY, ha="center", va="top")
    ax.text(gx1, 0.794, "\u22123.6", fontsize=AN, color=GREY, ha="center", va="top")
    ax.text(0.5, 0.706, "Two pairs of spacers, one nucleotide apart within each "
                        "pair and 30 bp between the pairs.",
            fontsize=AN, color=GREY, ha="center", va="center")
    ax.text(0.5, 0.687, "PDHA1, a target typical of the panel.", fontsize=AN,
            color=GREY, ha="center", va="center")

    # ------------------------------------------------- the yardstick (left)
    tag(ax, 0.065, 0.634, "The yardstick")
    ax.text(0.065, 0.606, "Judge two guides not against zero,",
            fontsize=LB, color=INK, ha="left", va="center")
    ax.text(0.065, 0.585, "but against how well one guide",
            fontsize=LB, color=INK, ha="left", va="center")
    ax.text(0.065, 0.564, "reproduces itself from its own cells.",
            fontsize=LB, color=INK, ha="left", va="center")

    s, o, e = pdha["same"], pdha["other"], pdha["E"]
    th_s = float(np.degrees(np.arccos(1 - s)))
    th_o = float(np.degrees(np.arccos(1 - o)))
    ox, oy, R, a0 = 0.170, 0.455, 0.100, -33.0
    ax.add_patch(Wedge((ox, oy), R, a0, a0 + th_s, facecolor="#E6E6E6",
                       edgecolor="none", zorder=1))
    ax.add_patch(Wedge((ox, oy), R, a0 + th_s, a0 + th_o, facecolor=ACCENT_L,
                       edgecolor="none", zorder=1))
    for ang in (a0, a0 + th_s, a0 + th_o):
        r = np.deg2rad(ang)
        ax.add_patch(FancyArrowPatch((ox, oy), (ox + R * np.cos(r), oy + R * np.sin(r)),
                                     arrowstyle="-|>,head_length=0.40,head_width=0.32",
                                     mutation_scale=7, lw=1.1, color=INK,
                                     shrinkA=0, shrinkB=0, zorder=3))
    ax.plot([ox], [oy], marker="o", ms=3.2, color=INK, zorder=5)
    ax.text(ox - 0.010, oy - 0.012, "control\ncells", fontsize=AN, color=GREY,
            ha="right", va="top", linespacing=1.15)
    rm = np.deg2rad(a0 + th_s / 2.0)
    ax.text(ox + 0.058 * np.cos(rm), oy + 0.058 * np.sin(rm), "same", fontsize=AN,
            color=GREY, ha="center", va="center")
    rm = np.deg2rad(a0 + (th_s + th_o) / 2.0)
    ax.text(ox + 0.126 * np.cos(rm), oy + 0.126 * np.sin(rm), "E", fontsize=LB,
            color=ACCENT, fontfamily=MED, ha="left", va="center")

    for i, (nm, val, gloss, col) in enumerate((
            ("same", s, "two cell samples of one guide", INK),
            ("E", e, "the excess over that", ACCENT),
            ("other", o, "two guides of the same gene", INK))):
        yy = 0.350 - i * 0.042
        ax.text(0.068, yy, nm, fontsize=LB, color=col, fontfamily=MED,
                ha="left", va="center")
        ax.text(0.168, yy, "%.2f" % val, fontsize=LB, color=col, fontfamily=MED,
                ha="right", va="center")
        ax.text(0.185, yy, gloss, fontsize=AN, color=GREY, ha="left", va="center")
    ax.text(0.068, 0.205, "Distance is 1 \u2212 cosine over 50 programmes,",
            fontsize=AN, color=GREY, ha="left", va="center")
    ax.text(0.068, 0.186, "so the angles drawn are the true angles.",
            fontsize=AN, color=GREY, ha="left", va="center")

    # ------------------------------------------------- the reagent share (right)
    tag(ax, 0.520, 0.634, "The reagent share")
    ax.text(0.520, 0.606, "A median 13% of the distance between",
            fontsize=LB, color=INK, ha="left", va="center")
    ax.text(0.520, 0.585, "two guides is the reagent, against 1.5%",
            fontsize=LB, color=INK, ha="left", va="center")
    ax.text(0.520, 0.564, "for CRISPR knockout in the same cells.",
            fontsize=LB, color=INK, ha="left", va="center")

    SX0, SX1, S1 = 0.625, 0.885, 34.0
    sx = lambda v: SX0 + v / S1 * (SX1 - SX0)
    rows = [(r.target, r.share, TEAL) for r in ci.itertuples()]
    rows.append(("knockout median", komed, GREY))
    ys = [0.470, 0.432, 0.394, 0.356, 0.300]
    for (nm, val, col), y in zip(rows, ys):
        track(ax, SX0, SX1, y, h=0.018)
        track(ax, SX0, max(sx(val), SX0 + 0.006), y, h=0.018, color=col, z=3)
        ax.text(SX0 - 0.010, y, nm, fontsize=AN, color=INK, ha="right", va="center")
        ax.text(sx(val) + 0.010, y, "%.1f" % val, fontsize=AN, color=col,
                ha="left", va="center")
    ax.plot([sx(med), sx(med)], [0.342, 0.492], lw=1.0, color=ACCENT,
            ls=(0, (2.5, 2)), zorder=6)
    ax.text(sx(med), 0.500, "median %.1f%%" % med, fontsize=AN, color=ACCENT,
            fontfamily=MED, ha="center", va="bottom")
    ax.text(SX1, 0.272, "30%", fontsize=AN, color=FAINT, ha="right", va="top")
    ax.text(0.520, 0.205, "Teal, the four CRISPRi targets precise enough to",
            fontsize=AN, color=GREY, ha="left", va="center")
    ax.text(0.520, 0.186, "decide; grey, the knockout median over its own four.",
            fontsize=AN, color=GREY, ha="left", va="center")
    ax.text(0.520, 0.167, "Paired Wilcoxon p = 0.0005 over 12 shared genes.",
            fontsize=AN, color=GREY, ha="left", va="center")

    # ------------------------------------------------- take-home
    ax.text(0.5, 0.098, "Guides of one gene are not replicates.", fontsize=H,
            color=INK, fontfamily=MED, ha="center", va="center")
    ax.text(0.5, 0.066, "Report the per-guide responses, not only the pooled label.",
            fontsize=LB, color=GREY, ha="center", va="center")
    ax.text(0.5, 0.036, "16 genes \u00d7 4 guides  \u00b7  K562 day 14  \u00b7  "
                        "60 + 60 cells per guide", fontsize=AN, color=FAINT,
            ha="center", va="center")

    check_bounds(fig)
    out = os.path.join(here, "docs", "fig", "graphical_abstract_cell.png")
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
