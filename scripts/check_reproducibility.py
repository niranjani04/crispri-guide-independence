#!/usr/bin/env python
"""Re-derive every headline number in the report from the committed tables.

Nothing here restates a number: each check recomputes its value from the CSVs in
``results/`` and compares it against what ``docs/final_report.md`` claims. A
failure means either a table changed or the report is wrong, and the message
says which number moved and by how much.

Run it directly, or let the pre-push hook run it:

    envs/chromatin-venv/bin/python scripts/check_reproducibility.py

Exit status is 0 when every check passes and 1 otherwise, so it is safe to use
as a gate.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
CHROM = ROOT / "results" / "chromatin"
RESP = ROOT / "results" / "responses"

PASS, FAIL = [], []


def check(name: str, got, want, tol=0.0, unit=""):
    """Record one comparison. ``tol`` is absolute; 0 demands exact equality."""
    ok = abs(got - want) <= tol if isinstance(want, (int, float)) else got == want
    (PASS if ok else FAIL).append(
        f"{name}: got {got}{unit}, report says {want}{unit}"
        + ("" if ok else f"  <-- differs by {abs(got - want):.4g}")
    )
    return ok


def four_guide_targets(df, col="target_gene"):
    n = df.groupby(col)["guide_id"].nunique() if "guide_id" in df else df[col].value_counts()
    return sorted(n[n == 4].index)


# --------------------------------------------------------------------------
# 1. Guide geometry: the median four-guide span
# --------------------------------------------------------------------------
gc = pd.read_csv(CHROM / "guide_coordinates.csv")
panel = gc[gc["control_status"] != "control"] if "control_status" in gc else gc
panel = panel.dropna(subset=["protospacer_midpoint"])
spans = (
    panel.groupby("target_gene")["protospacer_midpoint"]
    .agg(lambda s: s.max() - s.min() if len(s) == 4 else np.nan)
    .dropna()
)
check("median four-guide span", round(float(spans.median()), 1), 32.5, 0.05, " bp")
check("widest span (COTL1)", round(float(spans.max()), 0), 189.0, 0.5, " bp")
check("targets with four distinct spacers", int(len(spans)), 16)

# --------------------------------------------------------------------------
# 2. Precision: how many targets are decidable, and which
# --------------------------------------------------------------------------
ag = pd.read_csv(RESP / "guide_agreement_60_60.csv")
tgt = ag[ag["level"] == "target"].set_index("target_gene")
check("targets measured at 60+60", int(len(tgt)), 16)
check("targets with same > 0.75 (undecidable)", int((tgt["same_mean"] > 0.75).sum()), 12)

decidable = tgt[tgt["same_mean"] <= 0.75].sort_values("same_mean")
check("decidable targets", list(decidable.index), ["CTBP1", "RPL29", "PDHA1", "NDUFV2"])
for gene, want in [("CTBP1", 0.341), ("RPL29", 0.405), ("PDHA1", 0.443), ("NDUFV2", 0.517)]:
    check(f"  {gene} same", round(float(tgt.loc[gene, "same_mean"]), 3), want, 0.0005)

# --------------------------------------------------------------------------
# 3. The reagent share, CRISPRi against CRISPRko
# --------------------------------------------------------------------------
share = (decidable["E_mean"] / decidable["other_mean"] * 100).round(1)
check("CRISPRi median reagent share", round(float(share.median()), 1), 13.1, 0.05, "%")
check("  PDHA1 share", float(share["PDHA1"]), 30.9, 0.05, "%")
check("  RPL29 share", float(share["RPL29"]), 0.7, 0.05, "%")

ko = pd.read_csv(RESP / "guide_agreement_60_60_crisprko.csv")
ko_t = ko[ko["level"] == "target"].set_index("target_gene")
ko_dec = ko_t[ko_t["same_mean"] <= 0.75]
ko_share = (ko_dec["E_mean"] / ko_dec["other_mean"] * 100).round(1)
check("CRISPRko median reagent share", round(float(ko_share.median()), 1), 1.5, 0.05, "%")

# the paired test over genes measured under both chemistries
both = sorted(set(tgt.index) & set(ko_t.index))
check("genes measured under both chemistries", len(both), 12)
if len(both) > 1:
    a, b = tgt.loc[both, "E_mean"].values, ko_t.loc[both, "E_mean"].values
    p = stats.wilcoxon(a, b).pvalue
    check("paired Wilcoxon p (CRISPRi vs CRISPRko E)", round(float(p), 4), 0.0005, 0.0005)
    check("  median E, CRISPRi", round(float(np.median(a)), 3), 0.083, 0.0005)
    check("  median E, CRISPRko", round(float(np.median(b)), 3), 0.025, 0.0005)

# --------------------------------------------------------------------------
# 4. Budget: doubling cells lowers the floor but not the excess
# --------------------------------------------------------------------------
pair = pd.read_csv(RESP / "pairwise_agreement_120_120.csv")
pair = pair[pair["modality"] == "crispri"]
rows = []
for g, p in pair.groupby("target_gene"):
    # each guide appears in several pairs, as a or b; take its same value once
    s = pd.concat([
        p[["guide_label_a", "same_a_mean"]].rename(columns={"guide_label_a": "g", "same_a_mean": "s"}),
        p[["guide_label_b", "same_b_mean"]].rename(columns={"guide_label_b": "g", "same_b_mean": "s"}),
    ])
    rows.append(dict(target_gene=g, nguides=int(p["n_guides_in_target"].iloc[0]),
                     same=s.groupby("g")["s"].first().mean(),
                     other=p["other_mean"].mean(), E=p["excess_mean"].mean()))
b120 = pd.DataFrame(rows).set_index("target_gene")
b120 = b120[b120["nguides"] == 4]
check("four-guide targets at 120+120 (IFT25 lacks the cells)", int(len(b120)), 15)

for gene, want in [("CTBP1", 0.219), ("PDHA1", 0.288), ("RPL29", 0.217), ("NDUFV2", 0.371)]:
    check(f"  {gene} same at 120+120", round(float(b120.loc[gene, "same"]), 3), want, 0.0015)

shared = [g for g in tgt.index if g in b120.index]
e60, e120 = tgt.loc[shared, "E_mean"].median(), b120.loc[shared, "E"].median()
check("median E at 60+60 (shared targets)", round(float(e60), 3), 0.071, 0.0015)
check("median E at 120+120 (shared targets)", round(float(e120), 3), 0.103, 0.0015)
check("the excess does not shrink when cells double", bool(e120 > e60), True)

dec = [g for g in decidable.index if g in b120.index]
sh120 = (b120.loc[dec, "E"] / b120.loc[dec, "other"] * 100)
check("median reagent share at 120+120", round(float(sh120.median()), 1), 19.7, 0.05, "%")
check("  PDHA1 share at 120+120", round(float(sh120["PDHA1"]), 1), 45.6, 0.05, "%")

# --------------------------------------------------------------------------
# 5. The enhancer correlation, including the partial
# --------------------------------------------------------------------------
enh = pd.read_csv(CHROM / "target_enhancer_architecture.csv").set_index("target_gene")
j = tgt.join(enh, how="inner")
check("targets in the enhancer test", int(len(j)), 16)


def partial_spearman(x, y, covars):
    """As notebook 11 cell 52: rank, regress the ranked covariates out, Pearson."""
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    M = np.column_stack([np.ones(len(rx))] + [stats.rankdata(c) for c in covars])
    ex = rx - M @ np.linalg.lstsq(M, rx, rcond=None)[0]
    ey = ry - M @ np.linalg.lstsq(M, ry, rcond=None)[0]
    return stats.pearsonr(ex, ey)


rho, p = stats.spearmanr(j["re2g_ext_n_enhancers"], j["E_mean"])
check("enhancer count vs E, Spearman rho", round(float(rho), 3), 0.621, 0.0015)
check("  its p", round(float(p), 4), 0.0103, 0.0005)

prho, pp = partial_spearman(
    j["re2g_ext_n_enhancers"].values, j["E_mean"].values,
    [j["same_mean"].values, j["reference_norm_mean"].values],
)
check("enhancer count vs E, partial rho", round(float(prho), 3), 0.661, 0.0015)
check("  its p", round(float(pp), 4), 0.0053, 0.0005)

# specificity: the association is with the excess, not the measurement
s_same, _ = stats.spearmanr(j["re2g_ext_n_enhancers"], j["same_mean"])
check("enhancer count vs same (should be ~0)", abs(round(float(s_same), 3)) < 0.1, True)

# --------------------------------------------------------------------------
# 6. Enhancer mislabelling is ruled out
# --------------------------------------------------------------------------
el = pd.read_csv(CHROM / "guide_element_links.csv")
ext = el[el["model"].str.contains("ext", case=False, na=False)]
src = ext if len(ext) else el
check("guides inside a linked element", int(src["guide_id"].nunique()), 84)
check("guides linked to a gene other than their label",
      int((~src["linked_gene_is_label"].astype(bool)).sum()), 0)

# --------------------------------------------------------------------------
# 7. The structural argument: 502 factors, a median of zero discordant
# --------------------------------------------------------------------------
occ = pd.read_csv(CHROM / "guide_tf_occupancy.csv", index_col=0)
factors = [c for c in occ.columns if occ[c].dtype == bool or occ[c].isin([True, False]).all()]
check("transcription factors profiled", len(factors), 502)

gid = gc.set_index("guide_id")["target_gene"]
occ_g = occ.join(gid.rename("target_gene"), how="inner")
four = [g for g in four_guide_targets(gc) if (occ_g["target_gene"] == g).sum() == 4]
discordant = [
    int(sum(occ_g.loc[occ_g["target_gene"] == g, f].nunique() > 1 for f in factors))
    for g in four
]
check("four-guide genes with occupancy data", len(discordant), 16)
check("median discordant factors per gene", int(np.median(discordant)), 0)
check("most discordant factors in any gene", int(max(discordant)), 11)

# --------------------------------------------------------------------------
# 8. Neighbour silencing, the one surviving candidate
# --------------------------------------------------------------------------
cis = pd.read_csv(CHROM / "cis_per_target.csv")
check("targets whose guides silence a neighbour", int(len(cis)), 6)
ift = cis[cis["neighbour"] == "LRRC42"]
if len(ift):
    check("  IFT25/LRRC42 spread across guides",
          round(float(ift["range_lfc"].iloc[0]), 3), 2.889, 0.0015, " log2")

# --------------------------------------------------------------------------
# 9. Programme-space robustness
# --------------------------------------------------------------------------
sp = pd.read_csv(RESP / "agreement_by_space.csv")
hall = sp[sp["space"].str.upper().str.contains("HALLMARK")].set_index("target_gene")["E_mean"]
worst = 0.0
for space, grp in sp.groupby("space"):
    if "HALLMARK" in space.upper():
        continue
    g = grp.set_index("target_gene")["E_mean"]
    shared = sorted(set(g.index) & set(hall.index))
    if shared:
        worst = max(worst, float((g[shared] - hall[shared]).abs().max()))
check("largest |E - E_Hallmark| across spaces", round(worst, 3) <= 0.12, True)

# --------------------------------------------------------------------------
# report
# --------------------------------------------------------------------------
print(f"\n{len(PASS)} checks passed, {len(FAIL)} failed\n")
for line in PASS:
    print(f"  ok    {line}")
if FAIL:
    print()
    for line in FAIL:
        print(f"  FAIL  {line}")
    print("\nA failure means a table changed or the report is wrong. Fix one of them.")
    sys.exit(1)
print("\nEvery headline number in docs/final_report.md re-derives from the committed tables.")
