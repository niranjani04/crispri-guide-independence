#!/usr/bin/env python3
"""16_agreement_altsets.py

same / other / E at the 60+60 budget, computed in several programme spaces.

The method, control pools, seed and resampling call order are those of
11_frozen_responses.py; only the gene-set basis changes. Run with the Hallmark export
as one of the spaces and it reproduces guide_agreement_60_60.csv exactly, which is
checked here whenever that file is present.

Usage:
  python 16_agreement_altsets.py <shared_export_dir> <out_csv> <tag>=<dir> [<tag>=<dir> ...]

<shared_export_dir> supplies cells_, targets_, group_info_ and target_expr_norm_;
each <dir> supplies programme_sums_own_ and programme_info_own_.
"""
import sys, os
import numpy as np
import pandas as pd

EXP, OUT = sys.argv[1], sys.argv[2]
SPACES = [s.split("=", 1) for s in sys.argv[3:]]
MOD = os.environ.get("MODALITY", "crispri")       # the suffix on the export's file names
SEED = 20260930
N_RESAMPLE = 100
BUDGET = 60


def say(m):
    print(m, flush=True)


def add_g_label(df):
    out = pd.Series(index=df.index, dtype=object)
    for _, sub in df.groupby("target_gene"):
        rank = {s: f"g{i+1}" for i, s in enumerate(sorted(sub["spacer"].dropna().unique()))}
        out.loc[sub.index] = sub["spacer"].map(rank)
    return out


def cosine_dist(A, B):
    an = A / np.linalg.norm(A, axis=1, keepdims=True)
    bn = B / np.linalg.norm(B, axis=1, keepdims=True)
    return 1.0 - an @ bn.T


cells = pd.read_csv(f"{EXP}/cells_{MOD}.csv.gz")
targets = pd.read_csv(f"{EXP}/targets_{MOD}.csv")
ginfo = pd.read_csv(f"{EXP}/group_info_{MOD}.csv")
texp = pd.read_csv(f"{EXP}/target_expr_norm_{MOD}.csv.gz")
assert (texp["cell"].values == cells["cell"].values).all()
texp = texp.drop(columns=["cell"])
texpv = {c: texp[c].values.astype(np.float64) for c in texp.columns}
pool = cells["pool"].values
IDX = {k: np.where(pool == k)[0] for k in ("calibration", "construction", "evaluation")}
guide_cells = {g: np.asarray(v) for g, v in cells.groupby("guide_label").indices.items()}
gl = ginfo[(ginfo["kind"] == "guide") & (~ginfo["is_control"].astype(bool))
           & ginfo["target_gene"].notna()].copy()
gl["g_label"] = add_g_label(gl)
tguides = gl.sort_values(["target_gene", "g_label"]).reset_index(drop=True)
FOUR = sorted(targets.loc[targets["four_guide"], "target_gene"])
say(f"{len(cells):,} cells · {len(FOUR)} four-guide targets · {len(SPACES)} programme spaces")

rows = []
for tag, d in SPACES:
    S = pd.read_csv(f"{d}/programme_sums_own_{MOD}.csv.gz")
    assert (S["cell"].values == cells["cell"].values).all(), tag
    pi = pd.read_csv(f"{d}/programme_info_own_{MOD}.csv")
    Sv = np.asarray(S.drop(columns=["cell"]).values, dtype=np.float64)
    P = pi["programme"].values
    n_meas = pi["n_measured"].values.astype(float)
    mem = {r.programme: (set(str(r.measured_members).split(";"))
                         if isinstance(r.measured_members, str) else set())
           for r in pi.itertuples()}

    def scores(target, idx):
        flag = np.array([1.0 if target in mem[p] else 0.0 for p in P])
        n_eff = n_meas - flag
        yT = np.log1p(texpv[target][idx]) if target in texpv else np.zeros(len(idx))
        M = (Sv[idx, :] - flag[None, :] * yT[:, None]) / np.where(n_eff > 0, n_eff, np.nan)[None, :]
        return M, n_eff

    rng = np.random.default_rng(SEED)
    for target in FOUR:
        sub = tguides[tguides["target_gene"] == target]
        if target not in texp.columns:
            say(f"  !! {tag} {target}: absent from assay"); continue
        Mcal, n_eff = scores(target, IDX["calibration"])
        sd = Mcal.std(axis=0, ddof=1)
        keep = (n_eff >= 10) & np.isfinite(sd) & (sd > 0)
        sdk = sd[keep]
        b_con = scores(target, IDX["construction"])[0].mean(axis=0)[keep]
        b_ev = scores(target, IDX["evaluation"])[0].mean(axis=0)[keep]
        gnames, cellmats = [], []
        for r in sub.itertuples():
            ci = guide_cells[r.group]
            gnames.append((r.group, r.spacer, r.g_label, len(ci)))
            cellmats.append(scores(target, ci)[0][:, keep])
        ng = len(gnames)
        if any(mm.shape[0] < 2 * BUDGET for mm in cellmats):
            say(f"  !! {tag} {target}: a guide has <{2*BUDGET} cells"); continue
        K = int(keep.sum())
        same = np.zeros((ng, N_RESAMPLE)); other = np.zeros((ng, N_RESAMPLE))
        cn_ = np.zeros((ng, N_RESAMPLE)); rn_ = np.zeros((ng, N_RESAMPLE))
        for it in range(N_RESAMPLE):
            Vc = np.empty((ng, K)); Vr = np.empty((ng, K))
            for k, mm in enumerate(cellmats):
                pick = rng.permutation(mm.shape[0])[:2 * BUDGET]
                Vc[k] = (mm[pick[:BUDGET]].mean(axis=0) - b_con) / sdk
                Vr[k] = (mm[pick[BUDGET:]].mean(axis=0) - b_ev) / sdk
            D = cosine_dist(Vc, Vr)
            same[:, it] = np.diag(D)
            off = D.copy(); np.fill_diagonal(off, np.nan)
            other[:, it] = np.nanmean(off, axis=1)
            cn_[:, it] = np.linalg.norm(Vc, axis=1)
            rn_[:, it] = np.linalg.norm(Vr, axis=1)
        rows.append({"space": tag, "target_gene": target, "n_programmes": K,
                     "n_cells": sum(g[3] for g in gnames),
                     "same_mean": same.mean(), "other_mean": np.nanmean(other),
                     "E_mean": np.nanmean(other) - same.mean(),
                     "E_median": float(np.nanmedian(np.nanmean(other, axis=0) - same.mean(axis=0))),
                     "construction_norm_mean": cn_.mean(), "reference_norm_mean": rn_.mean()})
    say(f"[{tag}] {sum(r['space'] == tag for r in rows)} targets · "
        f"{K} programmes kept of {len(P)}")

out = pd.DataFrame(rows)
out.to_csv(OUT, index=False, float_format="%.6g")
say(f"wrote {OUT}: {len(out)} rows")

ref = f"{os.path.dirname(OUT)}/guide_agreement_60_60.csv"
if os.path.exists(ref) and (out.space == "HALLMARK").any():
    prev = pd.read_csv(ref)
    prev = prev[prev.level.eq("target") & prev.modality.eq(MOD)].set_index("target_gene")
    m = out[out.space.eq("HALLMARK")].set_index("target_gene").join(prev, rsuffix="_ref")
    say(f"HALLMARK reproduction vs {ref}: max|E diff| = "
        f"{np.abs(m.E_mean - m.E_mean_ref).max():.3e} over {len(m)} targets")
print("AGREEMENT_ALTSETS_OK")
