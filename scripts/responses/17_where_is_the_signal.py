#!/usr/bin/env python3
"""17_where_is_the_signal.py

Does the Hallmark basis miss where the guides actually act?

16_agreement_altsets.py asked whether the *ranking* of genes by E is basis-dependent
(it is not). That is a different question from this one: if the guides' real effects fall
in biology Hallmark does not cover, the response we measure is the wrong readout, and
every number in notebook 11 is computed on a projection that discards the signal.

Two tests.

(A) Dimension-matched signal-to-noise. `same` (1 - cos between two disjoint 60-cell halves
    of ONE guide) is the signal-to-noise measure: low means the guide's response direction
    is reproducible, ~1 means it is noise. It cannot be compared across bases of different
    size, because cosine distances drift toward 1 as dimension grows. So every collection is
    subsampled to Hallmark's 50 sets, with several independent draws. If the action is
    outside Hallmark, some other collection should resolve the response BETTER - lower
    `same`, larger response norm - at equal dimension.

(B) Where the between-guide differences actually sit. For every gene and every programme in
    every collection pooled, a one-way F across the gene's four guides on cell-level
    programme scores. High F = the guides genuinely differ on that programme. Then: do the
    top-ranked programmes come disproportionately from the non-Hallmark collections, i.e.
    from biology Hallmark cannot express?

Usage: python 17_where_is_the_signal.py <export_dir> <altsets_dir> <out_prefix>
"""
import sys
import numpy as np
import pandas as pd
from scipy import stats

EXP, ALT, OUTP = sys.argv[1], sys.argv[2], sys.argv[3]
MOD = "crispri"
SEED = 20260930
N_RESAMPLE = 100
BUDGET = 60
N_MATCH = 50          # Hallmark's dimension
N_DRAWS = 5           # independent subsamples per collection
SPACES = [("HALLMARK", EXP), ("REACTOME", f"{ALT}/REACTOME"), ("GOBP", f"{ALT}/GOBP"),
          ("TFT", f"{ALT}/TFT"), ("RANDOM", f"{ALT}/RANDOM")]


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

BASES = {}
for tag, d in SPACES:
    S = pd.read_csv(f"{d}/programme_sums_own_{MOD}.csv.gz")
    assert (S["cell"].values == cells["cell"].values).all(), tag
    pi = pd.read_csv(f"{d}/programme_info_own_{MOD}.csv")
    BASES[tag] = (np.asarray(S.drop(columns=["cell"]).values, np.float64),
                  pi["programme"].values, pi["n_measured"].values.astype(float),
                  {r.programme: (set(str(r.measured_members).split(";"))
                                 if isinstance(r.measured_members, str) else set())
                   for r in pi.itertuples()})
    say(f"loaded {tag}: {BASES[tag][0].shape[1]} programmes")


def cell_scores(tag, target, idx, cols=None):
    Sv, P, n_meas, mem = BASES[tag]
    if cols is None:
        cols = np.arange(len(P))
    flag = np.array([1.0 if target in mem[P[c]] else 0.0 for c in cols])
    n_eff = n_meas[cols] - flag
    yT = np.log1p(texpv[target][idx]) if target in texpv else np.zeros(len(idx))
    M = (Sv[np.ix_(idx, cols)] - flag[None, :] * yT[:, None]) / np.where(n_eff > 0, n_eff, np.nan)[None, :]
    return M, n_eff


# ============================ (A) dimension-matched ==========================
rows = []
for tag, _ in SPACES:
    ncol = BASES[tag][0].shape[1]
    for draw in range(N_DRAWS):
        if ncol <= N_MATCH:
            if draw > 0:
                break
            cols = np.arange(ncol)
        else:
            cols = np.sort(np.random.default_rng(SEED + draw).choice(ncol, N_MATCH, replace=False))
        rng = np.random.default_rng(SEED)
        for target in FOUR:
            sub = tguides[tguides["target_gene"] == target]
            Mcal, n_eff = cell_scores(tag, target, IDX["calibration"], cols)
            sd = Mcal.std(axis=0, ddof=1)
            keep = (n_eff >= 10) & np.isfinite(sd) & (sd > 0)
            sdk = sd[keep]
            b_con = cell_scores(tag, target, IDX["construction"], cols)[0].mean(axis=0)[keep]
            b_ev = cell_scores(tag, target, IDX["evaluation"], cols)[0].mean(axis=0)[keep]
            mats = [cell_scores(tag, target, guide_cells[r.group], cols)[0][:, keep]
                    for r in sub.itertuples()]
            ng = len(mats)
            if any(m.shape[0] < 2 * BUDGET for m in mats):
                continue
            K = int(keep.sum())
            same = np.zeros((ng, N_RESAMPLE)); other = np.zeros((ng, N_RESAMPLE))
            nrm = np.zeros((ng, N_RESAMPLE))
            for it in range(N_RESAMPLE):
                Vc = np.empty((ng, K)); Vr = np.empty((ng, K))
                for k, mm in enumerate(mats):
                    pick = rng.permutation(mm.shape[0])[:2 * BUDGET]
                    Vc[k] = (mm[pick[:BUDGET]].mean(axis=0) - b_con) / sdk
                    Vr[k] = (mm[pick[BUDGET:]].mean(axis=0) - b_ev) / sdk
                D = cosine_dist(Vc, Vr)
                same[:, it] = np.diag(D)
                off = D.copy(); np.fill_diagonal(off, np.nan)
                other[:, it] = np.nanmean(off, axis=1)
                nrm[:, it] = np.linalg.norm(Vc, axis=1)
            rows.append({"space": tag, "draw": draw, "target_gene": target, "n_programmes": K,
                         "same_mean": same.mean(), "other_mean": np.nanmean(other),
                         "E_mean": np.nanmean(other) - same.mean(),
                         "resp_norm": nrm.mean()})
    say(f"[A] {tag} done")
A = pd.DataFrame(rows)
A.to_csv(f"{OUTP}_dimension_matched.csv", index=False, float_format="%.6g")

say("\n=== (A) all bases at 50 programmes: is the response better resolved outside Hallmark? ===")
g = A.groupby(["space", "draw"]).agg(same=("same_mean", "mean"), E=("E_mean", "mean"),
                                     norm=("resp_norm", "mean")).reset_index()
summ = g.groupby("space").agg(same_mean=("same", "mean"), same_sd=("same", "std"),
                              E_mean=("E", "mean"), resp_norm=("norm", "mean")).round(4)
say(summ.sort_values("same_mean").to_string())
say("\n(lower `same` = the guide's own response is more reproducible = more signal captured)")

# ===================== (B) which programmes separate guides =================
say("\n=== (B) per-programme F across a gene's four guides, all collections pooled ===")
recs = []
for tag, _ in SPACES:
    Sv, P, n_meas, mem = BASES[tag]
    for target in FOUR:
        sub = tguides[tguides["target_gene"] == target]
        groups = [cell_scores(tag, target, guide_cells[r.group])[0] for r in sub.itertuples()]
        if len(groups) < 2:
            continue
        Mcal = cell_scores(tag, target, IDX["calibration"])[0]
        sd = Mcal.std(axis=0, ddof=1)
        ok = np.isfinite(sd) & (sd > 0)
        F = np.full(len(P), np.nan)
        arrs = [g_[:, ok] for g_ in groups]
        F[ok] = stats.f_oneway(*arrs).statistic
        for j in np.where(ok)[0]:
            recs.append({"space": tag, "target_gene": target, "programme": P[j], "F": F[j]})
    say(f"[B] {tag} done")
B = pd.DataFrame(recs)
B.to_csv(f"{OUTP}_programme_F.csv.gz", index=False, float_format="%.6g")

B["rank"] = B.groupby("target_gene").F.rank(ascending=False)
base = B.groupby("space").size() / len(B)
top = B[B["rank"] <= 20].groupby("space").size()
top = top / top.sum()
say("\nshare of all programmes vs share of each gene's top-20 most guide-discriminating:")
say(pd.DataFrame({"share_of_pool": base.round(3), "share_of_top20": top.round(3),
                  "enrichment": (top / base).round(2)}).to_string())
say("\nhighest-F programme per gene:")
say(B.loc[B.groupby("target_gene").F.idxmax(), ["target_gene", "space", "programme", "F"]]
     .sort_values("F", ascending=False).to_string(index=False))
print("WHERE_IS_THE_SIGNAL_OK")
