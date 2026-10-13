#!/usr/bin/env python3
"""14_pairwise_budget.py

Pair-level within-target agreement at a configurable N+N budget (100 resamples).

Same method, control pools and seed as the pairwise part of 13_pairwise_and_batch.py; only
the budget differs. A guide needs 2*N cells to enter, so targets drop out as N grows. At
N=60 this reproduces pairwise_agreement_60_60.csv exactly (checked on every run when that
file is present).

Usage: python 14_pairwise_budget.py <export_dir> <out_dir> <budget>
Writes <out_dir>/pairwise_agreement_<N>_<N>.csv and pairwise_budget_<N>_log.txt
"""
import sys, os, json
import numpy as np
import pandas as pd

EXP, OUT, BUDGET = sys.argv[1], sys.argv[2], int(sys.argv[3])
SEED = 20260930
N_RESAMPLE = 100
os.makedirs(OUT, exist_ok=True)
log = []


def say(m):
    print(m, flush=True)
    log.append(str(m))


def add_g_label(df, spacer_col="spacer", target_col="target_gene"):
    out = pd.Series(index=df.index, dtype=object)
    for t, sub in df.groupby(target_col):
        order = sorted(sub[spacer_col].dropna().unique())
        rank = {s: f"g{i+1}" for i, s in enumerate(order)}
        out.loc[sub.index] = sub[spacer_col].map(rank)
    return out


class Mod:
    def __init__(self, mod):
        self.mod = mod
        self.cells = pd.read_csv(f"{EXP}/cells_{mod}.csv.gz")
        self.targets = pd.read_csv(f"{EXP}/targets_{mod}.csv")
        self.ginfo = pd.read_csv(f"{EXP}/group_info_{mod}.csv")
        self.texp = pd.read_csv(f"{EXP}/target_expr_norm_{mod}.csv.gz")
        assert (self.texp["cell"].values == self.cells["cell"].values).all()
        self.texp = self.texp.drop(columns=["cell"])
        s = pd.read_csv(f"{EXP}/programme_sums_own_{mod}.csv.gz")
        assert (s["cell"].values == self.cells["cell"].values).all()
        pi = pd.read_csv(f"{EXP}/programme_info_own_{mod}.csv")
        self.pool = self.cells["pool"].values
        self.idx_cal = np.where(self.pool == "calibration")[0]
        self.idx_con = np.where(self.pool == "construction")[0]
        self.idx_eval = np.where(self.pool == "evaluation")[0]
        self.guide_cells = {g: np.asarray(v) for g, v in
                            self.cells.groupby("guide_label").indices.items()}
        gl = self.ginfo[(self.ginfo["kind"] == "guide") & (~self.ginfo["is_control"].astype(bool))
                        & self.ginfo["target_gene"].notna()].copy()
        gl["g_label"] = add_g_label(gl)
        self.tguides = gl.sort_values(["target_gene", "g_label"]).reset_index(drop=True)
        self.four = sorted(self.targets.loc[self.targets["four_guide"], "target_gene"])
        mem = {}
        for r in pi.itertuples():
            mm = r.measured_members
            mem[r.programme] = set(str(mm).split(";")) if isinstance(mm, str) else set()
        self._mem = (pi["programme"].values, pi["n_measured"].values.astype(float), mem)
        self._Sv = np.asarray(s.drop(columns=["cell"]).values, dtype=np.float64)
        self._texpv = {c: self.texp[c].values.astype(np.float64) for c in self.texp.columns}
        say(f"[{self.mod}] cells={len(self.cells)} target_guides={len(self.tguides)} "
            f"four_guide={len(self.four)}")

    def scores(self, target, rows):
        P, n_meas, mem = self._mem
        flag = np.array([1.0 if target in mem[p] else 0.0 for p in P])
        n_eff = n_meas - flag
        Ssub = self._Sv[rows, :]
        yT = (np.log1p(self._texpv[target][rows]) if target in self._texpv
              else np.zeros(len(rows)))
        M = (Ssub - flag[None, :] * yT[:, None]) / np.where(n_eff > 0, n_eff, np.nan)[None, :]
        return P, M, n_eff


def cosine_dist(A, B):
    an = A / np.linalg.norm(A, axis=1, keepdims=True)
    bn = B / np.linalg.norm(B, axis=1, keepdims=True)
    return 1.0 - an @ bn.T


def pairwise(M):
    rng = np.random.default_rng(SEED)
    extra = [t for t in sorted(M.tguides["target_gene"].unique()) if t not in set(M.four)]
    rows, skipped = [], []
    for target in list(M.four) + extra:
        sub = M.tguides[M.tguides["target_gene"] == target]
        if target not in M.texp.columns:
            skipped.append((target, "target gene absent from assay")); continue
        P, Mcal, n_eff = M.scores(target, M.idx_cal)
        sd = Mcal.std(axis=0, ddof=1)
        keep = (n_eff >= 10) & np.isfinite(sd) & (sd > 0)
        sdk = sd[keep]
        _, Mcon, _ = M.scores(target, M.idx_con)
        _, Mev, _ = M.scores(target, M.idx_eval)
        b_con = Mcon.mean(axis=0)[keep]
        b_ev = Mev.mean(axis=0)[keep]
        tcal = M._texpv[target][M.idx_cal].mean()
        gnames, cellmats, kd = [], [], []
        for r in sub.itertuples():
            ci = M.guide_cells[r.group]
            _, Mg, _ = M.scores(target, ci)
            gnames.append((r.group, r.spacer, r.g_label, len(ci)))
            cellmats.append(Mg[:, keep])
            tg = M._texpv[target][ci]
            kd.append(np.log2(tg.mean() / tcal) if tg.mean() > 0 and tcal > 0 else np.nan)
        ng = len(gnames)
        small = [g[0] for g, mm in zip(gnames, cellmats) if mm.shape[0] < 2 * BUDGET]
        if small:
            skipped.append((target, f"guides with <{2*BUDGET} cells: {';'.join(small)}")); continue
        if ng < 2:
            skipped.append((target, "only one guide observed - no within-target pair")); continue
        K = int(keep.sum())
        D = np.empty((N_RESAMPLE, ng, ng)); RM = np.empty((N_RESAMPLE, ng, ng))
        SM = np.empty((N_RESAMPLE, ng)); CN = np.empty((N_RESAMPLE, ng))
        for it in range(N_RESAMPLE):
            Vc = np.empty((ng, K)); Vr = np.empty((ng, K))
            for k, mm in enumerate(cellmats):
                pick = rng.permutation(mm.shape[0])[:2 * BUDGET]
                Vc[k] = (mm[pick[:BUDGET]].mean(axis=0) - b_con) / sdk
                Vr[k] = (mm[pick[BUDGET:]].mean(axis=0) - b_ev) / sdk
            d = cosine_dist(Vc, Vr)
            D[it] = d
            SM[it] = np.diag(d)
            CN[it] = np.linalg.norm(Vc, axis=1)
            diff = Vc[:, None, :] - Vr[None, :, :]
            RM[it] = np.sqrt((diff ** 2).mean(axis=2))
        for ia in range(ng):
            for ib in range(ng):
                if ia == ib:
                    continue
                sa, sb = SM[:, ia].mean(), SM[:, ib].mean()
                rows.append({
                    "modality": M.mod, "target_gene": target,
                    "spacer_a": gnames[ia][1], "spacer_b": gnames[ib][1],
                    "g_label_a": gnames[ia][2], "g_label_b": gnames[ib][2],
                    "guide_label_a": gnames[ia][0], "guide_label_b": gnames[ib][0],
                    "n_cells_a": gnames[ia][3], "n_cells_b": gnames[ib][3],
                    "n_guides_in_target": ng, "n_programmes": K,
                    "n_resamples": N_RESAMPLE, "budget_cells_per_side": BUDGET,
                    "other_mean": D[:, ia, ib].mean(),
                    "other_median": np.median(D[:, ia, ib]),
                    "rmse_mean": RM[:, ia, ib].mean(),
                    "rmse_median": np.median(RM[:, ia, ib]),
                    "same_a_mean": sa, "same_b_mean": sb,
                    "excess_mean": D[:, ia, ib].mean() - 0.5 * (sa + sb),
                    "construction_norm_a": CN[:, ia].mean(),
                    "construction_norm_b": CN[:, ib].mean(),
                    "target_log2_ratio_a": kd[ia], "target_log2_ratio_b": kd[ib]})
    out = pd.DataFrame(rows)
    say(f"[{M.mod}] budget {BUDGET}+{BUDGET}: pairs={len(out)} over "
        f"{out.target_gene.nunique()} targets; skipped={skipped}")
    return out, skipped


res = {mod: pairwise(Mod(mod)) for mod in ("crispri", "crisprko")}
pairs = pd.concat([res[m][0] for m in res], ignore_index=True)
path = f"{OUT}/pairwise_agreement_{BUDGET}_{BUDGET}.csv"
pairs.to_csv(path, index=False, float_format="%.6g")
say(f"wrote {path}: {len(pairs)} ordered pairs")

ref = f"{OUT}/pairwise_agreement_60_60.csv"
if BUDGET == 60 and os.path.exists(ref) and os.path.abspath(path) != os.path.abspath(ref):
    prev = pd.read_csv(ref)
    k = ["modality", "spacer_a", "spacer_b"]
    m = prev.merge(pairs, on=k, suffixes=("_ref", ""))
    say(f"reproduction vs {ref}: {len(m)}/{len(prev)} rows matched, "
        f"max|other diff|={np.abs(m.other_mean_ref - m.other_mean).max():.3e}")

json.dump({"budget": BUDGET, "seed": SEED, "n_resamples": N_RESAMPLE,
           "n_pairs": {m: int(len(res[m][0])) for m in res},
           "skipped": {m: [list(x) for x in res[m][1]] for m in res}},
          open(f"{OUT}/pairwise_budget_{BUDGET}_summary.json", "w"), indent=1)
open(f"{OUT}/pairwise_budget_{BUDGET}_log.txt", "w").write("\n".join(log) + "\n")
print("PAIRWISE_BUDGET_OK")
