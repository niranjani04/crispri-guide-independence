#!/usr/bin/env python3
"""13_pairwise_and_batch.py

(1) pair-level within-target agreement at the 60+60 budget, 100 resamples, and
(2) a batch-composition audit of the CRISPRi metadata plus the PDHA1 g3-g4
    HALLMARK_HEME_METABOLISM contrast stratified by every candidate batch column.

Reuses the frozen export, control pools and seed of 10_export_frozen.R /
11_frozen_responses.py unchanged. The Mod loader and the resampling call order are
byte-for-byte the same as 11_frozen_responses.py so the RNG stream is identical and
the four-guide numbers reproduce guide_agreement_60_60.csv exactly.

Usage: python 13_pairwise_and_batch.py <export_dir> <meta_dir> <out_dir> <responses_dir>
"""
import sys, os, json
import numpy as np
import pandas as pd
from scipy import stats

EXP, META, OUT, RESP = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
SEED = 20260930
N_RESAMPLE = 100
BUDGET = 60
PROG = "HALLMARK_HEME_METABOLISM"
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
        self.S = {"own": s.drop(columns=["cell"])}
        self.pinfo = {"own": pd.read_csv(f"{EXP}/programme_info_own_{mod}.csv")}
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
        self._mem, self._Sv = {}, {}
        for tag in ("own",):
            pi = self.pinfo[tag]
            mem = {}
            for r in pi.itertuples():
                mm = r.measured_members
                mem[r.programme] = set(str(mm).split(";")) if isinstance(mm, str) else set()
            self._mem[tag] = (pi["programme"].values, pi["n_measured"].values.astype(float), mem)
            self._Sv[tag] = np.asarray(self.S[tag].values, dtype=np.float64)
        self._texpv = {c: self.texp[c].values.astype(np.float64) for c in self.texp.columns}
        say(f"[{self.mod}] cells={len(self.cells)} target_guides={len(self.tguides)} "
            f"pools cal/con/eval={len(self.idx_cal)}/{len(self.idx_con)}/{len(self.idx_eval)} "
            f"four_guide={len(self.four)}")

    def scores(self, target, tag, rows):
        P, n_meas, mem = self._mem[tag]
        flag = np.array([1.0 if target in mem[p] else 0.0 for p in P])
        n_eff = n_meas - flag
        Ssub = self._Sv[tag][rows, :]
        yT = (np.log1p(self._texpv[target][rows]) if target in self._texpv
              else np.zeros(len(rows)))
        M = (Ssub - flag[None, :] * yT[:, None]) / np.where(n_eff > 0, n_eff, np.nan)[None, :]
        return P, M, n_eff


def cosine_dist(A, B):
    an = A / np.linalg.norm(A, axis=1, keepdims=True)
    bn = B / np.linalg.norm(B, axis=1, keepdims=True)
    return 1.0 - an @ bn.T


# ========================= (1) pair-level agreement =========================
def pairwise(M):
    rng = np.random.default_rng(SEED)
    extra = [t for t in sorted(M.tguides["target_gene"].unique()) if t not in set(M.four)]
    rows, skipped = [], []
    for target in list(M.four) + extra:
        sub = M.tguides[M.tguides["target_gene"] == target]
        if target not in M.texp.columns:
            skipped.append((target, "target gene absent from assay")); continue
        P, Mcal, n_eff = M.scores(target, "own", M.idx_cal)
        sd = Mcal.std(axis=0, ddof=1)
        keep = (n_eff >= 10) & np.isfinite(sd) & (sd > 0)
        sdk = sd[keep]
        _, Mcon, _ = M.scores(target, "own", M.idx_con)
        _, Mev, _ = M.scores(target, "own", M.idx_eval)
        b_con = Mcon.mean(axis=0)[keep]
        b_ev = Mev.mean(axis=0)[keep]
        tcal = M._texpv[target][M.idx_cal].mean()
        gnames, cellmats, kd = [], [], []
        for r in sub.itertuples():
            ci = M.guide_cells[r.group]
            _, Mg, _ = M.scores(target, "own", ci)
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
    say(f"[{M.mod}] pairs={len(out)} over {out.target_gene.nunique()} targets; "
        f"skipped={skipped}")
    return out, skipped


def verify_against_collapsed(pairs, path, mod):
    """the collapsed per-guide `other` must equal the mean of our ordered pair rows"""
    if not os.path.exists(path):
        say(f"!! {path} missing - cannot verify RNG reproduction"); return None
    prev = pd.read_csv(path)
    g = prev[prev.level == "guide"]
    agg = (pairs.groupby(["target_gene", "g_label_a"])
                .agg(other_mean_pair=("other_mean", "mean"),
                     same_pair=("same_a_mean", "mean")).reset_index())
    m = g.merge(agg, left_on=["target_gene", "g_label"],
                right_on=["target_gene", "g_label_a"], how="inner")
    d_other = np.abs(m.other_mean - m.other_mean_pair).max()
    d_same = np.abs(m.same_mean - m.same_pair).max()
    say(f"[{mod}] RNG reproduction check on {len(m)} guides: "
        f"max|other diff|={d_other:.3e} max|same diff|={d_same:.3e}")
    return {"n_guides_checked": int(len(m)), "max_abs_other_diff": float(d_other),
            "max_abs_same_diff": float(d_same)}


# ===================== (2) batch composition audit ==========================
def batch_audit(M):
    meta = pd.read_csv(f"{META}/metadata_full_crispri.csv.gz")
    inv = pd.read_csv(f"{META}/metadata_inventory_crispri.csv")
    say("metadata columns present in the CRISPRi object: " + "; ".join(
        f"{r['field']} [{r['class']}, {r['unique_values']} unique]"
        for _, r in inv.iterrows()))
    meta = meta.set_index("cell").loc[M.cells["cell"].values].reset_index()
    assert (meta["cell"].values == M.cells["cell"].values).all()
    assert (meta["Guide"].astype(str).values == M.cells["guide_label"].values).all()
    # a capture/lane label can also ride on the barcode itself
    meta["barcode_suffix"] = meta["cell"].str.replace(r"^[ACGTNacgtn]+", "", regex=True)
    meta.loc[meta["barcode_suffix"] == "", "barcode_suffix"] = "<none>"

    qc_cols = [c for c in meta.columns if pd.api.types.is_numeric_dtype(meta[c])]
    cand, notes = [], []
    for col in meta.columns:
        if col in ("cell", "Guide"):
            notes.append({"column": col, "candidate": False,
                          "reason": "cell identifier" if col == "cell" else
                                    "the treatment variable itself, not a batch label"})
            continue
        if col in qc_cols:
            notes.append({"column": col, "candidate": False,
                          "reason": "continuous QC metric, not a categorical batch label"})
            continue
        cand.append(col)
        notes.append({"column": col, "candidate": True,
                      "reason": "categorical cell-level annotation - could carry a capture, "
                                "replicate, transduction, lane or batch label"})
    say(f"candidate batch columns: {cand}")

    # ---- per-guide composition -------------------------------------------
    gmeta = M.tguides.set_index("group")[["target_gene", "spacer", "g_label"]]
    recs = []
    for gl, sub in meta.groupby("Guide"):
        r = {"guide_label": gl, "n_cells": len(sub),
             "is_control": bool(str(gl).startswith("INTERGENIC_CONTROL")),
             "target_gene": gmeta["target_gene"].get(gl, np.nan),
             "spacer": gmeta["spacer"].get(gl, np.nan),
             "g_label": gmeta["g_label"].get(gl, np.nan),
             "median_nCount_RNA": sub["nCount_RNA"].median(),
             "median_nFeature_RNA": sub["nFeature_RNA"].median(),
             "median_percent_mt": sub["percent.mt"].median()}
        for col in cand:
            vc = sub[col].astype(str).value_counts()
            for lev in sorted(meta[col].astype(str).unique()):
                n = int(vc.get(lev, 0))
                r[f"n__{col}__{lev}"] = n
                r[f"frac__{col}__{lev}"] = n / len(sub)
        recs.append(r)
    comp = pd.DataFrame(recs).sort_values(
        ["is_control", "target_gene", "g_label", "guide_label"]).reset_index(drop=True)
    comp.to_csv(f"{OUT}/guide_batch_composition.csv", index=False, float_format="%.6g")
    say(f"wrote {OUT}/guide_batch_composition.csv: {len(comp)} guide labels, "
        f"{len(cand)} candidate batch columns")

    # ---- candidate-column diagnostics ------------------------------------
    diag = []
    nguides = meta["Guide"].nunique()
    for col in cand:
        tab = pd.crosstab(meta["Guide"], meta[col].astype(str))
        nlev = int((tab.sum(axis=0) > 0).sum())
        one = int((tab.gt(0).sum(axis=1) == 1).sum())
        confounded = (one == nguides) and nlev > 1
        diag.append({"section": "candidate_columns", "column": col, "n_levels": nlev,
                     "levels": "|".join(sorted(meta[col].astype(str).unique())),
                     "n_guides": nguides, "guides_in_exactly_one_level": one,
                     "confounded_with_guide_identity": confounded,
                     "usable_for_stratification": (nlev > 1) and not confounded,
                     "reason": ("only one level - carries no batch information, every cell is in "
                                "the same stratum so stratification is the pooled estimate"
                                if nlev == 1 else
                                "every guide occupies exactly one level - guide identity and this "
                                "column are confounded BY CONSTRUCTION, so a within-level guide "
                                "contrast is uncomputable, not null" if confounded else
                                "more than one level and at least one guide spans levels")})
    for n in notes:
        diag.append({"section": "metadata_columns", "column": n["column"],
                     "usable_for_stratification": n["candidate"], "reason": n["reason"]})

    # ---- contingency + tests for PDHA1 and CTBP1 --------------------------
    cont, tests = [], []
    for tgt in ("PDHA1", "CTBP1"):
        gs = M.tguides[M.tguides["target_gene"] == tgt]
        sub = meta[meta["Guide"].isin(gs["group"])].copy()
        sub["g_label"] = sub["Guide"].map(gs.set_index("group")["g_label"])
        for col in cand:
            tab = pd.crosstab(sub["g_label"], sub[col].astype(str))
            for gi in tab.index:
                for lev in tab.columns:
                    cont.append({"section": "contingency", "target_gene": tgt,
                                 "column": col, "g_label": gi, "level": lev,
                                 "n_cells": int(tab.loc[gi, lev])})
            t = tab.loc[tab.sum(axis=1) > 0, tab.sum(axis=0) > 0]
            rec = {"section": "test", "target_gene": tgt, "column": col,
                   "table_shape": f"{t.shape[0]}x{t.shape[1]}",
                   "n_cells": int(t.values.sum())}
            if t.shape[0] < 2 or t.shape[1] < 2:
                rec.update({"test": "not_applicable", "statistic": np.nan, "dof": np.nan,
                            "p_value": np.nan, "min_expected_count": np.nan,
                            "note": "contingency table degenerate (a single guide row or a "
                                    "single non-empty level) - no guide x batch association "
                                    "can be tested"})
            else:
                chi2, p, dof, exp = stats.chi2_contingency(t.values)
                rec.update({"test": "chi2", "statistic": chi2, "dof": dof, "p_value": p,
                            "min_expected_count": float(exp.min()),
                            "note": "chi-square approximation unreliable (min expected < 5)"
                                    if exp.min() < 5 else ""})
                if t.shape == (2, 2):
                    orr, pf = stats.fisher_exact(t.values)
                    rec["fisher_p_value"] = pf
                    rec["fisher_odds_ratio"] = orr
            tests.append(rec)

    # ---- PDHA1 g3 - g4 heme contrast, stratified -------------------------
    strat = []
    tgt = "PDHA1"
    gs = M.tguides[M.tguides["target_gene"] == tgt].set_index("g_label")
    P, Mcal, n_eff = M.scores(tgt, "own", M.idx_cal)
    pidx = int(np.where(P == PROG)[0][0])
    is_member = PROG in M._mem["own"][2] and tgt in M._mem["own"][2][PROG]
    sd_cal = float(Mcal[:, pidx].std(ddof=1))
    _, Mcon, _ = M.scores(tgt, "own", M.idx_con)
    base = float(Mcon[:, pidx].mean())
    sc_all = np.full(len(M.cells), np.nan)
    for gi in ("g3", "g4"):
        ci = M.guide_cells[gs.loc[gi, "group"]]
        _, Mg, _ = M.scores(tgt, "own", ci)
        sc_all[ci] = Mg[:, pidx]
    ci3 = M.guide_cells[gs.loc["g3", "group"]]
    ci4 = M.guide_cells[gs.loc["g4", "group"]]
    z3 = (sc_all[ci3].mean() - base) / sd_cal
    z4 = (sc_all[ci4].mean() - base) / sd_cal
    strat.append({"section": "pooled_contrast", "target_gene": tgt, "programme": PROG,
                  "programme_members_measured": int(M._mem["own"][1][pidx]),
                  "target_is_programme_member": bool(is_member),
                  "column": "<pooled>", "level": "<all cells>",
                  "n_cells_g3": len(ci3), "n_cells_g4": len(ci4),
                  "mean_score_g3": float(sc_all[ci3].mean()),
                  "mean_score_g4": float(sc_all[ci4].mean()),
                  "z_g3": float(z3), "z_g4": float(z4),
                  "contrast_g3_minus_g4_control_sd": float(z3 - z4),
                  "sd_calibration": sd_cal, "computable": True,
                  "spacer_g3": gs.loc["g3", "spacer"], "spacer_g4": gs.loc["g4", "spacer"],
                  "reason": "pooled over all cells of each guide"})
    for col in cand:
        lv = meta[col].astype(str).values
        for lev in sorted(pd.unique(lv)):
            m3 = ci3[lv[ci3] == lev]; m4 = ci4[lv[ci4] == lev]
            comp_ok = len(m3) > 0 and len(m4) > 0
            z3s = (sc_all[m3].mean() - base) / sd_cal if len(m3) else np.nan
            z4s = (sc_all[m4].mean() - base) / sd_cal if len(m4) else np.nan
            strat.append({"section": "stratified_contrast", "target_gene": tgt,
                          "programme": PROG, "column": col, "level": lev,
                          "n_cells_g3": len(m3), "n_cells_g4": len(m4),
                          "mean_score_g3": float(sc_all[m3].mean()) if len(m3) else np.nan,
                          "mean_score_g4": float(sc_all[m4].mean()) if len(m4) else np.nan,
                          "z_g3": z3s, "z_g4": z4s,
                          "contrast_g3_minus_g4_control_sd": float(z3s - z4s) if comp_ok else np.nan,
                          "sd_calibration": sd_cal, "computable": comp_ok,
                          "both_strata_at_least_20_cells": bool(len(m3) >= 20 and len(m4) >= 20),
                          "reason": "" if comp_ok else
                                    f"g3 has {len(m3)} and g4 has {len(m4)} cells in this level - "
                                    "the two guides do not co-occur here, so no within-level "
                                    "contrast exists (uncomputable, not null)"})
    out = pd.concat([pd.DataFrame(diag), pd.DataFrame(cont), pd.DataFrame(tests),
                     pd.DataFrame(strat)], ignore_index=True)
    cols = (["section", "target_gene", "column", "level", "g_label", "n_cells"] +
            [c for c in out.columns if c not in
             ("section", "target_gene", "column", "level", "g_label", "n_cells")])
    out = out[cols]
    out.to_csv(f"{OUT}/pdha1_ctbp1_batch_stratified.csv", index=False, float_format="%.6g")
    say(f"wrote {OUT}/pdha1_ctbp1_batch_stratified.csv: {len(out)} rows")
    say(f"PDHA1 pooled heme contrast g3-g4 = {z3 - z4:.4f} control SD "
        f"(z_g3={z3:.4f}, z_g4={z4:.4f}, sd_cal={sd_cal:.5f})")
    return out, comp, diag


# ================================== main ====================================
Mi = Mod("crispri")
Mk = Mod("crisprko")
pi_, sk_i = pairwise(Mi)
pk_, sk_k = pairwise(Mk)
v_i = verify_against_collapsed(pi_, f"{RESP}/guide_agreement_60_60.csv", "crispri")
v_k = verify_against_collapsed(pk_, f"{RESP}/guide_agreement_60_60_crisprko.csv", "crisprko")
pairs = pd.concat([pi_, pk_], ignore_index=True)
pairs.to_csv(f"{OUT}/pairwise_agreement_60_60.csv", index=False, float_format="%.6g")
say(f"wrote {OUT}/pairwise_agreement_60_60.csv: {len(pairs)} ordered pairs "
    f"({len(pi_)} CRISPRi + {len(pk_)} CRISPRko)")

bs, comp, diag = batch_audit(Mi)
summary = {"n_pairs_total": int(len(pairs)),
           "n_pairs_crispri": int(len(pi_)), "n_pairs_crisprko": int(len(pk_)),
           "targets_crispri": int(pi_.target_gene.nunique()),
           "targets_crisprko": int(pk_.target_gene.nunique()),
           "skipped_crispri": [list(x) for x in sk_i],
           "skipped_crisprko": [list(x) for x in sk_k],
           "rng_reproduction_crispri": v_i, "rng_reproduction_crisprko": v_k,
           "seed": SEED, "n_resamples": N_RESAMPLE, "budget": BUDGET,
           "candidate_batch_columns": [d for d in diag if d["section"] == "candidate_columns"],
           "n_guide_labels_composition": int(len(comp))}
json.dump(summary, open(f"{OUT}/pairwise_batch_summary.json", "w"), indent=1, default=str)
open(f"{OUT}/pairwise_batch_log.txt", "w").write("\n".join(log) + "\n")
print("PAIRWISE_BATCH_OK")
