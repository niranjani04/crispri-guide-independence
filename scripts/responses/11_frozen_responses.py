#!/usr/bin/env python3
"""11_frozen_responses.py -- implement the project's frozen response method on the
compact matrices exported by 10_export_frozen.R.

Usage: python 11_frozen_responses.py <export_dir> <out_dir> [sceptre_csv]
"""
import sys, os, json, math
import numpy as np
import pandas as pd

EXP, OUT = sys.argv[1], sys.argv[2]
SCEPTRE = sys.argv[3] if len(sys.argv) > 3 else None
SEED = 20260930
N_RESAMPLE = 100
BUDGET = 60
os.makedirs(OUT, exist_ok=True)
log = []


def say(msg):
    print(msg, flush=True)
    log.append(msg)


def add_g_label(df, spacer_col="spacer", target_col="target_gene"):
    """g1..gn by ALPHABETICAL SPACER ORDER within target (the notebooks' convention)."""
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
        self.S = {}
        self.pinfo = {}
        for tag in ("own", "common"):
            s = pd.read_csv(f"{EXP}/programme_sums_{tag}_{mod}.csv.gz")
            assert (s["cell"].values == self.cells["cell"].values).all()
            self.S[tag] = s.drop(columns=["cell"])
            self.pinfo[tag] = pd.read_csv(f"{EXP}/programme_info_{tag}_{mod}.csv")
        self.gmean_norm = pd.read_csv(f"{EXP}/group_gene_mean_norm_{mod}.csv.gz").set_index("group")
        self.gmean_log = pd.read_csv(f"{EXP}/group_gene_mean_log1p_{mod}.csv.gz").set_index("group")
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
        say(f"[{mod}] cells={len(self.cells)} target_guides={len(self.tguides)} "
            f"controls={int(self.cells['is_control'].sum())} "
            f"pools cal/con/eval={len(self.idx_cal)}/{len(self.idx_con)}/{len(self.idx_eval)} "
            f"four_guide_targets={len(self.four)}")

    # ---- programme scoring with the target gene excluded -------------------
    def cache_members(self):
        self._mem = {}
        self._Sv = {}
        for tag in ("own", "common"):
            pi = self.pinfo[tag]
            mem = {}
            for r in pi.itertuples():
                mm = r.measured_members
                mem[r.programme] = set(str(mm).split(";")) if isinstance(mm, str) else set()
            self._mem[tag] = (pi["programme"].values,
                              pi["n_measured"].values.astype(float), mem)
            self._Sv[tag] = np.asarray(self.S[tag].values, dtype=np.float64)
        self._texpv = {c: self.texp[c].values.astype(np.float64) for c in self.texp.columns}

    def scores(self, target, tag, rows):
        """cell-level programme scores for `rows`, target gene excluded.
        returns (programme names, matrix rows x P, n_eff)"""
        P, n_meas, mem = self._mem[tag]
        flag = np.array([1.0 if target in mem[p] else 0.0 for p in P])
        n_eff = n_meas - flag
        Ssub = self._Sv[tag][rows, :]
        yT = (np.log1p(self._texpv[target][rows]) if target in self._texpv
              else np.zeros(len(rows)))
        M = (Ssub - flag[None, :] * yT[:, None]) / np.where(n_eff > 0, n_eff, np.nan)[None, :]
        return P, M, n_eff


def cosine_dist(A, B):
    """1 - cosine similarity, rowwise between A (n x p) and B (m x p) -> n x m"""
    an = A / np.linalg.norm(A, axis=1, keepdims=True)
    bn = B / np.linalg.norm(B, axis=1, keepdims=True)
    return 1.0 - an @ bn.T


# ============================ per-guide gene LFC =============================
def gene_lfc(M, mod_tag):
    genes = M.gmean_norm.columns.values
    con = M.gmean_norm.loc["POOL_construction"].values
    allc = M.gmean_norm.loc["POOL_allcontrols"].values
    conl = M.gmean_log.loc["POOL_construction"].values
    frames = []
    for r in M.tguides.itertuples():
        g = M.gmean_norm.loc[r.group].values
        gl = M.gmean_log.loc[r.group].values
        with np.errstate(divide="ignore", invalid="ignore"):
            l1 = np.log2(np.where(g > 0, g, np.nan) / np.where(con > 0, con, np.nan))
            l2 = np.log2(np.where(g > 0, g, np.nan) / np.where(allc > 0, allc, np.nan))
        frames.append(pd.DataFrame({
            "target_gene": r.target_gene, "guide_label": r.group, "spacer": r.spacer,
            "g_label": r.g_label, "n_cells": r.n_cells, "gene": genes,
            "mean_norm_guide": np.float32(g), "mean_norm_construction_control": np.float32(con),
            "lfc_log2_vs_construction": np.float32(l1),
            "lfc_log2_vs_all_controls": np.float32(l2),
            "delta_mean_log1p_vs_construction": np.float32(gl - conl)}))
    t = pd.concat(frames, ignore_index=True)
    f = f"{OUT}/per_guide_gene_lfc{mod_tag}.csv.gz"
    t.to_csv(f, index=False, float_format="%.6g")
    say(f"wrote {f}: {len(t)} rows, {t['guide_label'].nunique()} guides, {len(genes)} genes")
    return t


# ====================== per-guide programme vectors =========================
def programme_vectors(M, mod_tag, tag="own"):
    rows_all = np.arange(len(M.cells))
    recs, zrows, kept_counts = [], [], []
    for target, sub in M.tguides.groupby("target_gene"):
        if target not in M.texp.columns:
            say(f"  !! {M.mod} target {target} absent from assay - programme vectors skipped")
            continue
        P, Mcal, n_eff = M.scores(target, tag, M.idx_cal)
        sd = Mcal.std(axis=0, ddof=1)
        keep = (n_eff >= 10) & np.isfinite(sd) & (sd > 0)
        kept_counts.append(int(keep.sum()))
        _, Mcon, _ = M.scores(target, tag, M.idx_con)
        base = Mcon.mean(axis=0)
        tcal = M.texp[target].values[M.idx_cal].mean()
        for r in sub.itertuples():
            rows = M.guide_cells[r.group]
            _, Mg, _ = M.scores(target, tag, rows)
            z = (Mg.mean(axis=0) - base) / sd
            z = np.where(keep, z, np.nan)
            tg = M.texp[target].values[rows]
            recs.append({"modality": M.mod, "target_gene": target, "guide_label": r.group,
                         "spacer": r.spacer, "g_label": r.g_label, "n_cells": len(rows),
                         "n_programmes_used": int(keep.sum()),
                         "response_norm": float(np.linalg.norm(z[keep])),
                         "target_log2_ratio_vs_calibration": float(np.log2(tg.mean() / tcal))
                         if tg.mean() > 0 and tcal > 0 else np.nan,
                         "target_detection_fraction": float((tg > 0).mean()),
                         "target_mean_norm": float(tg.mean()),
                         "target_mean_norm_calibration": float(tcal)})
            zrows.append(pd.Series(z, index=P))
    out = pd.concat([pd.DataFrame(recs).reset_index(drop=True),
                     pd.DataFrame(zrows).reset_index(drop=True)], axis=1)
    f = f"{OUT}/per_guide_programme_vectors{mod_tag}.csv"
    out.to_csv(f, index=False, float_format="%.6g")
    say(f"wrote {f}: {len(out)} guides; programmes retained per target "
        f"min={min(kept_counts)} max={max(kept_counts)} median={int(np.median(kept_counts))}")
    return out, kept_counts


# ===================== same / other / E at the 60+60 budget ==================
def agreement(M, mod_tag, tag="own"):
    rng = np.random.default_rng(SEED)
    rows_out, tgt_out = [], []
    for target in M.four:
        sub = M.tguides[M.tguides["target_gene"] == target]
        if target not in M.texp.columns:
            say(f"  !! {M.mod} {target} absent from assay - agreement skipped")
            continue
        P, Mcal, n_eff = M.scores(target, tag, M.idx_cal)
        sd = Mcal.std(axis=0, ddof=1)
        keep = (n_eff >= 10) & np.isfinite(sd) & (sd > 0)
        sdk = sd[keep]
        _, Mcon, _ = M.scores(target, tag, M.idx_con)
        _, Mev, _ = M.scores(target, tag, M.idx_eval)
        b_con = Mcon.mean(axis=0)[keep]
        b_ev = Mev.mean(axis=0)[keep]
        gnames, cellmats = [], []
        for r in sub.itertuples():
            rows = M.guide_cells[r.group]
            _, Mg, _ = M.scores(target, tag, rows)
            gnames.append((r.group, r.spacer, r.g_label, len(rows)))
            cellmats.append(Mg[:, keep])
        ng = len(gnames)
        small = [g[0] for g, mm in zip(gnames, cellmats) if mm.shape[0] < 2 * BUDGET]
        if small:
            say(f"  !! {M.mod} {target}: guides with <{2*BUDGET} cells {small} - target skipped")
            continue
        same = np.zeros((ng, N_RESAMPLE)); other = np.zeros((ng, N_RESAMPLE))
        rn = np.zeros((ng, N_RESAMPLE)); cnm = np.zeros((ng, N_RESAMPLE))
        for it in range(N_RESAMPLE):
            Vc = np.empty((ng, keep.sum())); Vr = np.empty((ng, keep.sum()))
            for k, mm in enumerate(cellmats):
                pick = rng.permutation(mm.shape[0])[:2 * BUDGET]
                Vc[k] = (mm[pick[:BUDGET]].mean(axis=0) - b_con) / sdk
                Vr[k] = (mm[pick[BUDGET:]].mean(axis=0) - b_ev) / sdk
            D = cosine_dist(Vc, Vr)
            same[:, it] = np.diag(D)
            if ng > 1:
                off = D.copy(); np.fill_diagonal(off, np.nan)
                other[:, it] = np.nanmean(off, axis=1)
            else:
                other[:, it] = np.nan
            cnm[:, it] = np.linalg.norm(Vc, axis=1)
            rn[:, it] = np.linalg.norm(Vr, axis=1)
        for k, (gname, sp, gl, nc) in enumerate(gnames):
            rows_out.append({"modality": M.mod, "level": "guide", "target_gene": target,
                             "guide_label": gname, "spacer": sp, "g_label": gl, "n_cells": nc,
                             "n_programmes": int(keep.sum()), "n_resamples": N_RESAMPLE,
                             "budget_cells_per_side": BUDGET,
                             "same_mean": same[k].mean(), "same_median": np.median(same[k]),
                             "other_mean": np.nanmean(other[k]), "other_median": np.nanmedian(other[k]),
                             "E_mean": np.nanmean(other[k] - same[k]),
                             "E_median": np.nanmedian(other[k] - same[k]),
                             "construction_norm_mean": cnm[k].mean(),
                             "reference_norm_mean": rn[k].mean()})
        sm = same.mean(axis=0); om = np.nanmean(other, axis=0)
        tgt_out.append({"modality": M.mod, "level": "target", "target_gene": target,
                        "guide_label": "<all guides>", "spacer": np.nan, "g_label": np.nan,
                        "n_cells": sum(g[3] for g in gnames), "n_programmes": int(keep.sum()),
                        "n_resamples": N_RESAMPLE, "budget_cells_per_side": BUDGET,
                        "same_mean": same.mean(), "same_median": np.median(sm),
                        "other_mean": np.nanmean(other), "other_median": np.nanmedian(om),
                        "E_mean": np.nanmean(other) - same.mean(),
                        "E_median": np.nanmedian(om - sm),
                        "construction_norm_mean": cnm.mean(),
                        "reference_norm_mean": rn.mean()})
    out = pd.concat([pd.DataFrame(tgt_out), pd.DataFrame(rows_out)], ignore_index=True)
    f = f"{OUT}/guide_agreement_60_60{mod_tag}.csv"
    out.to_csv(f, index=False, float_format="%.6g")
    t = out[out.level == "target"]
    say(f"wrote {f}: {len(t)} targets, {(out.level=='guide').sum()} guides; "
        f"targets with same_mean>0.75 = {int((t.same_mean>0.75).sum())}/{len(t)}")
    return out


# ============== harmonised cross-modality vectors (notebook 09) ==============
def harmonised(Mi, Mk):
    common_targets = sorted(set(Mi.four) & set(Mk.four))
    say(f"comparable four-guide targets in both modalities: {len(common_targets)} "
        f"{common_targets}")
    only_i = sorted(set(Mi.four) - set(Mk.four))
    say(f"four-guide in CRISPRi only: {only_i}")
    recs, zrows = [], []
    for target in common_targets:
        parts = {}
        ok = True
        for M in (Mi, Mk):
            if target not in M.texp.columns:
                ok = False; break
            P, Mcal, n_eff = M.scores(target, "common", M.idx_cal)
            sd = Mcal.std(axis=0, ddof=1)
            var = Mcal.var(axis=0, ddof=1)
            _, Mcon, _ = M.scores(target, "common", M.idx_con)
            parts[M.mod] = dict(P=P, n_eff=n_eff, sd=sd, var=var, base=Mcon.mean(axis=0))
        if not ok:
            say(f"  !! {target} missing in one modality - harmonised vectors skipped"); continue
        pi, pk = parts[Mi.mod], parts[Mk.mod]
        assert (pi["P"] == pk["P"]).all()
        keep = ((pi["n_eff"] >= 10) & (pk["n_eff"] >= 10)
                & np.isfinite(pi["sd"]) & np.isfinite(pk["sd"]) & (pi["sd"] > 0) & (pk["sd"] > 0))
        scale = np.sqrt((pi["var"] + pk["var"]) / 2.0)
        for M, pp in ((Mi, pi), (Mk, pk)):
            sub = M.tguides[M.tguides["target_gene"] == target]
            for r in sub.itertuples():
                rows = M.guide_cells[r.group]
                _, Mg, _ = M.scores(target, "common", rows)
                z = (Mg.mean(axis=0) - pp["base"]) / scale
                z = np.where(keep, z, np.nan)
                recs.append({"modality": M.mod, "target_gene": target, "guide_label": r.group,
                             "spacer": r.spacer, "g_label": r.g_label, "n_cells": len(rows),
                             "n_programmes_used": int(keep.sum()),
                             "response_norm_common_scale": float(np.linalg.norm(z[keep]))})
                zrows.append(pd.Series(z, index=pi["P"]))
    out = pd.concat([pd.DataFrame(recs).reset_index(drop=True),
                     pd.DataFrame(zrows).reset_index(drop=True)], axis=1)
    f = f"{OUT}/programme_vectors_harmonised.csv"
    out.to_csv(f, index=False, float_format="%.6g")
    say(f"wrote {f}: {len(out)} guide-modality rows over {len(common_targets)} targets")
    return out, common_targets


# ============================ SCEPTRE cross-check ===========================
def sceptre_check(lfc, path):
    from scipy.stats import pearsonr, spearmanr
    sc = pd.read_csv(path, usecols=["response_id", "grna_id", "grna_target", "pass_qc",
                                    "p_value", "log_2_fold_change", "significant"])
    say(f"sceptre rows={len(sc)} guides={sc.grna_id.nunique()} genes={sc.response_id.nunique()}")
    sc["spacer"] = sc["grna_id"].str.extract(r"_([ACGT]{20})$")[0]
    say(f"sceptre guides with a parsed 20-nt spacer: {sc.spacer.notna().sum()} rows, "
        f"{sc.loc[sc.spacer.notna(),'spacer'].nunique()} spacers")
    mine = lfc[["spacer", "g_label", "target_gene", "guide_label", "gene",
                "lfc_log2_vs_all_controls", "lfc_log2_vs_construction"]]
    j = mine.merge(sc[["spacer", "response_id", "log_2_fold_change", "p_value", "pass_qc",
                       "significant"]],
                   left_on=["spacer", "gene"], right_on=["spacer", "response_id"], how="inner")
    say(f"joined pairs (by spacer + gene) = {len(j)}; spacers matched = {j.spacer.nunique()}")
    j.to_csv(f"{OUT}/sceptre_join_pairs.csv.gz", index=False, float_format="%.6g")
    recs = []

    def corr(d, label, guide=None, tgt=None):
        d = d[np.isfinite(d.lfc_log2_vs_all_controls) & np.isfinite(d.log_2_fold_change)]
        if len(d) < 10:
            return
        e = d[np.isfinite(d.lfc_log2_vs_construction)]
        recs.append({"level": label, "guide_label": guide, "target_gene": tgt, "n_pairs": len(d),
                     "pearson_r": pearsonr(d.lfc_log2_vs_all_controls, d.log_2_fold_change)[0],
                     "spearman_rho": spearmanr(d.lfc_log2_vs_all_controls, d.log_2_fold_change)[0],
                     "n_pairs_construction": len(e),
                     "pearson_r_vs_construction_pool":
                         pearsonr(e.lfc_log2_vs_construction, e.log_2_fold_change)[0]
                         if len(e) >= 10 else np.nan,
                     "median_abs_diff": float(np.median(np.abs(d.lfc_log2_vs_all_controls
                                                               - d.log_2_fold_change)))})
    corr(j, "all_pairs")
    corr(j[j.pass_qc.astype(str).str.upper() == "TRUE"], "pass_qc_only")
    corr(j[j.significant.astype(str).str.upper() == "TRUE"], "sceptre_significant_only")
    for g, d in j.groupby("guide_label"):
        corr(d, "guide", guide=g, tgt=d.target_gene.iloc[0])
    out = pd.DataFrame(recs)
    out.to_csv(f"{OUT}/sceptre_crosscheck.csv", index=False, float_format="%.6g")
    a = out[out.level == "all_pairs"]
    say(f"wrote {OUT}/sceptre_crosscheck.csv: overall pearson r="
        f"{a.pearson_r.iloc[0]:.4f} spearman={a.spearman_rho.iloc[0]:.4f} n={int(a.n_pairs.iloc[0])}")
    return out


# ================================== main ====================================
Mi = Mod("crispri"); Mi.cache_members()
lfc_i = gene_lfc(Mi, "")
pv_i, kept_i = programme_vectors(Mi, "")
ag_i = agreement(Mi, "")
summary = {"n_cells_total_crispri": int(len(Mi.cells)),
           "n_cells_panel_plus_controls": int(Mi.cells["in_panel"].sum()),
           "n_intergenic_control_cells": int(Mi.cells["is_control"].sum()),
           "control_pool_sizes": {"calibration": int(len(Mi.idx_cal)),
                                  "construction": int(len(Mi.idx_con)),
                                  "evaluation": int(len(Mi.idx_eval))},
           "n_genes_retained_crispri": int(Mi.gmean_norm.shape[1]),
           "n_target_guides_crispri": int(len(Mi.tguides)),
           "four_guide_targets_crispri": Mi.four,
           "n_programmes_retained_per_target": {"min": min(kept_i), "max": max(kept_i),
                                                "median": int(np.median(kept_i))},
           "seed": SEED}

if os.path.exists(f"{EXP}/cells_crisprko.csv.gz"):
    Mk = Mod("crisprko"); Mk.cache_members()
    lfc_k = gene_lfc(Mk, "_crisprko")
    pv_k, kept_k = programme_vectors(Mk, "_crisprko")
    ag_k = agreement(Mk, "_crisprko")
    hz, comparable = harmonised(Mi, Mk)
    summary.update({"n_cells_total_crisprko": int(len(Mk.cells)),
                    "n_intergenic_control_cells_crisprko": int(Mk.cells["is_control"].sum()),
                    "n_genes_retained_crisprko": int(Mk.gmean_norm.shape[1]),
                    "n_target_guides_crisprko": int(len(Mk.tguides)),
                    "four_guide_targets_crisprko": Mk.four,
                    "n_crisprko_comparable_targets": len(comparable),
                    "comparable_targets": comparable,
                    "crisprko_control_pool_sizes": {"calibration": int(len(Mk.idx_cal)),
                                                    "construction": int(len(Mk.idx_con)),
                                                    "evaluation": int(len(Mk.idx_eval))}})
else:
    say("!! CRISPRko export absent - ko arm not run")

if SCEPTRE and os.path.exists(SCEPTRE):
    sc = sceptre_check(lfc_i, SCEPTRE)
    summary["sceptre_obtained"] = True
    a = sc[sc.level == "all_pairs"].iloc[0]
    summary["sceptre"] = {"n_pairs": int(a.n_pairs), "pearson_r": float(a.pearson_r),
                          "spearman_rho": float(a.spearman_rho)}
else:
    summary["sceptre_obtained"] = False
    say("!! SCEPTRE file absent")

# verification against the notebook numbers
t = ag_i[ag_i.level == "target"].set_index("target_gene")
for tgt in ("PDHA1", "CTBP1", "RPL29", "MPG"):
    if tgt in t.index:
        r = t.loc[tgt]
        say(f"VERIFY {tgt}: same_mean={r.same_mean:.4f} same_median={r.same_median:.4f} "
            f"E_mean={r.E_mean:.4f} E_median={r.E_median:.4f}")
summary["targets_same_gt_0.75"] = int((t.same_mean > 0.75).sum())
summary["n_targets_agreement"] = int(len(t))
g = ag_i[(ag_i.level == "guide") & (ag_i.target_gene == "CTBP1")]
for r in g.itertuples():
    say(f"VERIFY CTBP1 {r.g_label}: same={r.same_mean:.4f} other={r.other_mean:.4f} "
        f"ref_norm={r.reference_norm_mean:.4f}")
summary["ctbp1_guides"] = g[["g_label", "spacer", "same_mean", "other_mean",
                             "reference_norm_mean"]].to_dict("records")
json.dump(summary, open(f"{OUT}/responses_summary.json", "w"), indent=1, default=str)
open(f"{OUT}/responses_run_log.txt", "w").write("\n".join(log) + "\n")
print("ANALYSIS_OK")
