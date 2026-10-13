#!/usr/bin/env python3
"""20_export_h5ad_frozen.py

Put an external Perturb-seq h5ad into the frozen-export layout of 10_export_frozen.R, so
that 16_agreement_altsets.py and the rest of the response pipeline run on it unchanged.

The method is reproduced exactly, only the input format differs:
  - library size over ALL genes in the matrix, y = log(1 + 1e4 * x / lib)
  - a gene is retained if detected in >=1% of the CALIBRATION control cells
  - the non-targeting control cells are split into three disjoint pools (calibration,
    construction, evaluation), stratified within each control guide: that guide's cells are
    shuffled and dealt round-robin with a randomised starting phase
  - a cell's programme score is the MEAN of y over the programme's measured members, with
    the target gene removed from every programme it belongs to (done downstream)

Guides with fewer than `min_cells` cells are dropped, and a target is kept if at least two
of its guides survive - the external panels are smaller than the project's own, so dropping
a whole target because one guide is thin would waste most of the data.

Usage:
  python 20_export_h5ad_frozen.py <in.h5ad> <guide_col> <control_regex> <gmt> <outdir> <tag> [min_cells]
"""
import sys, os, re
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

H5, GCOL, CTRL_RE, GMT, OUT, TAG = sys.argv[1:7]
MIN_CELLS = int(sys.argv[7]) if len(sys.argv) > 7 else 120
SEED = 20260930
os.makedirs(OUT, exist_ok=True)


def say(m):
    print(m, flush=True)


A = ad.read_h5ad(H5)
X = A.X if sp.issparse(A.X) else sp.csr_matrix(A.X)
X = sp.csr_matrix(X)
genes = np.array(A.var_names, dtype=object)
guide = A.obs[GCOL].astype(str).values
keep_cell = ~pd.isna(guide) & ~np.isin(guide, ["nan", "None", ""])
X, guide = X[keep_cell], guide[keep_cell]
cellnames = np.array(A.obs_names, dtype=object)[keep_cell]
n_cells, n_genes = X.shape
say(f"{n_cells:,} cells x {n_genes:,} genes")

is_ctrl = np.array([bool(re.search(CTRL_RE, g, re.I)) for g in guide])
target = np.array([re.sub(r"g\d+$", "", re.sub(r"_p[A-Za-z0-9.\-]+$", "", g)) for g in guide], dtype=object)
target[is_ctrl] = None
say(f"{is_ctrl.sum():,} control cells across {len(set(guide[is_ctrl]))} control guides; "
    f"{len(set(target[~is_ctrl]))} targets")

# --- three disjoint control pools, stratified within each control guide ----
rng = np.random.default_rng(SEED)
pool = np.array([None] * n_cells, dtype=object)
for gl in sorted(set(guide[is_ctrl])):
    j = np.where(guide == gl)[0]
    j = rng.permutation(j)
    cyc = list(rng.permutation(["calibration", "construction", "evaluation"]))
    pool[j] = [cyc[i % 3] for i in range(len(j))]
calib = np.where(pool == "calibration")[0]
say(f"pools: calibration={int((pool=='calibration').sum())} "
    f"construction={int((pool=='construction').sum())} evaluation={int((pool=='evaluation').sum())}")

lib = np.asarray(X.sum(axis=1)).ravel()
assert (lib > 0).all(), "a cell has zero counts"
det = np.asarray((X[calib] > 0).sum(axis=0)).ravel() / len(calib)
keep_gene = det >= 0.01
gk = genes[keep_gene]
say(f"{keep_gene.sum():,} genes retained (detected in >=1% of {len(calib)} calibration controls)")

# --- scaled, log1p-transformed expression ---------------------------------
Xn = (sp.diags(1e4 / lib) @ X).tocsr()          # scale each CELL by its library size
targets_all = sorted({t for t in target if t is not None})
present = [t for t in targets_all if t in set(genes)]
gpos = {g: i for i, g in enumerate(genes)}
texp = pd.DataFrame({t: np.asarray(Xn[:, gpos[t]].todense()).ravel() for t in present})
texp.insert(0, "cell", cellnames)
texp.to_csv(f"{OUT}/target_expr_norm_{TAG}.csv.gz", index=False, float_format="%.7g")
say(f"{len(present)} of {len(targets_all)} target genes are in the matrix")

Xn = Xn[:, keep_gene]
Xn.data = np.log1p(Xn.data)

# --- per-guide cell counts, and which guides/targets survive ---------------
gcount = pd.Series(guide).value_counts()
ok_guide = {g for g in gcount.index if gcount[g] >= MIN_CELLS and not re.search(CTRL_RE, g, re.I)}
tg = pd.DataFrame({"guide": list(ok_guide)})
tg["target"] = [re.sub(r"g\d+$", "", re.sub(r"_p[A-Za-z0-9.\-]+$", "", g)) for g in tg.guide]
tg = tg[tg.target.isin(present)]
per = tg.groupby("target").guide.nunique()
usable = sorted(per[per >= 2].index)
tg = tg[tg.target.isin(usable)].sort_values(["target", "guide"]).reset_index(drop=True)
say(f"{len(tg)} guides with >={MIN_CELLS} cells across {len(usable)} usable targets "
    f"(>=2 qualifying guides, target gene measured)")

cells = pd.DataFrame({"cell": cellnames, "guide_label": guide,
                      "spacer": guide, "target_gene": target,
                      "is_control": is_ctrl, "pool": pool, "lib": lib})
cells.to_csv(f"{OUT}/cells_{TAG}.csv.gz", index=False)

ginfo = pd.DataFrame({"group": sorted(set(guide)),
                      "kind": "guide"})
ginfo["n_cells"] = ginfo.group.map(gcount)
ginfo["is_control"] = [bool(re.search(CTRL_RE, g, re.I)) for g in ginfo.group]
ginfo["spacer"] = ginfo.group
ginfo["target_gene"] = [None if c else re.sub(r"g\d+$", "", re.sub(r"_p[A-Za-z0-9.\-]+$", "", g))
                        for g, c in zip(ginfo.group, ginfo.is_control)]
ginfo.loc[~ginfo.group.isin(tg.guide) & ~ginfo.is_control, "target_gene"] = None
ginfo.to_csv(f"{OUT}/group_info_{TAG}.csv", index=False)

tt = pd.DataFrame({"target_gene": sorted(set(ginfo.target_gene.dropna()))})
tt["n_distinct_spacers"] = tt.target_gene.map(tg.groupby("target").guide.nunique())
tt["four_guide"] = tt.n_distinct_spacers >= 2          # "usable", not literally four
tt.to_csv(f"{OUT}/targets_{TAG}.csv", index=False)

# --- Hallmark programme sums ----------------------------------------------
sets, info = [], []
for line in open(GMT):
    f = line.rstrip("\n").split("\t")
    if len(f) <= 2:
        continue
    mem = sorted(set(f[2:]))
    meas = [m for m in mem if m in set(gk)]
    if not meas:
        continue
    sets.append((f[0], meas))
    info.append({"programme": f[0], "n_set_genes": len(mem), "n_measured": len(meas),
                 "measured_members": ";".join(meas)})
gki = {g: i for i, g in enumerate(gk)}
P = sp.lil_matrix((len(sets), len(gk)))
for k, (_, meas) in enumerate(sets):
    for m in meas:
        P[k, gki[m]] = 1.0
S = (sp.csr_matrix(P) @ Xn.T).T.toarray()
d = pd.DataFrame(S, columns=[s[0] for s in sets])
d.insert(0, "cell", cellnames)
d.to_csv(f"{OUT}/programme_sums_own_{TAG}.csv.gz", index=False, float_format="%.7g")
pd.DataFrame(info).to_csv(f"{OUT}/programme_info_own_{TAG}.csv", index=False)
say(f"{len(sets)} programmes written")
print("EXPORT_H5AD_OK")
