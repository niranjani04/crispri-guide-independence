"""Readers for the interim sparse export.

RECONSTRUCTED from the access patterns in notebooks 01-09; this is not the authors'
original module. The on-disk layout it targets is the one the notebooks read directly:

    cells.csv                 one row per cell
    genes_all.csv             one column, `gene`, in assay row order
    counts_csc_i.int32.bin    dgCMatrix @i  (gene row indices)
    counts_csc_p.float64.bin  dgCMatrix @p  (column pointers, one per cell + 1)
    counts_csc_x.int32.bin    dgCMatrix @x  (counts)

The matrix is genes x cells, so np.diff(indptr) is the number of genes detected in each
cell -- which is what notebook 01 asserts against `n_genes_detected`.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix


def load_cells(data_dir):
    df = pd.read_csv(Path(data_dir) / "cells.csv")
    if "is_control" in df.columns and df.is_control.dtype != bool:
        df["is_control"] = df.is_control.astype(str).str.upper().isin(["TRUE", "1"])
    return df


def load_genes(data_dir):
    return pd.read_csv(Path(data_dir) / "genes_all.csv")


def load_counts_csc(data_dir):
    d = Path(data_dir)
    indices = np.asarray(np.memmap(d / "counts_csc_i.int32.bin", dtype="<i4", mode="r"))
    indptr = np.fromfile(d / "counts_csc_p.float64.bin", dtype="<f8").astype(np.int64)
    values = np.asarray(np.memmap(d / "counts_csc_x.int32.bin", dtype="<i4", mode="r"))
    n_genes = len(load_genes(d))
    n_cells = len(indptr) - 1
    return csc_matrix((values, indices, indptr), shape=(n_genes, n_cells))


def read_gmt(path):
    sets = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 2:
                sets[f[0]] = f[2:]
    return sets


def load_yaml(path):
    """Read a YAML config. RECONSTRUCTED: required by scripts/13_run_guide_transfer.py."""
    import yaml
    with open(path) as fh:
        return yaml.safe_load(fh)
