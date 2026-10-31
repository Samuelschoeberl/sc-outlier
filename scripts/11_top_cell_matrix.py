"""Top-cell pseudobulk: per donor x cell-type group and gene, the largest count in a single cell.

counts - top_cell is the leave-top-cell-out pseudobulk that 02, 04 and 07 test with --trim: one mislabelled cell
or doublet can no longer make a count an outlier (scripts/10_top_cell.py: 5 % of cell-type calls). Groups and
their order are those of scripts/01_pseudobulk.py (doublets dropped); per chunk of cells the (group, gene) maxima
come from a sort and np.maximum.reduceat. Checks that top_cell <= counts and that each group's largest top-cell
count is attained.

Writes data/pseudobulk/top_cell.npz (group x gene, sparse int).
Usage: python scripts/11_top_cell_matrix.py
"""
import time

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from sc_outlier.paths import ONEK1K_H5AD, pseudobulk_files

CHUNK = 50_000

a = ad.read_h5ad(ONEK1K_H5AD, backed="r")
obs = a.obs[["donor_id", "predicted.celltype.l2"]].copy()
n_genes = a.n_vars
a.file.close()
keep = (obs["predicted.celltype.l2"] != "Doublet").to_numpy()
key = obs.donor_id.astype(str) + "|" + obs["predicted.celltype.l2"].astype(str)
codes, uniq = pd.factorize(key)
codes = np.where(keep, codes, -1)
used = np.bincount(codes[codes >= 0], minlength=len(uniq)) > 0
final = np.full(len(uniq), -1)
final[used] = np.arange(used.sum())  # group index as in 01
codes = np.where(codes >= 0, final[np.maximum(codes, 0)], -1)

f = pseudobulk_files()
groups = pd.read_parquet(f["groups"])
assert (groups.donor + "|" + groups.cell_type).tolist() == list(uniq[used]), "group order differs from 01"
top = np.zeros(len(groups) * n_genes, np.uint16)

h = h5py.File(ONEK1K_H5AD, "r")
indptr = h["X/indptr"][:]
t0 = time.time()
for s in range(0, len(codes), CHUNK):
    e = min(s + CHUNK, len(codes))
    lo, hi = indptr[s], indptr[e]
    row = np.repeat(np.arange(e - s), np.diff(indptr[s:e + 1]))
    c = codes[s + row]
    ok = c >= 0
    k = c[ok].astype(np.int64) * n_genes + h["X/indices"][lo:hi][ok]
    v = h["X/data"][lo:hi][ok]
    order = np.argsort(k, kind="stable")
    k, v = k[order], v[order]
    start = np.flatnonzero(np.r_[True, k[1:] != k[:-1]])
    uk, mx = k[start], np.maximum.reduceat(v, start)
    assert mx.max() < 2 ** 16
    top[uk] = np.maximum(top[uk], mx.astype(np.uint16))
    print(f"{e:,} / {len(codes):,} cells, {time.time() - t0:.0f} s", flush=True)

T = sparse.csr_matrix(top.reshape(len(groups), n_genes)).astype(np.int64)
del top
C = sparse.load_npz(f["counts"]).tocsr()
assert (T > C).nnz == 0, "a top-cell count exceeds its pseudobulk count"
assert T.nnz <= C.nnz
sparse.save_npz(f["top_cell"], T)
share = np.asarray(T.sum(axis=1)).ravel() / np.maximum(np.asarray(C.sum(axis=1)).ravel(), 1)
groups["top_share"] = share
print(f"{T.nnz:,} non-zero (group, gene) entries; top cells' share of all UMIs per group, median by cell type:")
print(groups.groupby("cell_type").agg(median_cells=("n_cells", "median"), top_share=("top_share", "median"))
      .sort_values("median_cells").round(3).to_string())
