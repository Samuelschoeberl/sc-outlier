"""Calls driven by one cell: share of a called pseudobulk count that comes from its top cell, and the call without it.

A pseudobulk count is a sum over cells, so one mislabelled cell or doublet can make it an outlier (a plasma cell
labelled CD4 Naive brings ~1,000 IGHM UMIs). For each call (BY < 5 %) of a cell-type test in 04, the matrix is
streamed once as in scripts/01_pseudobulk.py, keeping per (group, gene) the total, the top cell's count and that
cell. Then each cell-type test is re-run (as in 02 / 04) with the called counts minus their top cell; the other
counts are unchanged.

Single-cell filter: a call is dropped (single_cell = True) when its top cell holds > 50 % of the count and it is not
called without that cell. This costs <= 0.8 points of benchmark 1's recall; testing a leave-top-cell-out pseudobulk
instead (02 / 04 / 07 --trim) costs 5 and reshuffles the other calls.

Writes results/top_cell_calls.csv (one row per call: total, top cell share, top cell metadata, p and call without
it, single_cell). Needs data/outliers/outliers.parquet (04) and the h5ad.
SVD ranks and lead-eQTL genotypes as in 02 (paths.svd_ranks, genotypes.cis_covariates).
Usage: python scripts/10_top_cell.py
"""
import time

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from sc_outlier.genotypes import cis_covariates
from sc_outlier.methods import calls_by, nb_expression
from sc_outlier.paths import DATA, ONEK1K_H5AD, RESULTS, pseudobulk_files, svd_ranks

CHUNK = 50_000

calls = pd.read_parquet(DATA / "outliers/outliers.parquet").query("p_by < 0.05 and cell_type != 'bulk'")
calls = calls.reset_index(drop=True)
a = ad.read_h5ad(ONEK1K_H5AD, backed="r")
obs = a.obs[["donor_id", "predicted.celltype.l2", "nCount_RNA", "predicted.celltype.l2.score"]].copy()
obs.columns = ["donor", "cell_type", "umis", "score"]
n_genes = a.n_vars
a.file.close()
key = obs.donor.astype(str) + "|" + obs.cell_type.astype(str)
codes, uniq = pd.factorize(key)
code_of = {k: i for i, k in enumerate(uniq)}
call_key = np.array([code_of[f"{r.donor}|{r.cell_type}"] * n_genes + r.gene for r in calls.itertuples()], np.int64)
order = np.argsort(call_key)
sorted_keys = call_key[order]
genes = np.unique(calls.gene)

total = np.zeros(len(calls))
top = np.zeros(len(calls))
top_cell = np.full(len(calls), -1)
f = h5py.File(ONEK1K_H5AD, "r")
indptr = f["X/indptr"][:]
t0 = time.time()
for s in range(0, len(codes), CHUNK):
    e = min(s + CHUNK, len(codes))
    lo, hi = indptr[s], indptr[e]
    X = sparse.csr_matrix((f["X/data"][lo:hi], f["X/indices"][lo:hi], indptr[s:e + 1] - lo), shape=(e - s, n_genes))
    X = X[:, genes].tocoo()
    k = codes[s + X.row].astype(np.int64) * n_genes + genes[X.col]
    pos = np.searchsorted(sorted_keys, k)
    hit = (pos < len(sorted_keys)) & (sorted_keys[np.minimum(pos, len(sorted_keys) - 1)] == k)
    ix, v, cell = order[pos[hit]], X.data[hit], s + X.row[hit]
    np.add.at(total, ix, v)
    for i, val, cl in zip(ix, v, cell):  # few hits per chunk
        if val > top[i]:
            top[i], top_cell[i] = val, cl
    print(f"{e:,} / {len(codes):,} cells, {time.time() - t0:.0f} s", flush=True)

calls["total"], calls["top"], calls["top_share"] = total, top, top / np.maximum(total, 1)
calls["top_umis"] = obs.umis.to_numpy()[top_cell]
calls["top_score"] = obs.score.to_numpy()[top_cell]

# --- re-test without the top cell ------------------------------------------------------------------
pb = pseudobulk_files()
C = sparse.load_npz(pb["counts"]).tocsr()
groups = pd.read_parquet(pb["groups"])
ok = groups[groups.n_cells >= 5]
calls["p_wo_top"], calls["called_wo_top"] = np.nan, False
for t, ct in calls.groupby("cell_type"):
    g = ok[ok.cell_type == t]
    X = C[g.index.to_numpy()].toarray().T.astype(np.float64)
    keep = (X >= 10).mean(axis=1) >= 0.25
    gi, X = np.flatnonzero(keep), X[keep]
    d_ix = {d: j for j, d in enumerate(g.donor)}
    i = np.searchsorted(gi, ct.gene.to_numpy())
    j = ct.donor.map(d_ix).to_numpy()
    assert np.array_equal(X[i, j], ct.total.to_numpy()), t
    X[i, j] -= ct.top.to_numpy()
    P, _ = nb_expression(X, q=svd_ranks()[t], cis=cis_covariates(t, gi, g.donor.to_numpy()))
    calls.loc[ct.index, "p_wo_top"] = P[i, j]
    calls.loc[ct.index, "called_wo_top"] = calls_by(P)[i, j]
    print(f"{t}: {len(ct)} calls, {calls.loc[ct.index, 'called_wo_top'].mean():.0%} remain without their top cell", flush=True)

calls["single_cell"] = (calls.top_share > 0.5) & ~calls.called_wo_top  # the filter: drop these calls
calls.drop(columns=["p_by"]).to_csv(RESULTS / "top_cell_calls.csv", index=False)
pd.set_option("display.width", 200)
calls["dir"] = np.where(calls.direction > 0, "over", "under")
calls["share_bin"] = pd.cut(calls.top_share, [0, 0.1, 0.25, 0.5, 0.9, 1.0], include_lowest=True)
print("\nCalls by the top cell's share of the count")
print(calls.groupby(["dir", "share_bin"], observed=True).agg(calls=("gene", "size"), remain=("called_wo_top", "mean")).round(2))
one = calls[(calls.top_share > 0.5) & ~calls.called_wo_top]
print(f"\n{len(one)} of {len(calls)} cell-type calls ({len(one) / len(calls):.0%}) have > 50 % of the count in one cell "
      f"and are not called without it; their genes: {one.gene_name.str.split('_').str[0].value_counts().head(15).to_dict()}")
print("by cell type:", one.cell_type.value_counts().to_dict())
print(f"top cells of these calls: median UMIs {one.top_umis.median():.0f} (all cells {obs.umis.median():.0f}), "
      f"median Azimuth score {one.top_score.median():.2f} (all cells {obs.score.median():.2f})")
