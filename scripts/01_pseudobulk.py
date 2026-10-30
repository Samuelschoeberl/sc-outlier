"""Pseudobulk OneK1K: sum raw UMI counts per donor x cell type (Azimuth l2 label), streamed in chunks of cells.

The count matrix has 1.2 billion non-zeros (~14 GB in memory), so cells are read in row slices of the CSR
matrix and summed with a sparse group-indicator product. Doublets are dropped. Whole-PBMC pseudobulk per donor
(the "bulk" baseline) is the sum over cell types and is not stored separately.

Writes data/pseudobulk/: counts.npz (group x gene, sparse int), groups.parquet, genes.parquet, donors.parquet.
Usage: python scripts/01_pseudobulk.py
"""
import time

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from sc_outlier.paths import ONEK1K_H5AD, PSEUDOBULK, pseudobulk_files

CHUNK = 50_000


def main():
    a = ad.read_h5ad(ONEK1K_H5AD, backed="r")
    obs = a.obs[["donor_id", "predicted.celltype.l2", "pool_number", "sex", "age", "nCount_RNA"]].copy()
    obs.columns = ["donor", "cell_type", "pool", "sex", "age", "umis"]
    keep = (obs.cell_type != "Doublet").to_numpy()
    key = obs.donor.astype(str) + "|" + obs.cell_type.astype(str)
    codes, uniq = pd.factorize(key)
    codes = np.where(keep, codes, -1)
    n_groups, n_genes = len(uniq), a.n_vars
    genes = a.var[["feature_name", "feature_type", "feature_length"]].rename_axis("gene_id").reset_index()
    a.file.close()

    f = h5py.File(ONEK1K_H5AD, "r")
    indptr = f["X/indptr"][:]
    total = sparse.csr_matrix((n_groups, n_genes), dtype=np.float64)
    t0, n = time.time(), len(codes)
    for s in range(0, n, CHUNK):
        e = min(s + CHUNK, n)
        lo, hi = indptr[s], indptr[e]
        X = sparse.csr_matrix((f["X/data"][lo:hi], f["X/indices"][lo:hi], indptr[s:e + 1] - lo), shape=(e - s, n_genes))
        c = codes[s:e]
        ok = c >= 0
        G = sparse.csr_matrix((np.ones(ok.sum()), (c[ok], np.flatnonzero(ok))), shape=(n_groups, e - s))
        total = total + G @ X
        print(f"{e:,} / {n:,} cells, {time.time() - t0:.0f} s", flush=True)

    used = np.bincount(codes[codes >= 0], minlength=n_groups) > 0
    total = total[used].astype(np.int64)
    groups = pd.DataFrame([k.split("|") for k in uniq[used]], columns=["donor", "cell_type"])
    obs_k = obs[keep].assign(group=codes[keep])
    agg = obs_k.groupby("group").agg(n_cells=("umis", "size"), umis=("umis", "sum"))
    groups["n_cells"] = agg.loc[np.flatnonzero(used), "n_cells"].to_numpy()
    groups["umis"] = agg.loc[np.flatnonzero(used), "umis"].to_numpy()
    donors = obs.groupby("donor", observed=True).agg(pool=("pool", "first"), sex=("sex", "first"), age=("age", "first"),
                                                     n_cells=("umis", "size")).reset_index()
    donors["donor"] = donors.donor.astype(str)

    PSEUDOBULK.mkdir(parents=True, exist_ok=True)
    out = pseudobulk_files()
    sparse.save_npz(out["counts"], total.tocsr())
    groups.to_parquet(out["groups"])
    genes.to_parquet(out["genes"])
    donors.to_parquet(out["donors"])
    print(f"{len(groups):,} donor x cell-type groups, {len(donors)} donors, {n_genes:,} genes")
    print(groups.groupby("cell_type").agg(donors=("donor", "size"), median_cells=("n_cells", "median"),
                                          median_umis=("umis", "median")).sort_values("donors", ascending=False))


if __name__ == "__main__":
    main()
