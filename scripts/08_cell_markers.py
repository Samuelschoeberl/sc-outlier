"""Per-cell counts of a marker panel, for the ambient-RNA / demultiplexing checks (no empty droplets in the h5ad).

Sex genes measure foreign RNA in a donor's cells directly: Y transcripts in a woman and XIST in a man come from
other donors of the same 10x pool. Cell-type-specific genes (haemoglobin, platelet, monocyte, immunoglobulin)
measure RNA from other cell types. Streamed in row slices of the CSR matrix as in scripts/01_pseudobulk.py.

Writes data/ambient/cells.parquet: one row per cell (doublets included) with barcode, pool, donor, sex,
cell_type, umis, genes, pct_mt, score and one count column per panel gene (Y = sum of the Y genes).
Usage: python scripts/08_cell_markers.py
"""
import time

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from sc_outlier.paths import DATA, ONEK1K_H5AD

CHUNK = 50_000
Y_GENES = ["RPS4Y1", "DDX3Y", "USP9Y", "EIF1AY", "UTY", "KDM5D", "ZFY"]
PANEL = ["XIST", "HBB", "HBA1", "HBA2", "PPBP", "PF4", "LYZ", "S100A8", "S100A9", "IGKC", "IGLC2", "IGHM", "JCHAIN"]

a = ad.read_h5ad(ONEK1K_H5AD, backed="r")
obs = a.obs[["donor_id", "pool_number", "sex", "predicted.celltype.l2", "nCount_RNA", "nFeature_RNA", "percent.mt",
             "predicted.celltype.l2.score"]].copy()
obs.columns = ["donor", "pool", "sex", "cell_type", "umis", "genes", "pct_mt", "score"]
obs = obs.rename_axis("barcode").reset_index()
for c in ["donor", "sex", "cell_type"]:
    obs[c] = obs[c].astype(str)
names = a.var.feature_name.astype(str).str.split("_").str[0].to_numpy()
a.file.close()
cols = {g: np.flatnonzero(names == g) for g in Y_GENES + PANEL}
assert all(len(v) == 1 for v in cols.values()), {g: len(v) for g, v in cols.items()}
ix = np.array([cols[g][0] for g in Y_GENES + PANEL])

f = h5py.File(ONEK1K_H5AD, "r")
indptr = f["X/indptr"][:]
n_genes = len(names)
out, t0, n = [], time.time(), len(obs)
for s in range(0, n, CHUNK):
    e = min(s + CHUNK, n)
    lo, hi = indptr[s], indptr[e]
    X = sparse.csr_matrix((f["X/data"][lo:hi], f["X/indices"][lo:hi], indptr[s:e + 1] - lo), shape=(e - s, n_genes))
    out.append(X[:, ix].toarray())
    print(f"{e:,} / {n:,} cells, {time.time() - t0:.0f} s", flush=True)
M = np.vstack(out).astype(np.int32)
for k, g in enumerate(Y_GENES + PANEL):
    obs[g] = M[:, k]
obs["Y"] = obs[Y_GENES].sum(axis=1)

OUT = DATA / "ambient"
OUT.mkdir(parents=True, exist_ok=True)
obs.to_parquet(OUT / "cells.parquet")
print(f"{len(obs):,} cells; median Y UMIs per cell: "
      + ", ".join(f"{s} {obs[obs.sex == s].Y.median():.0f}" for s in ["female", "male"])
      + "; XIST: " + ", ".join(f"{s} {obs[obs.sex == s].XIST.median():.0f}" for s in ["female", "male"]))
