"""Gene x donor test matrices as scripts/02 builds them, for the scripts from 20 on.

The 17 cell types with >= min_donors donors that have >= min_cells cells, genes with >= 10 UMIs in >= 25 % of a
test's donors (gene_filter, lr-outlier's), and bulk = per donor the sum over all cell types, same filter.
"""
import numpy as np
import pandas as pd
from scipy import sparse

from sc_outlier.paths import pseudobulk_files


def gene_filter(X, min_umis=10, min_frac=0.25):
    return (X >= min_umis).mean(axis=1) >= min_frac


def load_pseudobulk():
    f = pseudobulk_files()
    return (sparse.load_npz(f["counts"]).tocsr(), pd.read_parquet(f["groups"]), pd.read_parquet(f["genes"]))


def test_matrices(C=None, groups=None, min_cells=5, min_donors=500, keep_donors=None, filt=gene_filter, bulk=True):
    """{test: dict(X gene x donor (filtered), genes (row -> gene index), donors (column ids), umis)}.

    keep_donors: only these donors (a reference subset); the gene filter is applied after subsetting, the cell-type
    list is the one of the full cohort (same 17 tests at every subset size).
    """
    if C is None:
        C, groups, _ = load_pseudobulk()
    ok = groups[groups.n_cells >= min_cells]
    types = ok.cell_type.value_counts()
    types = types[types >= min_donors].index.tolist()
    if keep_donors is not None:
        keep = set(keep_donors)
        ok = ok[ok.donor.isin(keep)]
        groups = groups[groups.donor.isin(keep)]
    mats = {}
    for t in types:
        g = ok[ok.cell_type == t]
        X = C[g.index.to_numpy()].toarray().T.astype(np.float64)
        k = filt(X)
        mats[t] = dict(X=X[k], genes=np.flatnonzero(k), donors=g.donor.to_numpy(), umis=g.umis.to_numpy())
    if bulk:
        donors = np.array(sorted(groups.donor.unique()))
        d_ix = {d: j for j, d in enumerate(donors)}
        B = np.zeros((C.shape[1], len(donors)))
        for d, g in groups.groupby("donor"):
            B[:, d_ix[d]] = np.asarray(C[g.index.to_numpy()].sum(axis=0)).ravel()
        k = filt(B)
        mats["bulk"] = dict(X=B[k], genes=np.flatnonzero(k), donors=donors, umis=B.sum(axis=0))
    return mats
