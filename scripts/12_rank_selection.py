"""SVD rank per test chosen by recovery of injected outliers (as OUTRIDER's findEncodingDim), vs Gavish-Donoho.

The calls move with the rank (README: 9-22 % swapped between two nearby ranks), and Gavish-Donoho shifts with small
changes to the matrix. Per test (17 cell types as in 02, and bulk) a separate set of outliers is injected, with a
different seed than benchmark 1 so that 02 stays a held-out check: a fraction --freq of the gene x donor entries,
|z| ~ lognormal(log 3, log 1.6) with random sign (OUTRIDER's defaults), set on the log2 scale as in 02. For each q
in a grid the NB test is run and the injected entries are ranked by p-value against all others: area under the
precision-recall curve (average precision). Ties at p = 1 count as the lowest rank.

Writes results/rank_selection.csv (test, q, auprc, q_gd = the Gavish-Donoho rank, best = the q with the
largest auprc).
Usage: python scripts/12_rank_selection.py [--seed 1] [--freq 1e-3]
"""
import argparse
import time

import numpy as np
import pandas as pd
from scipy import sparse

from sc_outlier.methods import gavish_donoho_rank, nb_expression, size_factors
from sc_outlier.paths import RESULTS, pseudobulk_files

p = argparse.ArgumentParser()
p.add_argument("--seed", type=int, default=1)
p.add_argument("--freq", type=float, default=1e-3)
p.add_argument("--min-cells", type=int, default=5)
p.add_argument("--min-donors", type=int, default=500)
args = p.parse_args()
rng = np.random.default_rng(args.seed)
GRID = [2, 5, 10, 20, 30, 45, 60, 80, 100, 130, 160, 200]

f = pseudobulk_files()
C = sparse.load_npz(f["counts"]).tocsr()
groups = pd.read_parquet(f["groups"])


def gene_filter(X):
    return ((X >= 10).mean(axis=1) >= 0.25)


def average_precision(score, truth):
    order = np.argsort(-score, kind="stable")
    hit = truth[order]
    precision = np.cumsum(hit) / np.arange(1, len(hit) + 1)
    return precision[hit].mean()


ok = groups[groups.n_cells >= args.min_cells]
types = ok.cell_type.value_counts()
types = types[types >= args.min_donors].index.tolist()
mats = {}
for t in types:
    X = C[ok[ok.cell_type == t].index.to_numpy()].toarray().T.astype(np.float64)
    mats[t] = X[gene_filter(X)]
donors = sorted(groups.donor.unique())
d_ix = {d: j for j, d in enumerate(donors)}
B = np.zeros((C.shape[1], len(donors)))
for d, g in groups.groupby("donor"):
    B[:, d_ix[d]] = np.asarray(C[g.index.to_numpy()].sum(axis=0)).ravel()
mats["bulk"] = B[gene_filter(B)]
del B

rows = []
for t, X in mats.items():
    sf = size_factors(X)
    L = np.log2(X / sf + 1)
    mu, sd = L.mean(axis=1), L.std(axis=1, ddof=1)
    inj = rng.random(X.shape) < args.freq
    i, j = np.nonzero(inj)
    z = rng.choice([-1, 1], size=len(i)) * rng.lognormal(np.log(3), np.log(1.6), size=len(i))
    Xi = X.copy()
    Xi[i, j] = np.maximum(0, np.round(sf[j] * (2 ** (mu[i] + z * sd[i]) - 1)))
    truth = (Xi != X).ravel()  # an injection that rounds to the old count is not an outlier
    Lc = np.log((Xi + 1) / size_factors(Xi))
    q_gd = min(gavish_donoho_rank(np.linalg.svd(Lc - Lc.mean(axis=1, keepdims=True), compute_uv=False), Lc.shape),
               X.shape[1] // 3)
    for q in sorted(set(q for q in GRID if q <= X.shape[1] // 3) | {q_gd}):
        t0 = time.time()
        P, _ = nb_expression(Xi, q=q)
        rows.append(dict(test=t, q=q, auprc=average_precision(-np.log(P.ravel()), truth), q_gd=q_gd,
                         injected=truth.sum(), genes=X.shape[0], donors=X.shape[1]))
        print(f"{t}: q = {q:3d}{' (GD)' if q == q_gd else '     '} auprc {rows[-1]['auprc']:.3f}, {time.time() - t0:.0f} s",
              flush=True)

res = pd.DataFrame(rows)
res["best"] = res.groupby("test").auprc.transform("max") == res.auprc
res.to_csv(RESULTS / "rank_selection.csv", index=False)
best = res[res.best].set_index("test")
gd = res[res.q == res.q_gd].drop_duplicates("test").set_index("test")
summ = pd.DataFrame({"donors": best.donors, "genes": best.genes, "q_gd": best.q_gd, "auprc_gd": gd.auprc,
                     "q_best": best.q, "auprc_best": best.auprc})
pd.set_option("display.width", 200)
print("\n", summ.round(3).to_string(), sep="")
