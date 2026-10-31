"""How stable are the real-data calls across SVD ranks? Calls at the rank chosen in 12 vs its grid neighbours and GD.

Per cell-type test (as in 02, clean data) the calls (BY < 5 %) at q_best, at the next lower and higher rank of 12's
grid, and at the Gavish-Donoho rank. Jaccard index of each call set with q_best's, and the share of q_best's calls
also made at both neighbours ("stable"); stable calls vs the others by p-value at q_best.

Writes results/rank_stability.csv. Needs results/rank_selection.csv (12).
Usage: python scripts/13_rank_stability.py
"""
import numpy as np
import pandas as pd
from scipy import sparse

from sc_outlier.methods import calls_by, nb_expression
from sc_outlier.paths import RESULTS, pseudobulk_files

GRID = [2, 5, 10, 20, 30, 45, 60, 80, 100, 130, 160, 200]

f = pseudobulk_files()
C = sparse.load_npz(f["counts"]).tocsr()
groups = pd.read_parquet(f["groups"])
ok = groups[groups.n_cells >= 5]
best = pd.read_csv(RESULTS / "rank_selection.csv").query("best").drop_duplicates("test").set_index("test").q


def jaccard(a, b):
    return (a & b).sum() / max((a | b).sum(), 1)


rows = []
for t, qb in best.drop("bulk").items():
    X = C[ok[ok.cell_type == t].index.to_numpy()].toarray().T.astype(np.float64)
    X = X[(X >= 10).mean(axis=1) >= 0.25]
    k = GRID.index(qb)
    lo, hi = GRID[max(k - 1, 0)], GRID[min(k + 1, len(GRID) - 1)]
    P, _ = nb_expression(X, q=qb)
    cb = calls_by(P)
    c_lo, c_hi = calls_by(nb_expression(X, q=lo)[0]), calls_by(nb_expression(X, q=hi)[0])
    P_gd, q_gd = nb_expression(X)
    stable = cb & c_lo & c_hi
    rows.append(dict(test=t, q_best=qb, calls=cb.sum(), q_lower=lo, jaccard_lower=jaccard(cb, c_lo), q_higher=hi,
                     jaccard_higher=jaccard(cb, c_hi), q_gd=q_gd, calls_gd=calls_by(P_gd).sum(),
                     jaccard_gd=jaccard(cb, calls_by(P_gd)), stable=stable.sum() / max(cb.sum(), 1),
                     median_p_stable=np.median(P[stable]) if stable.any() else np.nan,
                     median_p_unstable=np.median(P[cb & ~stable]) if (cb & ~stable).any() else np.nan))
    print(f"{t}: q {qb}, {cb.sum()} calls, Jaccard {lo}: {rows[-1]['jaccard_lower']:.2f}, {hi}: "
          f"{rows[-1]['jaccard_higher']:.2f}, GD {q_gd}: {rows[-1]['jaccard_gd']:.2f}; stable {rows[-1]['stable']:.0%}",
          flush=True)

res = pd.DataFrame(rows)
res.to_csv(RESULTS / "rank_stability.csv", index=False)
pd.set_option("display.width", 220)
print("\n", res.round(3).to_string(index=False), sep="")
print(f"\nall cell types: {res.calls.sum():,} calls at q_best, {(res.stable * res.calls).sum() / res.calls.sum():.0%} "
      f"also called at both neighbouring ranks")
