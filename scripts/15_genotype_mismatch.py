"""Does each donor's expression agree with its genotypes? A sample-mismatch check over strong cis-eQTLs (as DROP's).

Per large cell type (pseudobulk as in 02), each gene with lead-eQTL genotypes (scripts/14_eqtl_leads.py): centred
log normalised expression regressed on the leads (additive, least squares), residuals standardised. Over the
--top genes with the largest R2, a donor's score is the mean squared standardised residual (~1 if its genotypes
fit its expression; a donor whose expression belongs to another person's genotypes scores high in every cell type).

Writes results/genotype_mismatch.csv (donor, score per cell type, mean). Needs 14's outputs.
Usage: python scripts/15_genotype_mismatch.py [--top 200]
"""
import argparse

import numpy as np
import pandas as pd
from scipy import sparse

from sc_outlier.genotypes import cis_covariates
from sc_outlier.methods import size_factors
from sc_outlier.paths import RESULTS, pseudobulk_files

p = argparse.ArgumentParser()
p.add_argument("--top", type=int, default=200)
args = p.parse_args()
TYPES = ["CD4 TCM", "CD4 Naive", "NK"]

f = pseudobulk_files()
C = sparse.load_npz(f["counts"]).tocsr()
groups = pd.read_parquet(f["groups"])
scores = {}
for t in TYPES:
    g = groups[(groups.cell_type == t) & (groups.n_cells >= 5)]
    X = C[g.index.to_numpy()].toarray().T.astype(np.float64)
    keep = (X >= 10).mean(axis=1) >= 0.25
    gi, X = np.flatnonzero(keep), X[keep]
    L = np.log((X + 1) / size_factors(X))
    L -= L.mean(axis=1, keepdims=True)
    r2, res = {}, {}
    for i, D in cis_covariates(t, gi, g.donor.to_numpy()).items():
        D = D - D.mean(axis=0)
        e = L[i] - D @ np.linalg.lstsq(D, L[i], rcond=None)[0]
        r2[i], res[i] = 1 - e.var() / L[i].var(), e / e.std()
    top = sorted(r2, key=r2.get, reverse=True)[:args.top]
    scores[t] = pd.Series((np.stack([res[i] for i in top]) ** 2).mean(axis=0), index=g.donor.to_numpy())
    print(f"{t}: {len(r2):,} genes with leads, top {len(top)} median R2 {np.median([r2[i] for i in top]):.2f}", flush=True)

s = pd.DataFrame(scores)
s["mean"] = s.mean(axis=1)
s = s.sort_values("mean", ascending=False)
s.to_csv(RESULTS / "genotype_mismatch.csv", index_label="donor")
pd.set_option("display.width", 200)
print(f"\nscore median {s['mean'].median():.2f}, 99th percentile {s['mean'].quantile(0.99):.2f}; Spearman between cell types:")
print(s[TYPES].corr("spearman").round(2).to_string())
print("\nhighest scores:\n", s.head(10).round(2).to_string(), sep="")
