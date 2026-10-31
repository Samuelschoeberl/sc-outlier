"""How should lead-eQTL genotypes enter the expectation? Hard calls vs dosages, LD pruning, heterozygote terms.

The genotype-aware test (README: Genotype-aware expectation) calls donors whose expression contradicts their
imputed genotype (genotype-discordant: called, but p >= 1e-3 without genotypes). 90 % of them look like another
genotype group of the gene's main lead, 28 % have an uncertain dosage (4 % of all donors), and 60 % are in genes
whose leads are near-duplicates (r > 0.9). Per test (17 cell types and bulk, ranks as in 02) and encoding
(genotypes.cis_covariates): real-data calls and genotype-discordant calls, and the AUPRC of a separate set of
injected outliers (as in scripts/12_rank_selection.py, seed 2), so that benchmark 1 stays held out.

Writes results/cis_encoding.csv.
Usage: python scripts/16_cis_encoding.py [--seed 2] [--freq 1e-3]
"""
import argparse
import time

import numpy as np
import pandas as pd
from scipy import sparse

from sc_outlier.genotypes import cis_covariates
from sc_outlier.methods import calls_by, nb_expression, size_factors
from sc_outlier.paths import RESULTS, pseudobulk_files, svd_ranks

p = argparse.ArgumentParser()
p.add_argument("--seed", type=int, default=2)
p.add_argument("--freq", type=float, default=1e-3)
args = p.parse_args()
rng = np.random.default_rng(args.seed)
ENCODINGS = {"hard calls": dict(dosage=False, max_r=1.0), "dosages": dict(dosage=True, max_r=1.0),
             "dosages, LD-pruned": dict(dosage=True, max_r=0.9),
             "dosages, LD-pruned, heterozygote term": dict(dosage=True, max_r=0.9, dominance=20)}

f = pseudobulk_files()
C = sparse.load_npz(f["counts"]).tocsr()
groups = pd.read_parquet(f["groups"])
Q = svd_ranks()


def gene_filter(X):
    return ((X >= 10).mean(axis=1) >= 0.25)


def average_precision(score, truth):
    hit = truth[np.argsort(-score, kind="stable")]
    return (np.cumsum(hit) / np.arange(1, len(hit) + 1))[hit].mean()


ok = groups[groups.n_cells >= 5]
types = ok.cell_type.value_counts()
types = types[types >= 500].index.tolist()
mats = {}
for t in types:
    g = ok[ok.cell_type == t]
    X = C[g.index.to_numpy()].toarray().T.astype(np.float64)
    keep = gene_filter(X)
    mats[t] = (X[keep], np.flatnonzero(keep), g.donor.to_numpy())
donors = np.array(sorted(groups.donor.unique()))
d_ix = {d: j for j, d in enumerate(donors)}
B = np.zeros((C.shape[1], len(donors)))
for d, g in groups.groupby("donor"):
    B[:, d_ix[d]] = np.asarray(C[g.index.to_numpy()].sum(axis=0)).ravel()
keep_b = gene_filter(B)
mats["bulk"] = (B[keep_b], np.flatnonzero(keep_b), donors)
del B

rows = []
for t, (X, gene_ix, donor_ids) in mats.items():
    t0 = time.time()
    q = Q.get(t, "auto")
    sf = size_factors(X)
    L = np.log2(X / sf + 1)
    mu, sd = L.mean(axis=1), L.std(axis=1, ddof=1)
    i, j = np.nonzero(rng.random(X.shape) < args.freq)
    z = rng.choice([-1, 1], size=len(i)) * rng.lognormal(np.log(3), np.log(1.6), size=len(i))
    Xi = X.copy()
    Xi[i, j] = np.maximum(0, np.round(sf[j] * (2 ** (mu[i] + z * sd[i]) - 1)))
    truth = (Xi != X).ravel()
    P0 = nb_expression(X, q=q)[0]
    for name, enc in ENCODINGS.items():
        cis = cis_covariates(t, gene_ix, donor_ids, **enc)
        rc = np.array(sorted(cis))
        calls = calls_by(nb_expression(X, q=q, cis=cis)[0])
        disc = np.zeros(X.shape, bool)
        disc[rc] = calls[rc] & (P0[rc] >= 1e-3)
        auprc = average_precision(-np.log(nb_expression(Xi, q=q, cis=cis)[0].ravel()), truth)
        rows.append(dict(test=t, encoding=name, calls=calls.sum(), discordant=disc.sum(), auprc=auprc,
                         covariates=np.mean([D.shape[1] for D in cis.values()])))
    print(f"{t}: " + "; ".join(f"{r['encoding']}: {r['calls']} calls, {r['discordant']} discordant, AUPRC {r['auprc']:.3f}"
                               for r in rows[-len(ENCODINGS):]) + f" ({time.time() - t0:.0f} s)", flush=True)

res = pd.DataFrame(rows)
res.to_csv(RESULTS / "cis_encoding.csv", index=False)
pd.set_option("display.width", 200)
summ = res.groupby("encoding", sort=False).agg(calls=("calls", "sum"), discordant=("discordant", "sum"),
                                               auprc_mean=("auprc", "mean"), covariates=("covariates", "mean"))
print("\n", summ.round(3).to_string(), sep="")
print("\nAUPRC per test:\n", res.pivot(index="test", columns="encoding", values="auprc")[list(ENCODINGS)].round(3).to_string(), sep="")
