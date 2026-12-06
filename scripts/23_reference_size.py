"""Use in a clinic, part 1: how many reference donors does the test need (experiment 17)?

A clinic tests a patient against a reference cohort sequenced the same way. Here random subsets of N OneK1K donors
(--sizes; --draws per size, one at 981) stand in for references: gene filter re-applied per subset, the same 17-test
cell-type list cut to the subset's donors (those with >= 5 cells), SVD rank min(selected rank, N / 3) (bulk:
Gavish-Donoho, capped at N / 3), lead-eQTL genotypes in the expectation. Per subset and test (--tests; default CD4
Naive, NK, CD14 Mono, B naive, MAIT and bulk):
  clean     calls per donor and the excess of p < 1e-4 on the real data
  injected  benchmark 1's scheme within the subset: --per-type (gene, donor) entries at z +-2-4 of the gene's log2
            expression in that test's donors (bulk gets its own injections here); recall at BY < 5 % per donor
Each draw has its own injection seed.

Writes results/reference_size.csv, log via tee to results/logs/23_reference_size.log.
Usage: python scripts/23_reference_size.py [--sizes 25,50,100,200,400,981] [--draws 3] [--per-type 200]
"""
import argparse
import time

import numpy as np
import pandas as pd
from tqdm import tqdm

from sc_outlier.data import load_pseudobulk, test_matrices
from sc_outlier.genotypes import cis_covariates
from sc_outlier.methods import calls_by, nb_expression, size_factors
from sc_outlier.paths import RESULTS, svd_ranks

p = argparse.ArgumentParser()
p.add_argument("--sizes", default="25,50,100,200,400,981")
p.add_argument("--draws", type=int, default=3)
p.add_argument("--per-type", type=int, default=200)
p.add_argument("--tests", default="CD4 Naive,NK,CD14 Mono,B naive,MAIT,bulk")
p.add_argument("--seed", type=int, default=10)
p.add_argument("--suffix", default="")
args = p.parse_args()
pd.set_option("display.width", 220)
SIZES = [int(s) for s in args.sizes.split(",")]
TESTS = [t.strip() for t in args.tests.split(",")]

C, groups, genes = load_pseudobulk()
all_donors = np.array(sorted(groups.donor.unique()))
Q = svd_ranks()
jobs = [(n, d) for n in SIZES for d in range(1 if n >= len(all_donors) else args.draws)]
rows = []
for n, draw in tqdm(jobs, desc="references", unit="ref"):
    rng = np.random.default_rng(args.seed + 1000 * draw + n)
    keep = all_donors if n >= len(all_donors) else rng.choice(all_donors, size=n, replace=False)
    mats = test_matrices(C, groups, keep_donors=keep)
    for t in TESTS:
        if t not in mats or mats[t]["X"].shape[1] < 10:
            continue
        t0 = time.time()
        m = mats[t]
        X, gix, dids = m["X"], m["genes"], m["donors"]
        cap = X.shape[1] // 3
        q = min(Q[t], cap) if t in Q else "auto"
        cis = cis_covariates(t, gix, dids)
        P, q_used = nb_expression(X, q=q, cis=cis)
        clean = calls_by(P).sum(axis=0)
        # injections
        sf = size_factors(X)
        L = np.log2(X / sf + 1)
        mu, sd = L.mean(axis=1), L.std(axis=1, ddof=1)
        k = min(args.per_type, X.size // 20)
        flat = rng.choice(X.size, size=k, replace=False)
        i, j = np.unravel_index(flat, X.shape)
        z = rng.choice([-4, -3, -2, 2, 3, 4], size=k)
        Xi = X.copy()
        Xi[i, j] = np.maximum(0, np.round(sf[j] * (2 ** (mu[i] + z * sd[i]) - 1)))
        changed = Xi[i, j] != X[i, j]
        Pi, _ = nb_expression(Xi, q=q, cis=cis)
        ci = calls_by(Pi)[i, j]
        rows.append(dict(size=n, draw=draw, test=t, donors=X.shape[1], genes=X.shape[0], q=q_used,
                         calls_per_donor_median=float(np.median(clean)), calls_per_donor_mean=float(clean.mean()),
                         excess_p1e4=float((P < 1e-4).mean() / 1e-4), injected=int(changed.sum()),
                         recall=float(ci[changed].mean()), recall_up=float(ci[changed & (z > 0)].mean()),
                         recall_down=float(ci[changed & (z < 0)].mean()),
                         recall_z4=float(ci[changed & (np.abs(z) == 4)].mean())))
        tqdm.write(f"N {n} draw {draw} {t}: {X.shape[1]} donors, {X.shape[0]} genes, q {q_used}, recall "
                   f"{rows[-1]['recall']:.2f}, clean calls / donor {rows[-1]['calls_per_donor_mean']:.2f}, "
                   f"{time.time() - t0:.0f} s")

res = pd.DataFrame(rows)
res.to_csv(RESULTS / f"reference_size{args.suffix}.csv", index=False)
summ = res.groupby(["test", "size"]).agg(donors=("donors", "mean"), genes=("genes", "mean"), recall=("recall", "mean"),
                                         recall_up=("recall_up", "mean"), recall_down=("recall_down", "mean"),
                                         calls_per_donor=("calls_per_donor_mean", "mean"), excess=("excess_p1e4", "mean"))
print("\n", summ.round(2).to_string(), sep="")
