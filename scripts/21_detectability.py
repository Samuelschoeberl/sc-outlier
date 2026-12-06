"""Low counts: which outliers can a pseudobulk test detect at all, and what does a lower gene filter add (experiment 16)?

The gene filter (>= 10 UMIs in >= 25 % of donors) keeps 6,793 genes in CD4 TCM but 366 in NK_CD56bright, and
down-regulation recall is low everywhere (README, benchmark 1). Three parts, per cell-type test:

  ceiling      From the clean fit (expected count mu and dispersion theta of every gene x donor, methods.nb_expression
               fit=True): the smallest p-value a complete loss (count 0), a half loss (floor(mu / 2), a heterozygous
               loss of function) or a 5-fold gain (ceil(5 mu)) can reach, against the most lenient BY threshold of
               the donor (rank 1: fdr / (m * H_m), m genes tested). Below it no method calls the event with this
               family, whatever the expectation. By gene mean count.
  recall       Fold changes x0, 0.2, 0.5, 2, 5 injected into entries with >= 1 UMI (new = round(f * count)), the
               same number per gene mean-count bin, in the matrix with the lower filter (>= --low-umis UMIs in
               >= 25 % of donors). Recall (BY < 5 % per donor) with the lower filter, and for genes that pass the
               default filter also with the default family (the cost of a larger family).
  calibration  Clean data with the lower filter: calls per donor, excess of p < 1e-4 in the default genes and in the
               added genes.
SVD ranks as in 02 (paths.svd_ranks), lead-eQTL genotypes in the expectation. Bulk is left out (--with-bulk adds it).

Writes results/detectability.csv (recall), results/detectability_ceiling.csv, results/low_counts_calibration.csv,
log via tee to results/logs/21_detectability.log.
Usage: python scripts/21_detectability.py [--seed 4] [--per-test 1500] [--low-umis 2] [--tests "MAIT,CD14 Mono"]
"""
import argparse
import time

import numpy as np
import pandas as pd
from scipy import stats
from tqdm import tqdm

from sc_outlier.data import gene_filter, load_pseudobulk, test_matrices
from sc_outlier.genotypes import cis_covariates
from sc_outlier.methods import calls_by, nb_expression
from sc_outlier.paths import RESULTS, svd_ranks

p = argparse.ArgumentParser()
p.add_argument("--seed", type=int, default=4)
p.add_argument("--per-test", type=int, default=1500)
p.add_argument("--low-umis", type=int, default=2)
p.add_argument("--fdr", type=float, default=0.05)
p.add_argument("--tests", default="")
p.add_argument("--with-bulk", action="store_true")
p.add_argument("--suffix", default="")
args = p.parse_args()
rng = np.random.default_rng(args.seed)
pd.set_option("display.width", 220)

FOLDS = [0.0, 0.2, 0.5, 2.0, 5.0]
BINS = [0, 1, 2, 5, 10, 20, 50, 100, np.inf]
BIN_LABELS = ["<1", "1-2", "2-5", "5-10", "10-20", "20-50", "50-100", ">100"]

C, groups, genes = load_pseudobulk()
mats = test_matrices(C, groups, filt=lambda X: gene_filter(X, min_umis=args.low_umis), bulk=args.with_bulk)
tests = [t.strip() for t in args.tests.split(",") if t.strip()] or list(mats)
Q = svd_ranks()


def by_threshold(m, fdr):
    return fdr / (m * np.sum(1.0 / np.arange(1, m + 1)))


def nb_p_low(k, theta, mu):
    pr = theta / (theta + mu)
    return np.minimum(1, 2 * stats.nbinom.cdf(k, theta, pr))


def nb_p_high(k, theta, mu):
    pr = theta / (theta + mu)
    return np.minimum(1, 2 * stats.nbinom.sf(k - 1, theta, pr))


rec_rows, ceil_rows, cal_rows = [], [], []
for t in tqdm(tests, desc="tests", unit="test"):
    t0 = time.time()
    m = mats[t]
    X, gix, dids = m["X"], m["genes"], m["donors"]
    default = gene_filter(X)
    mean = X.mean(axis=1)
    gbin = pd.cut(mean, BINS, labels=BIN_LABELS, right=False)
    cis = cis_covariates(t, gix, dids)
    q = Q.get(t, "auto")

    # --- clean fit: calibration and ceiling ---------------------------------------------------------
    P, q_used, fit = nb_expression(X, q=q, cis=cis, fit=True)
    calls = calls_by(P, args.fdr)
    cal_rows.append(dict(test=t, donors=X.shape[1], genes_default=int(default.sum()), genes_low=X.shape[0],
                         calls_per_donor_low=calls.sum(axis=0).mean(),
                         calls_per_donor_low_default_genes=calls[default].sum(axis=0).mean(),
                         excess_p1e4_default=(P[default] < 1e-4).mean() / 1e-4,
                         excess_p1e4_added=(P[~default] < 1e-4).mean() / 1e-4 if (~default).any() else np.nan))
    mu, theta = fit["mu"], fit["theta"]
    thr_low, thr_def = by_threshold(X.shape[0], args.fdr), by_threshold(int(default.sum()), args.fdr)
    det = {"loss": nb_p_low(0, theta, mu), "half": nb_p_low(np.floor(mu / 2), theta, mu),
           "up5": nb_p_high(np.ceil(5 * mu), theta, mu)}
    for b in BIN_LABELS:
        rows = np.asarray(gbin == b)
        if not rows.any():
            continue
        r = dict(test=t, bin=b, genes=int(rows.sum()), genes_default=int((rows & default).sum()),
                 mu_median=float(np.median(mu[rows])), theta_median=float(np.median(theta[rows])))
        for k, pm in det.items():
            r[f"{k}_low"] = float((pm[rows] < thr_low).mean())  # share of gene x donor entries where it is callable
            r[f"{k}_default"] = float((pm[rows & default] < thr_def).mean()) if (rows & default).any() else np.nan
        ceil_rows.append(r)

    # --- injections ------------------------------------------------------------------------------------
    Xi = X.copy()
    truth = []
    bins_present = [b for b in BIN_LABELS if (gbin == b).any()]
    per_bin = args.per_test // len(bins_present)
    used = set()
    for b in bins_present:
        rows = np.flatnonzero(np.asarray(gbin == b))
        n, tries = 0, 0
        while n < per_bin and tries < per_bin * 50:
            tries += 1
            i, j = rows[rng.integers(len(rows))], rng.integers(X.shape[1])
            if (i, j) in used or X[i, j] < 1:
                continue
            used.add((i, j))
            f = FOLDS[n % len(FOLDS)]
            Xi[i, j] = np.round(f * X[i, j])
            truth.append(dict(test=t, bin=b, row=i, col=j, gene=gix[i], donor=dids[j], fold=f, count=X[i, j],
                              new=Xi[i, j], mu=mu[i, j], default=bool(default[i])))
            n += 1
    truth = pd.DataFrame(truth)
    Pi, _ = nb_expression(Xi, q=q, cis=cis)
    ci = calls_by(Pi, args.fdr)
    truth["called_low"] = ci[truth.row.to_numpy(), truth.col.to_numpy()]
    # the default family: same injections, default genes only
    drow = np.cumsum(default) - 1
    cis_d = cis_covariates(t, gix[default], dids)
    Pd, _ = nb_expression(Xi[default], q=q, cis=cis_d)
    cd = calls_by(Pd, args.fdr)
    td = truth.default.to_numpy()
    truth["called_default"] = np.nan
    truth.loc[td, "called_default"] = cd[drow[truth.row.to_numpy()[td]], truth.col.to_numpy()[td]].astype(float)
    rec_rows.append(truth)
    tqdm.write(f"{t}: {int(default.sum())} -> {X.shape[0]} genes, q = {q_used}, {len(truth)} injections, "
               f"{time.time() - t0:.0f} s")

rec = pd.concat(rec_rows, ignore_index=True)
rec.to_csv(RESULTS / f"detectability{args.suffix}.csv", index=False)
ceil = pd.DataFrame(ceil_rows)
ceil.to_csv(RESULTS / f"detectability_ceiling{args.suffix}.csv", index=False)
cal = pd.DataFrame(cal_rows)
cal.to_csv(RESULTS / f"low_counts_calibration{args.suffix}.csv", index=False)

print("\n=== ceiling: share of gene x donor entries where the event can be called (lower filter), all tests ===")
w = ceil.assign(n=ceil.genes)
print(w.groupby("bin", observed=True, sort=False).apply(
    lambda g: pd.Series({k: np.average(g[f"{k}_low"], weights=g.n) for k in ["loss", "half", "up5"]} |
                        {"genes": g.n.sum(), "mu_median": g.mu_median.median()}), include_groups=False).round(3).to_string())
print("\n=== recall by mean-count bin and fold (lower filter / default family), all tests ===")
print(rec.pivot_table(index="bin", columns="fold", values="called_low", aggfunc="mean", observed=True)
      .reindex(BIN_LABELS).round(2).to_string())
print(rec[rec.default].pivot_table(index="bin", columns="fold", values="called_default", aggfunc="mean", observed=True)
      .reindex(BIN_LABELS).round(2).to_string())
print("\n=== calibration ===")
print(cal.round(2).to_string())
