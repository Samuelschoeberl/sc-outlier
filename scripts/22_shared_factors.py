"""Low counts: share information across cell types through donor factors (experiment 16, part 2).

Each cell-type test fits its own SVD expectation, from as few as 366 genes (NK_CD56bright) and pseudobulks of a few
cells. Much of what the SVD removes is donor-level and shared by every cell type of a donor: sequencing pool, sex,
age, an interferon state. Here those factors come from deep data and enter the rare cell types' expectation as
covariates (methods.nb_expression's shared): the linear, cheap version of "one autoencoder over all cell types".

Factor sources (donor x k, the leading right singular vectors of a centred log matrix):
  bulk  whole-PBMC pseudobulk, all donors, the default gene filter
  deep  the four deepest cell types stacked (CD4 TCM, CD4 Naive, CD8 TEM, NK; each centred and scaled to equal
        total variance), donors in all four; other donors get the mean (0)
Configurations: own SVD at the selected rank (the current test) against k = 10 or 30 shared factors plus an own SVD
of rank 0, 5 or the selected rank. Injections as in 12 (OUTRIDER's scheme: a fraction --freq of entries, |z| ~
lognormal(log 3, log 1.6), random sign, on the log2 scale) with a new seed, so the ranks chosen in 12 are not tuned
to them. Lead-eQTL genotypes in every expectation. Per test and configuration: AUPRC (-log p), recall at BY < 5 %
per donor, false calls per donor (calls at entries that were not injected).

Writes results/shared_factors.csv, log via tee to results/logs/22_shared_factors.log.
Usage: python scripts/22_shared_factors.py [--seed 3] [--freq 1e-3] [--tests "MAIT,CD14 Mono"]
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
p.add_argument("--seed", type=int, default=3)
p.add_argument("--freq", type=float, default=1e-3)
p.add_argument("--tests", default="")
p.add_argument("--suffix", default="")
args = p.parse_args()
rng = np.random.default_rng(args.seed)
pd.set_option("display.width", 220)
DEEP = ["CD4 TCM", "CD4 Naive", "CD8 TEM", "NK"]

C, groups, genes = load_pseudobulk()
mats = test_matrices(C, groups)
Q = svd_ranks()


def centred_log(X):
    L = np.log((X + 1) / size_factors(X))
    return L - L.mean(axis=1, keepdims=True)


def factors(M, k):
    return np.linalg.svd(M, full_matrices=False)[2][:k].T  # donor x k


# --- shared donor factors ----------------------------------------------------------------------------
KMAX = 30
donors_all = mats["bulk"]["donors"]
V = {"bulk": pd.DataFrame(factors(centred_log(mats["bulk"]["X"]), KMAX), index=donors_all)}
common = set(donors_all)
for t in DEEP:
    common &= set(mats[t]["donors"])
common = np.array(sorted(common))
blocks = []
for t in DEEP:
    m = mats[t]
    Lc = pd.DataFrame(centred_log(m["X"]), columns=m["donors"])[common].to_numpy()
    blocks.append(Lc / np.sqrt((Lc ** 2).sum()))
V["deep"] = pd.DataFrame(factors(np.vstack(blocks), KMAX), index=common)
print(f"deep factors from {len(common)} donors in all of {', '.join(DEEP)}")


def shared_for(source, k, donor_ids):
    F = V[source].iloc[:, :k]
    F = F - F.mean()
    return F.reindex(donor_ids).fillna(0.0).to_numpy()


def average_precision(score, truth):
    order = np.argsort(-score, kind="stable")
    hit = truth[order]
    return (np.cumsum(hit) / np.arange(1, len(hit) + 1))[hit].mean()


tests = [t.strip() for t in args.tests.split(",") if t.strip()] or [t for t in mats if t != "bulk"]
rows = []
for t in tqdm(tests, desc="tests", unit="test"):
    m = mats[t]
    X, gix, dids = m["X"], m["genes"], m["donors"]
    q_sel = Q[t]
    sf = size_factors(X)
    L = np.log2(X / sf + 1)
    mu, sd = L.mean(axis=1), L.std(axis=1, ddof=1)
    inj = rng.random(X.shape) < args.freq
    i, j = np.nonzero(inj)
    z = rng.choice([-1, 1], size=len(i)) * rng.lognormal(np.log(3), np.log(1.6), size=len(i))
    Xi = X.copy()
    Xi[i, j] = np.maximum(0, np.round(sf[j] * (2 ** (mu[i] + z * sd[i]) - 1)))
    truth = Xi != X
    up = Xi > X
    cis = cis_covariates(t, gix, dids)
    configs = [("own", 0, q_sel)] + [(s, k, qo) for s in ["bulk", "deep"] for k in [10, 30] for qo in [0, 5]] + \
              [(s, 10, q_sel) for s in ["bulk", "deep"]]
    for source, k, q_own in configs:
        t0 = time.time()
        sh = None if source == "own" else shared_for(source, k, dids)
        P, _ = nb_expression(Xi, q=q_own, cis=cis, shared=sh)
        calls = calls_by(P)
        rows.append(dict(test=t, source=source, k=k, q_own=q_own, q_selected=q_sel, genes=X.shape[0], donors=X.shape[1],
                         injected=int(truth.sum()), auprc=average_precision(-np.log(P.ravel()), truth.ravel()),
                         recall=calls[truth].mean(), recall_up=calls[truth & up].mean(), recall_down=calls[truth & ~up].mean(),
                         false_calls_per_donor=(calls & ~truth).sum() / X.shape[1]))
        tqdm.write(f"{t}: {source:4s} k {k:2d} + own q {q_own:2d}: auprc {rows[-1]['auprc']:.3f}, recall "
                   f"{rows[-1]['recall']:.3f}, false calls / donor {rows[-1]['false_calls_per_donor']:.2f}, {time.time() - t0:.0f} s")

res = pd.DataFrame(rows)
res.to_csv(RESULTS / f"shared_factors{args.suffix}.csv", index=False)
res["config"] = res.source + " k" + res.k.astype(str) + " + q" + np.where(res.q_own == res.q_selected, "sel", res.q_own.astype(str))
base = res[res.source == "own"].set_index("test")
res["d_auprc"] = res.auprc - res.test.map(base.auprc)
print("\n=== AUPRC by test and configuration ===")
print(res.pivot(index="test", columns="config", values="auprc").reindex(tests).round(3).to_string())
print("\n=== change in AUPRC against the current test, mean over tests (and over the 8 smallest by genes) ===")
small = base.genes.sort_values().index[:8]
print(pd.DataFrame({"all": res.groupby("config").d_auprc.mean(),
                    "small": res[res.test.isin(small)].groupby("config").d_auprc.mean(),
                    "recall": res.groupby("config").recall.mean(),
                    "false_calls_per_donor": res.groupby("config").false_calls_per_donor.mean()}).round(3).to_string())
