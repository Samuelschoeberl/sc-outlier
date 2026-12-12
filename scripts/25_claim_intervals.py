"""95 % intervals for the comparisons the README states (claims audit, 12 Dec 2026).

The README compared methods by point estimates. This script reads the stored per-injection and per-entry results
and gives each comparison an interval, so that its wording can follow the interval (see docs/claims_audit.md):
- paired differences between methods on the same injections: bootstrap over donors (all of a donor's injections and
  entries move together; both methods see the same resample), 2,000 resamples (400 for AUPRC);
- shares (k of n): Clopper-Pearson; a Spearman correlation: Fisher z;
- reference size: ratio of mean recall at N donors to 981, bootstrap over draws and binomial over injections.
Not covered: the SVD-rank gain (the Gavish-Donoho run's per-injection calls were not kept; the README gives an unpaired
interval) and the genotype-enrichment changes of 05 / 06 (each has its own CI; the paired change was not bootstrapped).

Needs results/bench/, results/bench_noeqtl/, results/bench_global/ (02, 07), data/outrider/ (24) and the summary CSVs.
Writes results/claim_intervals.csv. Usage: python scripts/25_claim_intervals.py [--boot 2000]  (~1 min)
"""
import argparse

import numpy as np
import pandas as pd
from scipy import stats

from sc_outlier.methods import calls_by
from sc_outlier.paths import DATA, RESULTS

p = argparse.ArgumentParser()
p.add_argument("--boot", type=int, default=2000)
args = p.parse_args()
B = args.boot
rng = np.random.default_rng(42)
rows = []


def add(experiment, claim, estimate, lo, hi, method, n=None):
    rows.append(dict(experiment=experiment, claim=claim, estimate=estimate, lo=lo, hi=hi, method=method, n=n))


def clopper(k, n):
    lo = stats.beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0
    hi = stats.beta.ppf(0.975, k + 1, n - k) if k < n else 1.0
    return k / n, lo, hi


def boot_weights(n_units):
    return rng.multinomial(n_units, np.ones(n_units) / n_units, size=B).astype(float)


def paired_diff(donors, a, b):
    """Mean of a minus mean of b over injections, bootstrap over donors. a, b: 0/1 per injection."""
    u, inv = np.unique(donors, return_inverse=True)
    W = boot_weights(len(u))
    c = np.bincount(inv, minlength=len(u))
    sa = np.bincount(inv, weights=np.asarray(a, float), minlength=len(u))
    sb = np.bincount(inv, weights=np.asarray(b, float), minlength=len(u))
    d = (W @ (sa - sb)) / (W @ c)
    return np.mean(a) - np.mean(b), *np.percentile(d, [2.5, 97.5])


# --- benchmark 1 (02) and the genotype-aware expectation (14 / 16) --------------------------------------
t = pd.read_parquet(RESULTS / "bench/truth.parquet")
n = pd.read_parquet(RESULTS / "bench_noeqtl/truth.parquet")
assert (t[["cell_type", "gene", "donor", "z"]].values == n[["cell_type", "gene", "donor", "z"]].values).all()
add(1, "recall, cell-type test", *clopper(int(t.called_type.sum()), len(t)), "Clopper-Pearson", len(t))
add(1, "recall, bulk", *clopper(int(t.called_bulk.sum()), len(t)), "Clopper-Pearson", len(t))
add(1, "recall, cell-type test minus bulk", *paired_diff(t.donor, t.called_type, t.called_bulk),
    "paired bootstrap over donors", len(t))
add(1, "called in bulk but not in the cell-type test", *clopper(int((t.called_bulk & ~t.called_type).sum()), len(t)),
    "Clopper-Pearson", len(t))
down = t[t.z < 0]
add(1, "down-regulations called in bulk, all cell types", *clopper(int(down.called_bulk.sum()), len(down)),
    "Clopper-Pearson", len(down))
for ct, g in down.groupby("cell_type"):
    if g.called_bulk.sum() > 0:
        add(1, f"down-regulations called in bulk, {ct}", *clopper(int(g.called_bulk.sum()), len(g)),
            "Clopper-Pearson", len(g))
up = t[t.z > 0]
for name, m in [("<= 1 %", up.type_share <= 0.01), ("<= 3 %", up.type_share <= 0.03), ("> 20 %", up.type_share > 0.2)]:
    g = up[m]
    add(1, f"up-regulations called in bulk, cell type {name} of UMIs", *clopper(int(g.called_bulk.sum()), len(g)),
        "Clopper-Pearson", len(g))
add(11, "recall gain from lead-eQTL genotypes", *paired_diff(t.donor, t.called_type, n.called_type),
    "paired bootstrap over donors", len(t))

# --- benchmark 2 (07): bulk vs the pooled cell-type tests for global effects ----------------------------
g = pd.read_parquet(RESULTS / "bench_global/truth.parquet")
for d, m in [("up", g.fc > 1), ("down", g.fc < 1)]:
    s = g[(g.scope == "all") & m]
    add(2, f"global {d}-regulation: bulk minus pooled cell-type tests",
        *paired_diff(s.donor, s.called_bulk, s.called_pooled), "paired bootstrap over donors", len(s))

# --- foreign cells (09): male-cell share vs calls ---------------------------------------------------------
a = pd.read_csv(RESULTS / "ambient_donors.csv")
r = stats.spearmanr(a.male_like, a.celltype_calls + a.bulk_calls).statistic
se = 1 / np.sqrt(len(a) - 3)
add(5, "Spearman, male-cell share vs calls (women)", r, *np.tanh(np.arctanh(r) + np.array([-1.96, 1.96]) * se),
    "Fisher z", len(a))

# --- AlphaGenome 2 (19) and aberrant donors (20): shares ------------------------------------------------
ag = pd.read_csv(RESULTS / "alphagenome_summary.csv")
row = ag[ag.analysis == "carried vs control"].iloc[0]
add(13, "calls with carried > control", *clopper(round(row.carried_gt_control * row.n), int(row.n)),
    "Clopper-Pearson", int(row.n))
row = ag[ag.analysis == "direction, carried variants >= eQTL median"].iloc[0]
add(13, "sign agreement, strong carried variants", *clopper(round(row.sign_accuracy * row.n), int(row.n)),
    "Clopper-Pearson", int(row.n))
ab = pd.read_csv(RESULTS / "aberrant_summary.csv").set_index("key").value
for flag in ["True", "False"]:
    inj = int(float(ab[f"bench1 flag_pre={flag} n"]))
    called = round(inj * float(ab[f"bench1 flag_pre={flag} recall_type"]))
    who = "flagged" if flag == "True" else "other"
    add(15, f"called injection in its donor's top 10, {who} donors",
        *clopper(round(called * float(ab[f"bench1 flag_pre={flag} top10_called"])), called), "Clopper-Pearson", called)
    add(15, f"recall, {who} donors", *clopper(called, inj), "Clopper-Pearson", inj)

# --- reference size (23): recall at N donors relative to 981 ---------------------------------------------
rs = pd.read_csv(RESULTS / "reference_size.csv")


def mean_recall(df, boot):
    if boot:
        df = df.assign(recall=rng.binomial(df.injected, df.recall) / df.injected)
        df = pd.concat([x.sample(len(x), replace=True, random_state=int(rng.integers(2**31))) for _, x in df.groupby("test")])
    return df.groupby("test").recall.mean().mean()


full = rs[rs["size"] == 981]
for size in [100, 200, 400]:
    part = rs[rs["size"] == size]
    bs = [mean_recall(part, True) / mean_recall(full, True) for _ in range(B)]
    add(17, f"recall at {size} donors / at 981", mean_recall(part, False) / mean_recall(full, False),
        *np.percentile(bs, [2.5, 97.5]), "bootstrap over draws + binomial over injections")

# --- OUTRIDER at the selected rank vs NB-SVD + eQTL (24) --------------------------------------------------


def ap_parts(score, pos, donor_of):
    """For weighted average precision: per positive (in rank order), the entries of each donor ranked at or above it."""
    order = np.argsort(-score, kind="stable")
    dsorted = donor_of[order]
    pk = np.flatnonzero(pos[order])
    above = np.zeros((len(pk), donor_of.max() + 1))
    for d in range(donor_of.max() + 1):
        above[:, d] = np.searchsorted(np.flatnonzero(dsorted == d), pk, side="right")
    return above, dsorted[pk]


def wap(parts, w):
    above, dpos = parts
    wp = w[dpos]
    keep = wp > 0
    return (wp[keep] * np.cumsum(wp)[keep] / (above @ w)[keep]).sum() / wp[keep].sum()


def read_r(path, like):
    return pd.read_csv(path, sep="\t", index_col=0).reindex(like.index).fillna(1.0)[like.columns]


for test in ["MAIT", "CD14 Mono", "CD4 Naive"]:
    tag = test.replace(" ", "_")
    Pn = pd.read_parquet(RESULTS / f"bench/injected_{tag}.parquet")
    Pnc = pd.read_parquet(RESULTS / f"bench/clean_{tag}.parquet")
    d = DATA / "outrider" / tag
    Po = read_r(d / "injected_selected/pvalue.tsv.gz", Pn)
    co = read_r(d / "injected_selected/padjust.tsv.gz", Pn).to_numpy() < 0.05
    cco = read_r(d / "clean_selected/padjust.tsv.gz", Pnc).to_numpy() < 0.05
    cn, ccn = calls_by(Pn.to_numpy()), calls_by(Pnc.to_numpy())
    tr = t[t.cell_type == test]
    i, j = Pn.index.get_indexer(tr.gene), Pn.columns.get_indexer(tr.donor)
    assert (i >= 0).all() and (j >= 0).all()
    pos = np.zeros(Pn.shape, bool)
    pos[i, j] = True
    dn = np.zeros(Pn.shape, bool)
    dn[i, j] = tr.z.to_numpy() < 0
    nd = Pn.shape[1]
    W = boot_weights(nd)
    one = np.ones(nd)
    for name, a_, b_, den in [("recall", co & pos, cn & pos, pos.sum(0)), ("recall, down", co & dn, cn & dn, dn.sum(0)),
                              ("false calls per donor", co & ~pos, cn & ~pos, one),
                              ("clean calls per donor", cco, ccn, one)]:
        a_, b_ = a_.sum(0), b_.sum(0)
        diff = (W @ (a_ - b_)) / (W @ den)
        add(18, f"{test}: {name}, OUTRIDER minus NB-SVD + eQTL", (a_.sum() - b_.sum()) / den.sum(),
            *np.percentile(diff, [2.5, 97.5]), "paired bootstrap over donors", nd)
    donor_of = np.broadcast_to(np.arange(nd), Pn.shape).ravel()
    po = ap_parts(-np.log(np.clip(Po.to_numpy().ravel(), 1e-300, 1)), pos.ravel(), donor_of)
    pn = ap_parts(-np.log(np.clip(Pn.to_numpy().ravel(), 1e-300, 1)), pos.ravel(), donor_of)
    diff = [wap(po, w) - wap(pn, w) for w in W[:400]]
    add(18, f"{test}: AUPRC, OUTRIDER minus NB-SVD + eQTL", wap(po, one) - wap(pn, one),
        *np.percentile(diff, [2.5, 97.5]), "paired bootstrap over donors (400)", nd)

res = pd.DataFrame(rows)
res.to_csv(RESULTS / "claim_intervals.csv", index=False)
pd.set_option("display.width", 200)
print(res.round(4).to_string(index=False))
