"""Effect reach: among outliers the cell-type tests detect in real data, how many act in one cell type, one lineage or all?

A call in one cell type does not mean the effect is confined to it: the other cell types may lack the power to
call it. Benchmark 2 (scripts/07_global_outliers.py) knows the reach of each injection and sends it through the same
tests, so it gives the pattern of tests that an effect of a given reach and fold change produces.

Each detected (gene, donor) pair (at least one cell-type call, BY per donor within a test, as in 04) is described by
the number of cell-type tests with p < 1e-3, whether they span more than one lineage, and the number of tests the
gene and donor could be tested in (stratum). The real patterns are fitted by EM as a mixture over the components
(reach, fold change), separately for up- and down-regulation; shares are summed over fold changes per reach.
Pairs testable in fewer than 2 tests are left out: their reach cannot be seen.

The shares refer to detected pairs. Effects too weak to be called anywhere are not in them, and neither the mixture
nor the injections say how many there are.

Validation: mixtures of known reach are drawn from the last seed's injections and fitted with the other seeds'.
Intervals: bootstrap of the real pairs and of the injections.

Real pairs, primary set: at least one call passing the three checks (not single-cell, not genotype-discordant, rank-
stable), without donors with >= 20 such calls (clonal and other aberrant donors). Other sets: see SETS.

Writes results/effect_reach.csv, effect_reach_validation.csv, effect_reach_fit.csv.
Needs results/bench_global*/truth.parquet with the pattern columns (07), data/outliers/ (04), top_cell_calls.csv (10).
Usage: python scripts/17_effect_reach.py [--boot 1000] [--seed 0]
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from sc_outlier.paths import DATA, RESULTS, pseudobulk_files

p = argparse.ArgumentParser()
p.add_argument("--boot", type=int, default=1000)
p.add_argument("--seed", type=int, default=0)
p.add_argument("--min-cells", type=int, default=5)
args = p.parse_args()
rng = np.random.default_rng(args.seed)

SCOPES = ["one", "lineage", "all"]
ALPHA = 0.25  # pseudocount per pattern cell
N_K, N_LIN, N_STRATA = 5, 2, 4
N_CELLS = N_K * N_LIN


def strata(n):
    return np.digitize(n, [4, 8, 13])  # 2-3, 4-7, 8-12, 13+ tests


def pattern(n_p3, n_lin):
    k = np.digitize(np.clip(n_p3, 1, None), [2, 3, 4, 6])  # 1, 2, 3, 4-5, 6+ tests
    return k * N_LIN + (np.asarray(n_lin) >= 2).astype(int)


# --- injections --------------------------------------------------------------------------------------
files = sorted(Path(RESULTS).glob("bench_global/truth.parquet")) + sorted(Path(RESULTS).glob("bench_global_seed*/truth.parquet"))
inj = pd.concat([pd.read_parquet(f).assign(run=i) for i, f in enumerate(files)], ignore_index=True)
assert "n_p3" in inj, "re-run scripts/07_global_outliers.py: truth.parquet has no pattern columns"
LIN = inj[["seed", "lineage"]].drop_duplicates().set_index("seed").lineage.to_dict()
inj["up"] = inj.fc > 1
det = inj[(inj.n_called > 0) & (inj.n_testable >= 2)].copy()
det["s"], det["x"] = strata(det.n_testable), pattern(det.n_p3, det.n_lineages_p3)
det["fc_key"] = det.fc.round(2)
print(f"{len(inj):,} injections in {len(files)} runs; {inj.n_called.gt(0).sum():,} called in a cell type, "
      f"{len(det):,} of them testable in >= 2 tests", flush=True)
print("\nInjected, detected: share called in exactly one test, and with p < 1e-3 in exactly one test")
print(det.groupby("scope", sort=False).agg(n=("x", "size"), called_one=("n_called", lambda s: (s == 1).mean()),
                                           p3_one=("n_p3", lambda s: (s <= 1).mean())).round(3))


def counts(d, comps):
    N = np.zeros((len(comps), N_STRATA, N_CELLS))
    ix = {c: i for i, c in enumerate(comps)}
    for c, s, x, n in d.groupby(["comp", "s", "x"]).size().reset_index().itertuples(index=False):
        N[ix[c], s, x] = n
    return N


def to_a(N):
    A = (N + ALPHA) / (N.sum(axis=2, keepdims=True) + ALPHA * N_CELLS)
    return A.reshape(A.shape[0], -1)


def em(A, n, iters=3000, tol=1e-8):
    w = np.ones(A.shape[0]) / A.shape[0]
    for _ in range(iters):
        new = w * (A * (n / (w @ A))).sum(axis=1) / n.sum()
        if np.abs(new - w).max() < tol:
            return new
        w = new
    return w


def reach(w, comps):
    return np.array([sum(v for v, c in zip(w, comps) if c[0] == s) for s in SCOPES])


def comps_for(up):
    d = det[det.up == up].copy()
    d["comp"] = list(zip(d.scope, d.fc_key))
    return d, sorted(d.comp.unique(), key=lambda c: (SCOPES.index(c[0]), c[1]))


# --- real pairs --------------------------------------------------------------------------------------
o = pd.read_parquet(DATA / "outliers" / "outliers.parquet")
ct = o[o.cell_type != "bulk"].copy()
ct["lin"] = ct.cell_type.map(LIN)
assert ct.lin.notna().all()
top = pd.read_csv(RESULTS / "top_cell_calls.csv")
calls = ct[ct.p_by < 0.05].merge(top[["cell_type", "gene", "donor", "single_cell"]], on=["cell_type", "gene", "donor"], how="left")
assert calls.single_cell.notna().all()
calls["passes"] = ~calls.single_cell.astype(bool) & ~calls.genotype_discordant & calls.rank_stable
per_donor = calls[calls.passes].groupby("donor").size()

tested = pd.read_parquet(DATA / "outliers" / "tested.parquet")
tested = tested[tested.cell_type != "bulk"]
genes_of = tested.groupby("cell_type").gene.apply(set).to_dict()
groups = pd.read_parquet(pseudobulk_files()["groups"])
groups = groups[(groups.n_cells >= args.min_cells) & groups.cell_type.isin(genes_of)]
donors_of = groups.assign(donor=groups.donor.astype(str)).groupby("cell_type").donor.apply(set).to_dict()


def real_pairs(sel):
    keys = sel[["gene", "donor"]].drop_duplicates()
    a = keys.merge(ct, on=["gene", "donor"])
    g = a.groupby(["gene", "donor"])
    r = g.agg(n_called=("p_by", lambda s: (s < 0.05).sum()), n_p3=("p", "size"), n_lin=("lin", "nunique"),
              direction=("direction", "mean")).reset_index()
    r["n_testable"] = [sum(g_ in genes_of[t] and d in donors_of[t] for t in genes_of) for g_, d in zip(r.gene, r.donor)]
    return r


def histogram(r):
    r = r[r.n_testable >= 2]
    n = np.zeros((N_STRATA, N_CELLS))
    np.add.at(n, (strata(r.n_testable), pattern(r.n_p3, r.n_lin)), 1)
    return n


def fit(r, up):
    d, comps = comps_for(up)
    N = counts(d, comps)
    n = histogram(r[(r.direction > 0) == up]).ravel()
    w = em(to_a(N), n)
    boots = []
    for _ in range(args.boot):
        nb = rng.multinomial(int(n.sum()), n / n.sum())
        Nb = np.zeros_like(N)
        for c in range(N.shape[0]):
            for s in range(N_STRATA):
                t = int(N[c, s].sum())
                if t:
                    Nb[c, s] = rng.multinomial(t, N[c, s] / t)
        boots.append(reach(em(to_a(Nb), nb, iters=500, tol=1e-6), comps))
    return w, comps, n, to_a(N), np.array(boots)


SETS = {
    "primary: passes checks, without donors >= 20 passing calls": (calls[calls.passes], 20),
    "without donors >= 10 passing calls": (calls[calls.passes], 10),
    "without donors >= 50 passing calls": (calls[calls.passes], 50),
    "all donors": (calls[calls.passes], None),
    "all calls (no checks), without donors >= 20 passing calls": (calls, 20),
}
res, fits = [], []
for name, (sel, limit) in SETS.items():
    excl = [] if limit is None else per_donor[per_donor >= limit].index
    r = real_pairs(sel[~sel.donor.isin(excl)])
    use = r[r.n_testable >= 2]
    print(f"\n{name}: {len(excl)} donors left out; {len(r):,} pairs, {len(use):,} testable in >= 2 tests; "
          f"called in one test {(use.n_called == 1).mean():.2f}, p < 1e-3 in one test {(use.n_p3 == 1).mean():.2f}", flush=True)
    for up in [True, False]:
        lab = "up" if up else "down"
        w, comps, n, A, B = fit(r, up)
        sh = reach(w, comps)
        for i, s in enumerate(SCOPES):
            res.append(dict(set=name, direction=lab, pairs=int(n.sum()), reach=s, share=sh[i],
                            lo=np.percentile(B[:, i], 2.5), hi=np.percentile(B[:, i], 97.5)))
        print(f"  {lab}: n = {int(n.sum())}; " + ", ".join(f"{s} {sh[i]:.2f} ({np.percentile(B[:, i], 2.5):.2f}-{np.percentile(B[:, i], 97.5):.2f})" for i, s in enumerate(SCOPES)), flush=True)
        if name.startswith("primary"):
            exp = (w @ A) * np.repeat(n.reshape(N_STRATA, N_CELLS).sum(axis=1), N_CELLS)
            ob, ex = n.reshape(N_STRATA, N_CELLS).sum(axis=0), exp.reshape(N_STRATA, N_CELLS).sum(axis=0)
            for x in range(N_CELLS):
                fits.append(dict(direction=lab, k_bin=["1", "2", "3", "4-5", "6+"][x // N_LIN], lineages="2+" if x % N_LIN else "1",
                                 observed=ob[x], expected=ex[x]))
res = pd.DataFrame(res)
res.to_csv(RESULTS / "effect_reach.csv", index=False)
fits = pd.DataFrame(fits)
fits.to_csv(RESULTS / "effect_reach_fit.csv", index=False)
print("\nPrimary set: observed vs fitted patterns\n", fits.round(1).to_string(index=False), sep="")

# --- validation: known mixtures from a held-out run -----------------------------------------------------
primary_n = res[res.set.str.startswith("primary")].groupby("direction").pairs.first().to_dict()
last = det.run.max()
MIX = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (0.6, 0.2, 0.2), (0.2, 0.2, 0.6), (1 / 3, 1 / 3, 1 / 3)]
val = []
for up in [True, False]:
    lab = "up" if up else "down"
    d, comps = comps_for(up)
    A = to_a(counts(d[d.run != last], comps))
    held = {s: d[(d.run == last) & (d.scope == s)] for s in SCOPES}
    n_real = primary_n[lab]
    for mix in MIX:
        est = []
        for _ in range(200):
            take = rng.multinomial(n_real, mix)
            parts = [held[s].iloc[rng.integers(len(held[s]), size=m)] for s, m in zip(SCOPES, take) if m]
            sam = pd.concat(parts)
            n = np.zeros((N_STRATA, N_CELLS))
            np.add.at(n, (sam.s.to_numpy(), sam.x.to_numpy()), 1)
            est.append(reach(em(A, n.ravel(), iters=500, tol=1e-6), comps))
        est = np.array(est)
        for i, s in enumerate(SCOPES):
            val.append(dict(direction=lab, n=n_real, true_one=mix[0], true_lineage=mix[1], true_all=mix[2], reach=s, true=mix[i],
                            estimate=est[:, i].mean(), rmse=np.sqrt(((est[:, i] - mix[i]) ** 2).mean())))
val = pd.DataFrame(val)
val.to_csv(RESULTS / "effect_reach_validation.csv", index=False)
print("\nValidation on a held-out run (mean estimate, RMSE)\n",
      val.round(2).pivot_table(index=["direction", "true_one", "true_lineage", "true_all"], columns="reach", values=["estimate", "rmse"], sort=False).round(2), sep="")
print("\nDetected pairs by reach\n", res[res.set.str.startswith("primary")].round(3).drop(columns="set").to_string(index=False), sep="")
