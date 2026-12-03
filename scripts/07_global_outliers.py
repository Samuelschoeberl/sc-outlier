"""Benchmark 2: does bulk catch up when an outlier acts in more than one cell type?

Same cell types, donors, gene filter and NB test as scripts/02_bulk_vs_celltype.py. Each injection picks a seed
(tested cell type, tested gene, donor) and multiplies the donor's count of that gene by a fold change f in {0.2,
0.33, 0.5, 2, 3, 5}, rounded, in every pseudobulk group of one scope:
  one       the seed cell type only (benchmark 1's setting, on the fold-change scale)
  lineage   all cell types of the seed's lineage (T, NK / ILC, B, myeloid), tested or not
  all       every cell type of the donor, tested or not (a cis-acting germline variant)
The bulk count changes by the sum of the changed UMIs. Scaling the donor's own counts (not a z-score of the
population, as in 02) keeps the same effect in every cell type. A (gene, donor) is injected at most once.

Recall per injection, calls BY < 5 %:
  seed     the seed cell type's test (BY per donor within that test)
  any      any cell-type test of that (gene, donor) (separate BY per test: optimistic, more tests per donor)
  pooled   any cell-type test, BY per donor over all cell-type tests at once (methods.calls_by_pooled)
  bulk     the whole-PBMC test
The calibration of pooled vs separate calls is read from benchmark 1's clean p-values (results/bench/clean_*).

With --trim the cell-type tests use the leave-top-cell-out pseudobulk as in 02 --trim; outputs get _trim. SVD ranks
as in 02 (paths.svd_ranks); --gd: Gavish-Donoho everywhere, outputs get _gd. Lead-eQTL genotypes in the
expectation as in 02; --no-eqtl: without, outputs get _noeqtl.

Per injection, truth.parquet also keeps the pattern across cell-type tests, for scripts/17_effect_reach.py:
n_testable (tests with this gene and donor), n_called (BY per donor within each test, as in 04), n_p3 (tests with
p < 1e-3) and n_lineages_p3 (lineages among those tests).

Writes results/bench_global/truth.parquet, results/global_vs_celltype.csv (recall by scope and fold change),
results/global_clean_calls.csv. Needs results/bench/ from 02 (results/bench_trim/ with --trim). A --seed other than
0 adds _seed<N> to these outputs, so extra runs do not replace the default one.
Usage: python scripts/07_global_outliers.py [--seed 0] [--per-scope 1200] [--trim] [--gd] [--no-eqtl]
"""
import argparse
import time

import numpy as np
import pandas as pd
from scipy import sparse

from sc_outlier.genotypes import cis_covariates
from sc_outlier.methods import calls_by, calls_by_pooled, nb_expression, trim_top_cell
from sc_outlier.paths import RESULTS, pseudobulk_files, svd_ranks

p = argparse.ArgumentParser()
p.add_argument("--seed", type=int, default=0)
p.add_argument("--per-scope", type=int, default=1200)
p.add_argument("--min-cells", type=int, default=5)
p.add_argument("--min-donors", type=int, default=500)
p.add_argument("--trim", action="store_true")
p.add_argument("--gd", action="store_true")
p.add_argument("--no-eqtl", action="store_true")
args = p.parse_args()
rng = np.random.default_rng(args.seed)
SUF = "_trim" * args.trim + "_gd" * args.gd + "_noeqtl" * args.no_eqtl
Q = {} if args.gd else svd_ranks()
RUN = SUF + (f"_seed{args.seed}" if args.seed else "")
OUT = RESULTS / f"bench_global{RUN}"
OUT.mkdir(parents=True, exist_ok=True)

LINEAGE = {
    "T": ["CD4 TCM", "CD4 Naive", "CD4 TEM", "CD4 CTL", "CD4 Proliferating", "Treg", "CD8 TEM", "CD8 Naive",
          "CD8 TCM", "CD8 Proliferating", "MAIT", "gdT", "dnT"],
    "NK": ["NK", "NK_CD56bright", "NK Proliferating", "ILC"],
    "B": ["B naive", "B intermediate", "B memory", "Plasmablast"],
    "myeloid": ["CD14 Mono", "CD16 Mono", "cDC1", "cDC2", "pDC", "ASDC"],
}
LINEAGE_OF = {t: lin for lin, ts in LINEAGE.items() for t in ts}
FOLDS = [0.2, 1 / 3, 0.5, 2, 3, 5]

f = pseudobulk_files()
C = sparse.load_npz(f["counts"]).tocsr()
T = sparse.load_npz(f["top_cell"]).tocsr() if args.trim else None
groups = pd.read_parquet(f["groups"])
genes = pd.read_parquet(f["genes"])
donors = sorted(groups.donor.unique())
d_ix = {d: j for j, d in enumerate(donors)}
rows_of = {d: dict(zip(g.cell_type, g.index)) for d, g in groups.groupby("donor")}
umis_of = {d: dict(zip(g.cell_type, g.umis)) for d, g in groups.groupby("donor")}


def gene_filter(X):
    return ((X >= 10).mean(axis=1) >= 0.25)


# --- per cell type matrices and bulk (as in 02) ----------------------------------------------------
ok = groups[groups.n_cells >= args.min_cells]
types = ok.cell_type.value_counts()
types = types[types >= args.min_donors].index.tolist()
mats = {}
for t in types:
    g = ok[ok.cell_type == t]
    X = C[g.index.to_numpy()].toarray().T.astype(np.float64)  # gene x donor
    keep = gene_filter(X)
    m = dict(X=X[keep], genes=np.flatnonzero(keep), donors=g.donor.to_numpy())
    m["g_ix"] = {gene: i for i, gene in enumerate(m["genes"])}
    m["d_ix"] = {d: j for j, d in enumerate(m["donors"])}
    if args.trim:
        m["top"] = T[g.index.to_numpy()].toarray().T[keep].astype(np.float64)
    mats[t] = m
B = np.zeros((C.shape[1], len(donors)))
for d, g in groups.groupby("donor"):
    B[:, d_ix[d]] = np.asarray(C[g.index.to_numpy()].sum(axis=0)).ravel()
total_umis = groups.groupby("donor").umis.sum()

# --- injection -------------------------------------------------------------------------------------
truth, used = [], set()
inj = {t: m["X"].copy() for t, m in mats.items()}
Binj = B.copy()
for scope in ["one", "lineage", "all"]:
    n = 0
    while n < args.per_scope:
        seed = types[rng.integers(len(types))]
        m = mats[seed]
        i, j = rng.integers(len(m["genes"])), rng.integers(len(m["donors"]))
        gene, donor = m["genes"][i], m["donors"][j]
        if (gene, donor) in used:
            continue
        used.add((gene, donor))
        fc = FOLDS[rng.integers(len(FOLDS))]
        in_scope = {"one": [seed], "lineage": LINEAGE[LINEAGE_OF[seed]], "all": list(rows_of[donor])}[scope]
        delta, changed = 0.0, []
        for t in in_scope:
            row = rows_of[donor].get(t)
            if row is None:
                continue
            before = C[row, gene]
            after = np.round(before * fc)
            delta += after - before
            mt = mats.get(t)
            if mt is not None and gene in mt["g_ix"] and donor in mt["d_ix"]:
                inj[t][mt["g_ix"][gene], mt["d_ix"][donor]] = after
                changed.append(t)
        bulk_before = B[gene, d_ix[donor]]
        Binj[gene, d_ix[donor]] += delta
        truth.append(dict(scope=scope, seed=seed, lineage=LINEAGE_OF[seed], gene=gene,
                          gene_name=genes.feature_name.iloc[gene], donor=donor, fc=fc,
                          seed_before=m["X"][i, j], bulk_before=bulk_before, bulk_after=bulk_before + delta,
                          seed_share=umis_of[donor][seed] / total_umis[donor],
                          scope_share=sum(umis_of[donor].get(t, 0) for t in in_scope) / total_umis[donor],
                          n_tested=len(changed)))
        n += 1
truth = pd.DataFrame(truth)
print(f"{len(truth):,} injections; cell-type tests changed per injection (median): "
      + ", ".join(f"{s} {g.n_tested.median():.0f}" for s, g in truth.groupby("scope", sort=False)), flush=True)


# --- tests -----------------------------------------------------------------------------------------
def run(name, X, gene_ix, donor_ids):
    t0 = time.time()
    P, q = nb_expression(X, q=Q.get(name, "auto"), cis=cis_covariates(name, gene_ix, donor_ids) if not args.no_eqtl else None)
    print(f"{name}: q = {q}, {time.time() - t0:.0f} s", flush=True)
    return P


keep_b = gene_filter(B)
P = {t: run(t, trim_top_cell(inj[t], mats[t]["X"], mats[t]["top"]) if args.trim else inj[t], mats[t]["genes"],
             mats[t]["donors"]) for t in types}
Pb = run("bulk", Binj[keep_b], np.flatnonzero(keep_b), np.array(donors))
sep = {t: calls_by(P[t]) for t in types}
pooled = calls_by_pooled({t: (P[t], mats[t]["donors"]) for t in types})
callsb = calls_by(Pb)
b_row = {g: i for i, g in enumerate(np.flatnonzero(keep_b))}

rec = []
for r in truth.itertuples():
    ms = mats[r.seed]
    i, j = ms["g_ix"][r.gene], ms["d_ix"][r.donor]
    hits = [(t, mats[t]["g_ix"][r.gene], mats[t]["d_ix"][r.donor]) for t in types
            if r.gene in mats[t]["g_ix"] and r.donor in mats[t]["d_ix"]]
    bi = b_row.get(r.gene)
    p3 = [t for t, a, b in hits if P[t][a, b] < 1e-3]
    rec.append(dict(n_testable=len(hits), n_called=sum(bool(sep[t][a, b]) for t, a, b in hits), n_p3=len(p3),
                    n_lineages_p3=len({LINEAGE_OF[t] for t in p3}), p_seed=P[r.seed][i, j], called_seed=sep[r.seed][i, j],
                    called_any=any(sep[t][a, b] for t, a, b in hits),
                    called_pooled=any(pooled[t][a, b] for t, a, b in hits),
                    p_bulk=np.nan if bi is None else Pb[bi, d_ix[r.donor]],
                    called_bulk=False if bi is None else callsb[bi, d_ix[r.donor]]))
truth = pd.concat([truth, pd.DataFrame(rec)], axis=1)
truth["bulk_fc"] = (truth.bulk_after + 1) / (truth.bulk_before + 1)
truth.to_parquet(OUT / "truth.parquet")

# --- calibration of pooled calls on benchmark 1's clean p-values -----------------------------------
clean = {t: pd.read_parquet(RESULTS / f"bench{SUF}" / f"clean_{t.replace(' ', '_')}.parquet") for t in types}
pooled_clean = calls_by_pooled({t: (c.to_numpy(), c.columns.to_numpy()) for t, c in clean.items()})
per_sep, per_pool = pd.Series(0.0, index=donors), pd.Series(0.0, index=donors)
for t, c in clean.items():
    per_sep[c.columns] += calls_by(c.to_numpy()).sum(axis=0)
    per_pool[c.columns] += pooled_clean[t].sum(axis=0)
cal = pd.DataFrame(dict(rule=["separate BY per test", "pooled BY per donor"],
                        calls_mean=[per_sep.mean(), per_pool.mean()], calls_median=[per_sep.median(), per_pool.median()],
                        donors_with_call=[(per_sep > 0).mean(), (per_pool > 0).mean()]))
cal.to_csv(RESULTS / f"global_clean_calls{RUN}.csv", index=False)

# --- summaries -------------------------------------------------------------------------------------
pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)
rc = ["called_seed", "called_any", "called_pooled", "called_bulk"]
summ = truth.groupby(["scope", "fc"], sort=False)[rc].mean()
summ["bulk_fc_median"] = truth.groupby(["scope", "fc"], sort=False).bulk_fc.median()
summ["n"] = truth.groupby(["scope", "fc"], sort=False).size()
summ = summ.sort_index(level="fc", sort_remaining=False)
summ.to_csv(RESULTS / f"global_vs_celltype{RUN}.csv")
print("\nRecall by scope and fold change\n", summ.round(3), sep="")
up = truth[truth.fc > 1]
print("\nUp-regulations, recall by lineage of the seed\n",
      up.groupby(["scope", "lineage"], sort=False)[rc + ["scope_share"]].mean().round(3), sep="")
bins = pd.cut(up.scope_share, [0, 0.01, 0.03, 0.1, 0.2, 0.5, 1.0])
print("\nUp-regulations, recall by the scope's share of the donor's UMIs\n",
      up.groupby(["scope", bins], observed=True)[rc].mean().round(3), sep="")
print("\nCalibration on clean data (17 cell-type tests per donor)\n", cal.round(2), sep="")
