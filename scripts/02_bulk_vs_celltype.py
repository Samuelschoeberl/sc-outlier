"""Benchmark 1: which cell-type-specific expression outliers does a bulk (whole-PBMC) test miss?

Per cell type (donors with >= --min-cells cells; cell types with >= --min-donors such donors) a gene x donor
pseudobulk matrix, genes with >= 10 UMIs in >= 25 % of donors (lr-outlier's filter). Bulk = per donor the sum
over all cell types (also the untested rare ones), same gene filter.

Injection (as lr-outlier / the OUTRIDER paper): --per-type (gene, donor) cells per cell type are set to
sf * 2^(mu + z * sd) - 1, with mu, sd the gene's mean and sd of log2(normalised count + 1) over that cell type's
donors and z in +-{2, 3, 4}. Only that cell type changes; the bulk count of the donor changes by the same
number of UMIs. A (donor, gene) is injected in at most one cell type.

Both modes run the NB test with SVD expectation and leave-one-out dispersion (sc_outlier.methods.nb_expression)
per cell type and on bulk; calls are BY per donor < 5 %:
  clean     calls per donor on the real data (calibration; real outliers included)
  injected  recall of the injected cells in their cell type's test and in the bulk test

With --trim the cell-type tests use the leave-top-cell-out pseudobulk (methods.trim_top_cell, top cells from
scripts/11_top_cell_matrix.py; same genes as without), bulk is unchanged, and outputs get _trim. Cell-type
tests use the SVD rank chosen in scripts/12_rank_selection.py (paths.svd_ranks; bulk: Gavish-Donoho); with --gd
every test uses Gavish-Donoho and outputs get _gd. The expectation includes the donors' lead-eQTL genotypes
(methods.nb_expression's cis, scripts/14_eqtl_leads.py); --no-eqtl leaves them out, outputs get _noeqtl. In
injected mode a cell-type call is also checked at the neighbouring SVD ranks (paths.neighbour_ranks): recall of
calls that hold at both (rank-stable, as 04's rank_stable).

Writes results/bench/<mode>_<cell type>.parquet (p-values), results/bench/truth.parquet,
results/bulk_vs_celltype.csv (recall per cell type), results/clean_calls.csv.
Usage: python scripts/02_bulk_vs_celltype.py [--seed 0] [--per-type 400] [--trim] [--gd] [--no-eqtl]
"""
import argparse
import time

import numpy as np
import pandas as pd
from scipy import sparse

from sc_outlier.genotypes import cis_covariates
from sc_outlier.methods import calls_by, nb_expression, size_factors, trim_top_cell
from sc_outlier.paths import RESULTS, neighbour_ranks, pseudobulk_files, svd_ranks

p = argparse.ArgumentParser()
p.add_argument("--seed", type=int, default=0)
p.add_argument("--per-type", type=int, default=400)
p.add_argument("--min-cells", type=int, default=5)
p.add_argument("--min-donors", type=int, default=500)
p.add_argument("--trim", action="store_true")
p.add_argument("--gd", action="store_true")
p.add_argument("--no-eqtl", action="store_true")
args = p.parse_args()
rng = np.random.default_rng(args.seed)
SUF = "_trim" * args.trim + "_gd" * args.gd + "_noeqtl" * args.no_eqtl
OUT = RESULTS / f"bench{SUF}"
OUT.mkdir(parents=True, exist_ok=True)

f = pseudobulk_files()
C = sparse.load_npz(f["counts"]).tocsr()
T = sparse.load_npz(f["top_cell"]).tocsr() if args.trim else None
groups = pd.read_parquet(f["groups"])
genes = pd.read_parquet(f["genes"])
donors = sorted(groups.donor.unique())
d_ix = {d: j for j, d in enumerate(donors)}


def gene_filter(X):
    return ((X >= 10).mean(axis=1) >= 0.25)


# --- per cell type matrices and bulk ---------------------------------------------------------------
ok = groups[groups.n_cells >= args.min_cells]
types = ok.cell_type.value_counts()
types = types[types >= args.min_donors].index.tolist()
mats = {}
for t in types:
    g = ok[ok.cell_type == t]
    X = C[g.index.to_numpy()].toarray().T.astype(np.float64)  # gene x donor
    keep = gene_filter(X)
    mats[t] = dict(X=X[keep], genes=np.flatnonzero(keep), donors=g.donor.to_numpy(),
                   umis=g.umis.to_numpy())
    if args.trim:
        mats[t]["top"] = T[g.index.to_numpy()].toarray().T[keep].astype(np.float64)
    print(f"{t}: {X.shape[1]} donors, {keep.sum():,} genes", flush=True)
B = np.zeros((C.shape[1], len(donors)))
for d, g in groups.groupby("donor"):
    B[:, d_ix[d]] = np.asarray(C[g.index.to_numpy()].sum(axis=0)).ravel()
total_umis = groups.groupby("donor").umis.sum()

# --- injection -------------------------------------------------------------------------------------
truth, used = [], set()
inj = {t: m["X"].copy() for t, m in mats.items()}
Binj = B.copy()
for t, m in mats.items():
    X = m["X"]
    sf = size_factors(X)
    L = np.log2(X / sf + 1)
    mu, sd = L.mean(axis=1), L.std(axis=1, ddof=1)
    n = 0
    while n < args.per_type:
        i, j = rng.integers(X.shape[0]), rng.integers(X.shape[1])
        gene, donor = m["genes"][i], m["donors"][j]
        if (gene, donor) in used:
            continue
        used.add((gene, donor))
        z = rng.choice([-4, -3, -2, 2, 3, 4])
        new = max(0.0, np.round(sf[j] * (2 ** (mu[i] + z * sd[i]) - 1)))
        Binj[gene, d_ix[donor]] += new - X[i, j]
        truth.append(dict(cell_type=t, gene=gene, gene_name=genes.feature_name.iloc[gene], donor=donor, z=z,
                          count_before=X[i, j], count_after=new,
                          bulk_before=B[gene, d_ix[donor]], type_share=m["umis"][j] / total_umis[donor]))
        inj[t][i, j] = new
        n += 1
truth = pd.DataFrame(truth)
truth.to_parquet(OUT / "truth.parquet")


# --- tests ---------------------------------------------------------------------------------------
Q = {} if args.gd else svd_ranks()


def run(name, X, gene_ix, donor_ids, mode):
    t0 = time.time()
    cis = cis_covariates(name, gene_ix, donor_ids) if not args.no_eqtl else None
    P, q = nb_expression(X, q=Q.get(name, "auto"), cis=cis)
    pd.DataFrame(P, index=gene_ix, columns=donor_ids).to_parquet(OUT / f"{mode}_{name.replace(' ', '_')}.parquet")
    calls = calls_by(P)
    stable = calls.copy()
    if mode == "injected" and name in Q:
        for qn in neighbour_ranks(Q[name]):
            stable &= calls_by(nb_expression(X, q=qn, cis=cis)[0])
    print(f"{mode} {name}: q = {q}, {time.time() - t0:.0f} s, median calls / donor {np.median(calls.sum(axis=0)):.0f}",
          flush=True)
    return P, calls, stable


keep_b = gene_filter(B)
clean_rows, rec = [], []
for mode in ["clean", "injected"]:
    res = {}
    for t, m in mats.items():
        X = m["X"] if mode == "clean" else inj[t]
        if args.trim:
            X = trim_top_cell(X, m["X"], m["top"])
        res[t] = run(t, X, m["genes"], m["donors"], mode)
    Bm = B if mode == "clean" else Binj
    res["bulk"] = run("bulk", Bm[keep_b], np.flatnonzero(keep_b), np.array(donors), mode)
    if mode == "clean":
        for t, (P, calls, _) in res.items():
            per = calls.sum(axis=0)
            clean_rows.append(dict(test=t, donors=calls.shape[1], genes=calls.shape[0], calls_median=np.median(per),
                                   calls_mean=per.mean(), calls_max=per.max(),
                                   frac_p_lt_1e4=(P < 1e-4).mean() / 1e-4))
        continue
    b_row = {g: i for i, g in enumerate(np.flatnonzero(keep_b))}
    for r in truth.itertuples():
        m = mats[r.cell_type]
        i, j = np.searchsorted(m["genes"], r.gene), np.flatnonzero(m["donors"] == r.donor)[0]
        P, calls, stable = res[r.cell_type]
        Pb, callsb, _ = res["bulk"]
        bi = b_row.get(r.gene)
        rec.append(dict(p_type=P[i, j], called_type=calls[i, j], called_type_stable=stable[i, j],
                        p_bulk=np.nan if bi is None else Pb[bi, d_ix[r.donor]],
                        called_bulk=False if bi is None else callsb[bi, d_ix[r.donor]]))

truth = pd.concat([truth, pd.DataFrame(rec)], axis=1)
truth.to_parquet(OUT / "truth.parquet")
pd.DataFrame(clean_rows).to_csv(RESULTS / f"clean_calls{SUF}.csv", index=False)

summ = truth.assign(direction=np.where(truth.z > 0, "up", "down")).groupby("cell_type").agg(
    share_median=("type_share", "median"), recall_type=("called_type", "mean"),
    recall_type_stable=("called_type_stable", "mean"), recall_bulk=("called_bulk", "mean"),
    up_type=("called_type", lambda s: s[truth.loc[s.index, "z"] > 0].mean()),
    up_bulk=("called_bulk", lambda s: s[truth.loc[s.index, "z"] > 0].mean()),
    down_type=("called_type", lambda s: s[truth.loc[s.index, "z"] < 0].mean()),
    down_bulk=("called_bulk", lambda s: s[truth.loc[s.index, "z"] < 0].mean()),
).sort_values("share_median", ascending=False)
summ.to_csv(RESULTS / f"bulk_vs_celltype{SUF}.csv")
pd.set_option("display.width", 200)
print(summ.round(3))
print(pd.DataFrame(clean_rows).round(2))
