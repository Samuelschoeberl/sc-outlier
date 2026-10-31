"""Real-data outlier table with direction: the clean-mode NB tests of benchmark 1, re-run to keep the sign.

Same cell types, donors, gene filter and test as scripts/02_bulk_vs_celltype.py (clean mode, no injection), plus
the whole-PBMC bulk test. The p-values must equal results/bench/clean_<cell type>.parquet; the script checks this.

Writes data/outliers/outliers.parquet (cell_type, gene, gene_name, donor, p, p_by, direction; p < --keep-p) and
data/outliers/tested.parquet (cell_type, gene, n_donors): the tested (cell type, gene) pairs, whose donors are the
columns of the matching bench parquet. With --trim the cell-type tests use the leave-top-cell-out pseudobulk as
in 02 --trim (checked against results/bench_trim/), and the files are outliers_trim / tested_trim. SVD ranks as in
02 (paths.svd_ranks); --gd: Gavish-Donoho everywhere, files get _gd; lead-eQTL genotypes in the
expectation as in 02 (--no-eqtl: without, files get _noeqtl). With genotypes, genotype_discordant marks calls in genes with
genotype covariates that are not even nominally unusual without them (p >= 1e-3): the donor's expression
contradicts its imputed genotype (an imperfectly tagged eQTL, or something undoing it); reported separately. Calls
that only cross the BY threshold when genotypes are added are not flagged. rank_stable: the call is also made at
both neighbouring SVD ranks (paths.neighbour_ranks; README: 63 % at the selected ranks); always True in bulk,
which keeps Gavish-Donoho.
Usage: python scripts/04_outlier_table.py [--keep-p 1e-3] [--trim] [--gd] [--no-eqtl]
"""
import argparse
import time

import numpy as np
import pandas as pd
from scipy import sparse
from statsmodels.stats.multitest import multipletests

from sc_outlier.genotypes import cis_covariates
from sc_outlier.methods import calls_by, nb_expression, trim_top_cell
from sc_outlier.paths import DATA, RESULTS, neighbour_ranks, pseudobulk_files, svd_ranks

p = argparse.ArgumentParser()
p.add_argument("--keep-p", type=float, default=1e-3)
p.add_argument("--trim", action="store_true")
p.add_argument("--gd", action="store_true")
p.add_argument("--no-eqtl", action="store_true")
p.add_argument("--min-cells", type=int, default=5)
p.add_argument("--min-donors", type=int, default=500)
args = p.parse_args()
SUF = "_trim" * args.trim + "_gd" * args.gd + "_noeqtl" * args.no_eqtl
Q = {} if args.gd else svd_ranks()
OUT = DATA / "outliers"
OUT.mkdir(parents=True, exist_ok=True)

f = pseudobulk_files()
C = sparse.load_npz(f["counts"]).tocsr()
groups = pd.read_parquet(f["groups"])
genes = pd.read_parquet(f["genes"])
donors = np.array(sorted(groups.donor.unique()))


def gene_filter(X):
    return ((X >= 10).mean(axis=1) >= 0.25)


ok = groups[groups.n_cells >= args.min_cells]
types = ok.cell_type.value_counts()
types = types[types >= args.min_donors].index.tolist()
T = sparse.load_npz(f["top_cell"]).tocsr() if args.trim else None
mats = {}
for t in types:
    g = ok[ok.cell_type == t]
    X = C[g.index.to_numpy()].toarray().T.astype(np.float64)
    keep = gene_filter(X)
    X = X[keep]
    if args.trim:
        X = trim_top_cell(X, X, T[g.index.to_numpy()].toarray().T[keep].astype(np.float64))
    mats[t] = (X, np.flatnonzero(keep), g.donor.to_numpy())
d_ix = {d: j for j, d in enumerate(donors)}
B = np.zeros((C.shape[1], len(donors)))
for d, g in groups.groupby("donor"):
    B[:, d_ix[d]] = np.asarray(C[g.index.to_numpy()].sum(axis=0)).ravel()
keep_b = gene_filter(B)
mats["bulk"] = (B[keep_b], np.flatnonzero(keep_b), donors)

rows, tested = [], []
for t, (X, gene_ix, donor_ids) in mats.items():
    t0 = time.time()
    cis = cis_covariates(t, gene_ix, donor_ids) if not args.no_eqtl else None
    P, q, sign = nb_expression(X, q=Q.get(t, "auto"), direction=True, cis=cis)
    ref = pd.read_parquet(RESULTS / f"bench{SUF}" / f"clean_{t.replace(' ', '_')}.parquet")
    assert np.allclose(ref.to_numpy(), P, rtol=1e-6, atol=1e-12), f"{t}: p-values differ from benchmark 1"
    P_by = np.column_stack([multipletests(P[:, j], method="fdr_by")[1] for j in range(P.shape[1])])
    discordant = np.zeros(P.shape, bool)
    if cis:
        rows_cis = np.array(sorted(cis))
        discordant[rows_cis] = (P_by[rows_cis] < 0.05) & (nb_expression(X, q=Q.get(t, "auto"))[0][rows_cis] >= 1e-3)
    stable = np.ones(P.shape, bool)
    if t in Q:
        for qn in neighbour_ranks(Q[t]):
            stable &= calls_by(nb_expression(X, q=qn, cis=cis)[0])
    i, j = np.nonzero(P < args.keep_p)
    rows.append(pd.DataFrame({"cell_type": t, "gene": gene_ix[i], "gene_name": genes.feature_name.to_numpy()[gene_ix[i]],
                              "donor": donor_ids[j], "p": P[i, j], "p_by": P_by[i, j], "direction": sign[i, j].astype(int),
                              "genotype_discordant": discordant[i, j], "rank_stable": stable[i, j]}))
    tested.append(pd.DataFrame({"cell_type": t, "gene": gene_ix, "n_donors": len(donor_ids)}))
    print(f"{t}: q = {q}, {len(i):,} with p < {args.keep_p:g}, {(P_by < 0.05).sum():,} calls, "
          f"{time.time() - t0:.0f} s", flush=True)

out = pd.concat(rows, ignore_index=True)
out.to_parquet(OUT / f"outliers{SUF}.parquet")
pd.concat(tested, ignore_index=True).to_parquet(OUT / f"tested{SUF}.parquet")
calls = out[out.p_by < 0.05]
print(f"\n{len(calls):,} calls (BY < 5 %) in {calls[['gene', 'donor']].drop_duplicates().shape[0]:,} (gene, donor) pairs; "
      f"{(calls.direction < 0).mean():.0%} under-expression; {calls.genotype_discordant.sum():,} genotype-discordant")
print(f"rank-stable: {calls[calls.cell_type != 'bulk'].rank_stable.mean():.0%} of cell-type calls")
print("genotype-discordant calls by gene:", calls[calls.genotype_discordant].gene_name.str.split("_").str[0]
      .value_counts().head(12).to_dict())
print(calls.groupby("cell_type").direction.agg(n="size", under=lambda s: (s < 0).mean()).round(2).to_string())
