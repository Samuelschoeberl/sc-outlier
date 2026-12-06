"""Aberrant donors: clonal, composition and state flags before gene-level calls (experiment 15).

A clonal B-cell expansion floods a donor's call list with real but non-genetic outliers (README, clonal B-cell
donors). Donor-level flags from data the test already has, all robust z (median / MAD over donors), |z| >= --z:
  clonal_b    B cells (B naive + intermediate + memory, summed; donors with >= --min-cells): log2((IGKC + 1) /
              (IGLC1 + 2 + 3 + 7 + 1)). An expanded B-cell clone uses one light chain.
  clonal_t    the same with TRBC1 / TRBC2 in each T effector type (CD8 TEM, CD4 TEM, CD4 CTL, CD8 TCM, gdT); any of
              them. A T-cell clone uses one of the two TCR beta constant genes (the flow-cytometry TRBC1 assay).
  expansion   logit of a lineage's share of the donor's cells (T, NK, B, myeloid; 07's map), positive z only.
  interferon  mean log2 CPM of 8 interferon-stimulated genes in the donor's bulk (IFI6, ISG15, IFI44L, MX1, RSAD2,
              IFIT1, IFIT3, OAS1): an acute infection or interferon state, positive z only.
  burden      after the test: >= --burden distinct genes with a call passing the three checks (not single-cell,
              genotype-concordant, rank-stable; bulk calls: genotype-concordant). Genes, not calls: a germline effect
              called in 10 cell types is one gene.
pre = clonal_b | clonal_t | expansion | interferon, known before any gene-level test. Then: the share of calls in
flagged donors; recall of benchmark 1's injected outliers in flagged and other donors, and the rank of each called
injection in its donor's list (all of the donor's p-values in the 17 cell-type tests and bulk, other injections
left out): how deep a causal gene would sit. With --refit, the clean tests are re-run without the pre-flagged donors
in the reference, and the other donors' calls are compared with those of the full reference (same genes).

Writes results/aberrant_donors.csv (per donor), results/aberrant_summary.csv, with --refit results/aberrant_refit.csv;
log via tee to results/logs/20_aberrant_donors.log.
Usage: python scripts/20_aberrant_donors.py [--z 4] [--burden 20] [--min-cells 20] [--refit]
"""
import argparse
import time

import numpy as np
import pandas as pd

from sc_outlier.data import load_pseudobulk, test_matrices
from sc_outlier.genotypes import cis_covariates
from sc_outlier.methods import calls_by, nb_expression
from sc_outlier.paths import DATA, RESULTS, svd_ranks

p = argparse.ArgumentParser()
p.add_argument("--z", type=float, default=4.0)
p.add_argument("--burden", type=int, default=20)
p.add_argument("--min-cells", type=int, default=20, help="cells a donor needs in a cell type for a constant-gene ratio")
p.add_argument("--refit", action="store_true")
args = p.parse_args()
pd.set_option("display.width", 220)

LINEAGE = {
    "T": ["CD4 TCM", "CD4 Naive", "CD4 TEM", "CD4 CTL", "CD4 Proliferating", "Treg", "CD8 TEM", "CD8 Naive",
          "CD8 TCM", "CD8 Proliferating", "MAIT", "gdT", "dnT"],
    "NK": ["NK", "NK_CD56bright", "NK Proliferating", "ILC"],
    "B": ["B naive", "B intermediate", "B memory", "Plasmablast"],
    "myeloid": ["CD14 Mono", "CD16 Mono", "cDC1", "cDC2", "pDC", "ASDC"],
}
B_TYPES = ["B naive", "B intermediate", "B memory"]
T_TYPES = ["CD8 TEM", "CD4 TEM", "CD4 CTL", "CD8 TCM", "gdT"]
KAPPA, LAMBDA = ["IGKC"], ["IGLC1", "IGLC2", "IGLC3", "IGLC7"]
ISG = ["IFI6", "ISG15", "IFI44L", "MX1", "RSAD2", "IFIT1", "IFIT3", "OAS1"]


def robust_z(v):
    v = np.asarray(v, float)
    med = np.nanmedian(v)
    mad = 1.4826 * np.nanmedian(np.abs(v - med))
    return (v - med) / mad


C, groups, genes = load_pseudobulk()
meta = pd.read_parquet(DATA / "pseudobulk/donors.parquet").set_index("donor")
donors = np.array(sorted(groups.donor.unique()))
mats = test_matrices(C, groups)
TESTS = [t for t in mats if t != "bulk"]

# --- composition: lineage expansions --------------------------------------------------------------
cells = groups.pivot_table(index="donor", columns="cell_type", values="n_cells", aggfunc="sum", fill_value=0).reindex(donors)
total = cells.sum(axis=1)
lin_share = pd.DataFrame({lin: cells[[t for t in ts if t in cells]].sum(axis=1) / total for lin, ts in LINEAGE.items()})
lin_z = pd.DataFrame({lin: robust_z(np.log(lin_share[lin] / (1 - lin_share[lin]))) for lin in LINEAGE}, index=donors)

# --- constant-region ratios: B light chains, T beta chains -------------------------------------------
name = genes.feature_name.str.split("_").str[0].to_numpy()


def ratio_z(types, num, den):
    """Per donor log2((num + 1) / (den + 1)) summed over types (donors with >= min_cells there), and its robust z."""
    g = groups[groups.cell_type.isin(types)]
    sums = {}
    for k, names in [("num", num), ("den", den)]:
        v = np.asarray(C[g.index.to_numpy()][:, np.flatnonzero(np.isin(name, names))].sum(axis=1)).ravel()
        sums[k] = pd.Series(v, index=g.donor.to_numpy()).groupby(level=0).sum().reindex(donors, fill_value=0)
    n = g.groupby("donor").n_cells.sum().reindex(donors, fill_value=0)
    r = np.log2((sums["num"] + 1) / (sums["den"] + 1))
    z = pd.Series(np.nan, index=donors)
    z[n >= args.min_cells] = robust_z(r[n >= args.min_cells])
    return r, z


kl, kl_z = ratio_z(B_TYPES, KAPPA, LAMBDA)
trbc = {t: ratio_z([t], ["TRBC1"], ["TRBC2"]) for t in T_TYPES}
trbc_z = pd.DataFrame({t: z for t, (_, z) in trbc.items()})
trbc_type = trbc_z.abs().idxmax(axis=1, skipna=True).where(trbc_z.notna().any(axis=1))

# --- interferon state (bulk) ------------------------------------------------------------------------
lib = np.asarray(C.sum(axis=1)).ravel()
bulk_lib = pd.Series(lib, index=groups.donor.to_numpy()).groupby(level=0).sum().reindex(donors)
isg_ix = np.flatnonzero(np.isin(name, ISG))
isg_counts = pd.DataFrame(np.asarray(C[:, isg_ix].todense()), index=groups.donor.to_numpy()).groupby(level=0).sum().reindex(donors)
isg = np.log2(isg_counts.div(bulk_lib, axis=0) * 1e6 + 1).mean(axis=1)
isg_z = pd.Series(robust_z(isg), index=donors)

# --- call burden ------------------------------------------------------------------------------------
o = pd.read_parquet(DATA / "outliers/outliers.parquet")
calls = o[o.p_by < 0.05].copy()
top = pd.read_csv(RESULTS / "top_cell_calls.csv")
calls = calls.merge(top[["cell_type", "gene", "donor", "single_cell"]], on=["cell_type", "gene", "donor"], how="left")
is_ct = calls.cell_type != "bulk"
assert calls.loc[is_ct, "single_cell"].notna().all()
calls["passes"] = ~calls.genotype_discordant & (~is_ct | (~calls.single_cell.eq(True) & calls.rank_stable))
n_calls = calls.groupby("donor").size().reindex(donors, fill_value=0)
n_pass = calls[calls.passes].groupby("donor").size().reindex(donors, fill_value=0)
n_genes = calls[calls.passes].groupby("donor").gene.nunique().reindex(donors, fill_value=0)

amb = pd.read_csv(RESULTS / "ambient_donors.csv").set_index("donor")
mm = pd.read_csv(RESULTS / "genotype_mismatch.csv").set_index("donor")
d = pd.DataFrame({
    "sex": meta.sex.reindex(donors), "age": meta.age.reindex(donors), "pool": meta.pool.reindex(donors),
    "n_cells": total, **{f"share_{lin}": lin_share[lin] for lin in LINEAGE}, **{f"z_{lin}": lin_z[lin] for lin in LINEAGE},
    "log2_kappa_lambda": kl, "kl_z": kl_z, "trbc_z": [trbc_z.loc[i, trbc_type[i]] if isinstance(trbc_type[i], str) else np.nan for i in donors],
    "trbc_type": trbc_type, "isg_log2cpm": isg, "isg_z": isg_z,
    "calls": n_calls, "passing_calls": n_pass, "passing_genes": n_genes,
    "foreign_cells": amb.male_like.reindex(donors), "genotype_mismatch": mm["mean"].reindex(donors),
}, index=pd.Index(donors, name="donor"))
d["flag_clonal_b"] = d.kl_z.abs() >= args.z
d["flag_clonal_t"] = d.trbc_z.abs() >= args.z
d["flag_expansion"] = lin_z.max(axis=1) >= args.z
d["flag_interferon"] = d.isg_z >= args.z
d["flag_pre"] = d.flag_clonal_b | d.flag_clonal_t | d.flag_expansion | d.flag_interferon
d["flag_burden"] = d.passing_genes >= args.burden
d["flag_any"] = d.flag_pre | d.flag_burden
d.to_csv(RESULTS / "aberrant_donors.csv")

summary = []


def add(key, value, note=""):
    summary.append(dict(key=key, value=value, note=note))
    print(f"{key}: {value}{'  (' + note + ')' if note else ''}")


FLAGS = ["flag_clonal_b", "flag_clonal_t", "flag_expansion", "flag_interferon", "flag_pre", "flag_burden", "flag_any"]
print(f"=== flags (|robust z| >= {args.z:g}; burden >= {args.burden} genes with passing calls) ===")
for k in FLAGS:
    add(k, int(d[k].sum()), f"{int(d[d[k]].passing_genes.sum())} passing genes, {int(d[d[k]].calls.sum())} calls")
add("expansions by lineage", {lin: int((lin_z[lin] >= args.z).sum()) for lin in LINEAGE})
add("burden donors also pre-flagged", int((d.flag_burden & d.flag_pre).sum()), f"of {int(d.flag_burden.sum())}")
add("share of all calls in pre-flagged donors", round(d[d.flag_pre].calls.sum() / d.calls.sum(), 3))
add("share of passing genes in pre-flagged donors", round(d[d.flag_pre].passing_genes.sum() / d.passing_genes.sum(), 3))
add("share of passing genes in any-flagged donors", round(d[d.flag_any].passing_genes.sum() / d.passing_genes.sum(), 3))
add("median passing genes, pre-flagged vs other", f"{d[d.flag_pre].passing_genes.median():g} vs {d[~d.flag_pre].passing_genes.median():g}")
cols = ["sex", "age", "share_B", "kl_z", "trbc_type", "trbc_z", "isg_z", "calls", "passing_genes"] + FLAGS[:4]
print("\nDonors with the most passing genes:")
print(d.sort_values("passing_genes", ascending=False).head(20)[cols].round(1).to_string())
print("\nPre-flagged donors outside the top 20:")
print(d[d.flag_pre].sort_values("passing_genes", ascending=False).iloc[20:][cols].round(1).to_string())

# --- injected outliers in flagged donors (benchmark 1) ---------------------------------------------
truth = pd.read_parquet(RESULTS / "bench/truth.parquet")
truth["flag_pre"] = truth.donor.map(d.flag_pre)
truth["flag_any"] = truth.donor.map(d.flag_any)
inj = {}
for t in list(mats):
    inj[t] = pd.read_parquet(RESULTS / "bench" / f"injected_{t.replace(' ', '_')}.parquet")
injected_set = set(zip(truth.cell_type, truth.gene, truth.donor))
rank = np.zeros(len(truth), int)
for t, P in inj.items():
    cols = {dn: j for j, dn in enumerate(P.columns)}
    A = P.to_numpy()
    own = truth[truth.cell_type == t]
    mask = {}
    for r in own.itertuples():
        mask.setdefault(r.donor, []).append(P.index.get_loc(r.gene))
    for n, r in enumerate(truth.itertuples()):
        j = cols.get(r.donor)
        if j is None:
            continue
        col = A[:, j]
        below = (col < r.p_type).sum()
        if r.donor in mask:  # other injections of this donor in this test do not count
            below -= sum(col[i] < r.p_type for i in mask[r.donor] if not (t == r.cell_type and P.index[i] == r.gene))
        rank[n] += below
truth["rank_in_donor"] = rank + 1
print("\n=== benchmark 1 injections by donor flag ===")
for flag in ["flag_pre", "flag_any"]:
    g = truth.groupby(flag)
    tab = pd.DataFrame({"n": g.size(), "recall_type": g.called_type.mean(), "recall_bulk": g.called_bulk.mean()})
    called = truth[truth.called_type]
    gc = called.groupby(flag).rank_in_donor
    tab["median_rank_called"] = gc.median()
    tab["top10_called"] = gc.apply(lambda s: (s <= 10).mean())
    print(flag)
    print(tab.round(3).to_string())
    for k, row in tab.iterrows():
        for c in tab.columns:
            add(f"bench1 {flag}={k} {c}", round(float(row[c]), 3))

# --- the reference without pre-flagged donors ------------------------------------------------------
if args.refit:
    print("\n=== refit without pre-flagged donors ===")
    keep = d.index[~d.flag_pre].to_numpy()
    sub = test_matrices(C, groups, keep_donors=keep)
    Q = svd_ranks()
    rows = []
    for t in sub:
        t0 = time.time()
        full = pd.read_parquet(RESULTS / "bench" / f"clean_{t.replace(' ', '_')}.parquet")
        m = sub[t]
        P, q = nb_expression(m["X"], q=Q.get(t, "auto"), cis=cis_covariates(t, m["genes"], m["donors"]))
        new = pd.DataFrame(calls_by(P), index=m["genes"], columns=m["donors"])
        common = full.index.intersection(new.index)
        old = pd.DataFrame(calls_by(full.to_numpy()), index=full.index, columns=full.columns).loc[common, m["donors"]]
        new = new.loc[common]
        both = (old.to_numpy() & new.to_numpy()).sum()
        rows.append(dict(test=t, donors=len(m["donors"]), genes_full=len(full), genes_sub=len(m["genes"]),
                         genes_common=len(common), calls_full=int(old.to_numpy().sum()), calls_sub=int(new.to_numpy().sum()),
                         kept=both, q=q))
        print(f"{t}: {rows[-1]}, {time.time() - t0:.0f} s", flush=True)
    rf = pd.DataFrame(rows)
    rf.to_csv(RESULTS / "aberrant_refit.csv", index=False)
    add("refit: calls of other donors, full reference", int(rf.calls_full.sum()))
    add("refit: calls of other donors, without flagged donors", int(rf.calls_sub.sum()))
    add("refit: calls kept", int(rf.kept.sum()))

pd.DataFrame(summary).to_csv(RESULTS / "aberrant_summary.csv", index=False)
