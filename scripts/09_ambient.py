"""Foreign RNA in a donor's cells: ambient RNA, doublets between donors and misassigned cells, from the sex genes.

OneK1K pools ~13 donors per 10x lane. Y transcripts in a woman's cells can only come from the pool's men. Per
female cell, Y UMIs ~ Poisson(umis * lambda) under a uniform ambient rate lambda (fitted iteratively on the cells
not flagged); cells with P(>= observed) < 1e-4 are "male-like" (sex-discordant). XIST in men is too sparse per
cell (~0.5 UMIs in a female cell) to flag female cells in men reliably, so the analysis is on women.

  cells    male-like female cells: doublets (more UMIs than the donor's cells of that type, XIST about halved) or
           whole male cells (normal UMIs, no XIST)
  donors   share of male-like cells per female donor, and whether contaminated donors get more outlier calls
  ambient  contamination rho = Y per UMI in a cell type's non-flagged female cells / Y per UMI of the whole pool
           (an upper bound: doublets with a small male share are not flagged)

Writes results/ambient_donors.csv, results/ambient_cell_types.csv. Needs data/ambient/cells.parquet (08) and
data/outliers/outliers.parquet (04).
Usage: python scripts/09_ambient.py
"""
import numpy as np
import pandas as pd
from scipy import stats

from sc_outlier.paths import DATA, RESULTS

pd.set_option("display.width", 200)
c = pd.read_parquet(DATA / "ambient/cells.parquet")
c = c[c.cell_type != "Doublet"]
f = c[c.sex == "female"].copy()
flag = np.zeros(len(f), bool)
for _ in range(5):
    lam = f.Y[~flag].sum() / f.umis[~flag].sum()
    flag = stats.poisson.sf(f.Y - 1, f.umis * lam) < 1e-4
f["male_like"] = flag
f["rel_umis"] = f.umis / f.groupby(["donor", "cell_type"]).umis.transform("median")
m = c[c.sex == "male"]
print(f"ambient Y in women {lam * 1e6:.1f} CPM (men {m.Y.sum() / m.umis.sum() * 1e6:.0f}); "
      f"female cells with Y >= 3: {(f.Y >= 3).sum():,} observed, {stats.poisson.sf(2, f.umis * lam).sum():,.0f} under Poisson")
print(f"male-like female cells: {flag.sum():,} of {len(f):,} ({flag.mean():.2%}), {f.Y[flag].sum() / f.Y.sum():.0%} of women's Y UMIs")

# --- donors ----------------------------------------------------------------------------------------
d = f.groupby("donor").agg(pool=("pool", "first"), cells=("male_like", "size"), male_like=("male_like", "mean"),
                           y=("Y", "sum"), xist=("XIST", "sum"), umis=("umis", "sum"))
d["y_cpm"], d["xist_cpm"] = d.y / d.umis * 1e6, d.xist / d.umis * 1e6
calls = pd.read_parquet(DATA / "outliers/outliers.parquet").query("p_by < 0.05")
d["celltype_calls"] = calls[calls.cell_type != "bulk"].groupby("donor").size().reindex(d.index, fill_value=0)
d["bulk_calls"] = calls[calls.cell_type == "bulk"].groupby("donor").size().reindex(d.index, fill_value=0)
d = d.drop(columns=["y", "xist", "umis"])
d.sort_values("male_like", ascending=False).to_csv(RESULTS / "ambient_donors.csv")
heavy = d.index[d.male_like > 0.1]
for lab, sel in [("donors with > 10 % male-like cells", f.donor.isin(heavy)), ("other female donors", ~f.donor.isin(heavy))]:
    x, y = f[sel & f.male_like], f[sel & ~f.male_like]
    print(f"{lab}: male-like cells have {x.rel_umis.median():.2f}x the UMIs of their donor x cell type, XIST "
          f"{x.XIST.sum() / x.umis.sum() * 1e3:.3f} per 1k UMIs (other cells {y.XIST.sum() / y.umis.sum() * 1e3:.3f}, "
          f"men {m.XIST.sum() / m.umis.sum() * 1e3:.3f})")
d["share"] = pd.cut(d.male_like, [-1, 0.02, 0.05, 0.1, 1], labels=["< 2 %", "2-5 %", "5-10 %", "> 10 %"])
print("\nMale-like share per female donor:", d.male_like.describe(percentiles=[0.5, 0.9, 0.99]).round(4).to_dict())
print(d.groupby("share", observed=True).agg(donors=("cells", "size"), celltype_calls_median=("celltype_calls", "median"),
                                            celltype_calls_mean=("celltype_calls", "mean"),
                                            bulk_calls_mean=("bulk_calls", "mean")).round(2))
print("Spearman male-like share vs cell-type calls %.2f, vs bulk calls %.2f" % (
    d.male_like.corr(d.celltype_calls, "spearman"), d.male_like.corr(d.bulk_calls, "spearman")))
print(d[d.male_like > 0.1].drop(columns="share").round(3).to_string())

# --- ambient per pool and cell type ----------------------------------------------------------------
pool_rate = c.groupby("pool").Y.sum() / c.groupby("pool").umis.sum()
g = f[~f.male_like].groupby(["pool", "cell_type"])[["Y", "umis"]].sum()
g["rho"] = g.Y / (g.umis * pool_rate.reindex(g.index.get_level_values("pool")).to_numpy())
g = g[g.umis >= 2e5]  # >= ~200 cells' worth of female UMIs
ct = g.groupby("cell_type").rho.describe()[["count", "25%", "50%", "75%"]].rename(columns={"count": "pools"})
ct["umis_per_cell"] = (c.groupby("cell_type").umis.sum() / c.groupby("cell_type").size()).reindex(ct.index)
ct = ct.sort_values("50%", ascending=False)
ct.to_csv(RESULTS / "ambient_cell_types.csv")
pr = g.groupby("pool").rho.median()
print(f"\nambient rho (upper bound) per pool: median {pr.median():.3f}, range {pr.min():.3f}-{pr.max():.3f}")
print(ct.round(3).to_string())
