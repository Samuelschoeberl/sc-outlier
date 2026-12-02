"""Read the AlphaGenome 2 scores of 18: does the model explain the calls?

Track: per condition, the scRNA-seq 10x 3' track (OneK1K's chemistry); conditions without one use the mean over
their sc_gene_expression tracks. Score = gene-level log fold change ALT vs REF (SC_GENE_EXPRESSION, DIFF_SUM).

1. Calibration (--eqtl set of 18): fine-mapped OneK1K eQTLs, does the sign of AlphaGenome's ALT score match the
   eQTL beta? Sign accuracy overall and in the top half / quarter by |score|; one-sided binomial test vs 50 %.
2. Carried vs control (main set of 18): per call, the largest |effect| on the called gene among the variants the
   outlier donor carries vs among an equally large random subset of its matched non-carried controls (18 draws
   2 controls per carried variant; the max over more variants would be inflated). Calls with >= 1 of each.
   Paired Wilcoxon (two-sided); share of variants above the median |effect| of the fine-mapped eQTLs (1.).
3. Direction: effect of the donor's minor allele (sign flipped where ALT is the major allele) for the strongest
   carried variant per call, against the call's direction. Sign agreement among calls with |effect| > --thr, by
   direction of the call and for hom vs het carriers; the same for the strongest control (expected 50 %).

Writes results/alphagenome_eqtl_sign.csv, results/alphagenome_calls.csv (one row per call) and
results/alphagenome_summary.csv.
Usage: python scripts/19_alphagenome_analysis.py [--thr 0.05]
"""
import argparse

import numpy as np
import pandas as pd
from scipy import stats

from sc_outlier.paths import DATA, RESULTS

p = argparse.ArgumentParser()
p.add_argument("--thr", type=float, default=0.05)
p.add_argument("--seed", type=int, default=0)
args = p.parse_args()
AG = DATA / "alphagenome"


def gene_scores(path):
    """(variant, cell_type, gene_id) -> score, from the 10x 3' track or the mean over sc_gene_expression tracks."""
    s = pd.read_parquet(path, columns=["variant", "cell_type", "gene_id", "track_name", "Assay title", "raw_score"])
    s["tenx3"] = s["Assay title"].astype(str).str.contains("10X 3", regex=False)
    has = s.groupby(["variant", "cell_type"]).tenx3.transform("any")
    share = s.assign(has=has).groupby(["variant", "cell_type"]).has.first().mean()
    s = s[s.tenx3 | ~has]
    out = s.groupby(["variant", "cell_type", "gene_id"]).raw_score.mean().rename("score").reset_index()
    print(f"  {path.name}: {len(out):,} (variant, cell type, gene) scores, 10x 3' track for {share:.0%} of jobs")
    return out


def sign_acc(agree, absval):
    rows = []
    for name, q in [("all", 0), ("top half |score|", 0.5), ("top quarter |score|", 0.75)]:
        m = absval >= np.quantile(absval, q) if len(absval) else absval
        k, n = int(agree[m].sum()), int(m.sum())
        rows.append(dict(subset=name, n=n, sign_accuracy=k / n if n else np.nan,
                         p_binom=stats.binomtest(k, n, 0.5, alternative="greater").pvalue if n else np.nan))
    return rows


summary = []
eqtl_median = np.nan
rng = np.random.default_rng(args.seed)

# --- 1. calibration on fine-mapped eQTLs -------------------------------------------------------------
if (AG / "eqtl_scores.parquet").exists():
    ej = pd.read_parquet(AG / "eqtl_jobs.parquet")
    ej["variant"] = ej.chrom + ":" + ej.pos.astype(str) + ":" + ej.ref + ">" + ej.alt
    es = gene_scores(AG / "eqtl_scores.parquet")
    e = ej.merge(es, on=["variant", "cell_type", "gene_id"])
    e["agree"] = np.sign(e.score) == np.sign(e.beta)
    cal = pd.DataFrame(sign_acc(e.agree.to_numpy(), e.score.abs().to_numpy()))
    cal.to_csv(RESULTS / "alphagenome_eqtl_sign.csv", index=False)
    print(f"\n1. eQTL sign check ({len(e)} of {len(ej)} eQTLs scored on their gene):\n{cal.round(4).to_string(index=False)}")
    print("   per cell type:", e.groupby("cell_type").agree.agg(["mean", "size"]).round(2).to_dict("index"))
    summary += [dict(analysis="eqtl sign", **r) for r in cal.to_dict("records")]
    eqtl_median = e.score.abs().median()
    print(f"   |score| of fine-mapped eQTLs: quartiles {e.score.abs().quantile([.25, .5, .75]).round(4).tolist()}")
else:
    print("no eqtl_scores.parquet: run 18 with --eqtl for the calibration")

# --- 2. carried vs control ---------------------------------------------------------------------------
var = pd.read_parquet(AG / "jobs.parquet")
var["variant"] = var.chrom + ":" + var.pos.astype(str) + ":" + var.ref + ">" + var.alt
sc = gene_scores(AG / "scores.parquet")
v = var.merge(sc, on=["variant", "cell_type", "gene_id"], how="left")
print(f"\n{v.score.notna().mean():.1%} of (call, variant) rows have a score for the called gene")
v = v[v.score.notna()].copy()
v["minor_effect"] = np.where(v.alt_is_minor, v.score, -v.score)
v["abs"] = v.score.abs()
# equal-size controls: per call, as many controls as carried variants (random subset)
parts = []
for c, g in v.groupby("call"):
    car, con = g[g.kind == "carried"], g[g.kind == "control"]
    parts += [car, con.sample(min(len(car), len(con)), random_state=int(rng.integers(2**31))) if len(car) else con]
ve = pd.concat(parts)
top = (ve.sort_values("abs", ascending=False).drop_duplicates(["call", "kind"])
       .pivot(index="call", columns="kind", values=["abs", "minor_effect", "n_minor"]))
top.columns = [f"{a}_{b}" for a, b in top.columns]
calls = (var.drop_duplicates("call").set_index("call")[["cell_type", "gene_id", "donor", "direction"]]
         .join(top, how="inner"))
calls.to_csv(RESULTS / "alphagenome_calls.csv")
both = calls.dropna(subset=["abs_carried", "abs_control"])
w = stats.wilcoxon(both.abs_carried, both.abs_control)
car_v, con_v = v[v.kind == "carried"]["abs"], v[v.kind == "control"]["abs"]
print(f"\n2. carried vs equal-size control, {len(both)} calls with both: median max |effect| carried "
      f"{both.abs_carried.median():.4f}, control {both.abs_control.median():.4f}; carried > control in "
      f"{(both.abs_carried > both.abs_control).mean():.0%} (Wilcoxon two-sided p = {w.pvalue:.2g})")
print(f"   per variant: carried {len(car_v):,} median {car_v.median():.4f}, control {len(con_v):,} median {con_v.median():.4f}; "
      f"above the eQTL median |score| ({eqtl_median:.4f}): carried {(car_v > eqtl_median).mean():.1%}, "
      f"control {(con_v > eqtl_median).mean():.1%}")
summary.append(dict(analysis="carried vs control", subset=f"{len(both)} calls, equal-size controls", n=len(both),
                    carried_gt_control=(both.abs_carried > both.abs_control).mean(), p_wilcoxon=w.pvalue,
                    share_carried_gt_eqtl_median=(car_v > eqtl_median).mean(),
                    share_control_gt_eqtl_median=(con_v > eqtl_median).mean()))

# --- 3. direction ------------------------------------------------------------------------------------
print(f"\n3. direction (strongest variant per call, |effect| > {args.thr}):")
for kind in ["carried", "control"]:
    d = calls.dropna(subset=[f"abs_{kind}"])
    d = d[d[f"abs_{kind}"] > args.thr]
    agree = np.sign(d[f"minor_effect_{kind}"]) == d.direction
    subsets = [("all", agree.index)]
    subsets += [(f"call {'up' if s > 0 else 'down'}", d.index[d.direction == s]) for s in (1, -1)]
    if kind == "carried":
        subsets += [("het carrier", d.index[d.n_minor_carried == 1]), ("hom carrier", d.index[d.n_minor_carried == 2])]
    for name, ix in subsets:
        k, n = int(agree[ix].sum()), len(ix)
        pv = stats.binomtest(k, n, 0.5, alternative="greater").pvalue if n else np.nan
        print(f"   {kind:8s} {name:12s} n = {n:4d}  agree {k / n if n else np.nan:.0%}  p = {pv:.2g}")
        summary.append(dict(analysis=f"direction, {kind}", subset=name, n=n, sign_accuracy=k / n if n else np.nan,
                            p_binom=pv))
c = v[(v.kind == "carried") & (v["abs"] >= eqtl_median)]
ag = np.sign(c.minor_effect) == c.direction
pv = stats.binomtest(int(ag.sum()), len(c), 0.5).pvalue if len(c) else np.nan
print(f"   carried variants with |effect| >= eQTL median: n = {len(c)} in {c.call.nunique()} calls, "
      f"sign agrees {ag.mean():.0%} (two-sided p = {pv:.2g})")
summary.append(dict(analysis="direction, carried variants >= eQTL median", subset="all", n=len(c),
                    sign_accuracy=ag.mean() if len(c) else np.nan, p_binom=pv))
pd.DataFrame(summary).to_csv(RESULTS / "alphagenome_summary.csv", index=False)
