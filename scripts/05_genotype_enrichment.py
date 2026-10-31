"""Are expression outliers enriched for low-frequency variants near the gene (GTEx's rare-variant check, MAF >= 1 %)?

Variants: the open OneK1K VCF (imputed, MAF >= 1 %, GRCh38), R2 >= --min-r2, within gene body +- 10 kb (Ensembl
105 coordinates from the eQTL Catalogue phenotype metadata). The cache covers chrX too; the test uses autosomes. Per gene and MAF bin, each donor's number
of minor alleles and of homozygous-minor genotypes; cached in data/genotypes/windows.npz.

With MAF >= 1 % nearly every donor carries some 1-5 % variant near every gene, so a carrier yes / no saturates.
The statistic is observed / expected minor alleles: an outlier donor's count in the gene's window over the mean of
the non-outlier donors (tested in the same cell type, p >= 1e-3) for that gene, summed over outliers. 95 % CIs
bootstrap the outliers. Control: each outlier paired with another tested gene's window (should give 1).

Outliers (data/outliers/outliers.parquet): tiers BY < 5 % (calls), p < 1e-5, p < 1e-3; cell types pooled (one row
per gene, donor and direction, its smallest p) or bulk. Dropped: IG / TR genes (somatic rearrangement) and
(cell type, donor) pairs with > --max-per-donor outliers at p < 1e-3 (clones, global outliers).

Writes results/genotype_enrichment.csv.
--suffix runs on the calls of 04 with that suffix (e.g. _noeqtl) and writes results/genotype_enrichment<suffix>.csv.
Usage: python scripts/05_genotype_enrichment.py [--min-r2 0.6] [--max-per-donor 50] [--suffix _noeqtl]
"""
import argparse
import time

import cyvcf2
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from sc_outlier.paths import DATA, ONEK1K_VCF, RAW, RESULTS, genotype_id

p = argparse.ArgumentParser()
p.add_argument("--min-r2", type=float, default=0.6)
p.add_argument("--max-per-donor", type=int, default=50)
p.add_argument("--flank", type=int, default=10_000)
p.add_argument("--boot", type=int, default=1000)
p.add_argument("--seed", type=int, default=0)
p.add_argument("--suffix", default="")
args = p.parse_args()
rng = np.random.default_rng(args.seed)
BINS = [0.01, 0.05, 0.10, 0.25, 0.5]
BIN_NAMES = ["1-5%", "5-10%", "10-25%", "25-50%"]
CACHE = DATA / "genotypes" / f"windows_r2{args.min_r2}_flank{args.flank}.npz"
IG_TR = r"^(IG[HKL][VJCD]|TR[ABDG][VJC])"

out = pd.read_parquet(DATA / f"outliers/outliers{args.suffix}.parquet")
tested = pd.read_parquet(DATA / f"outliers/tested{args.suffix}.parquet")
donors = np.array(sorted(pd.read_parquet(DATA / "pseudobulk/donors.parquet").donor))
d_ix = {d: j for j, d in enumerate(donors)}
genes = pd.read_parquet(DATA / "pseudobulk/genes.parquet")
meta = pd.read_csv(RAW / "genotypes/gene_counts_Ensembl_105_phenotype_metadata.tsv.gz", sep="\t",
                   index_col="gene_id", dtype={"chromosome": str})


# --- genotypes per gene window ---------------------------------------------------------------------
def load_windows(gene_ix):
    vcf = cyvcf2.VCF(str(ONEK1K_VCF), gts012=True)
    vcf.set_samples([genotype_id(d) for d in donors])
    to_donor = {genotype_id(d): j for j, d in enumerate(donors)}
    order = np.argsort([to_donor[s] for s in vcf.samples])  # VCF column order -> donor order
    contigs = set(vcf.seqnames)
    counts = np.zeros((len(gene_ix), len(BIN_NAMES), len(donors)), np.int16)
    hom = np.zeros_like(counts, dtype=np.uint8)
    n_var = np.zeros((len(gene_ix), len(BIN_NAMES)), np.int32)
    has = np.zeros(len(gene_ix), bool)
    t0 = time.time()
    for k, g in enumerate(gene_ix):
        gid = genes.gene_id.iloc[g]
        if gid not in meta.index or meta.chromosome[gid] not in contigs:
            continue
        m = meta.loc[gid]
        has[k] = True
        for v in vcf(f"{m.chromosome}:{max(1, m.gene_start - args.flank)}-{m.gene_end + args.flank}"):
            maf, af = v.INFO.get("MAF"), v.INFO.get("AF")
            if v.INFO.get("R2") < args.min_r2 or len(v.ALT) != 1:
                continue
            b = np.searchsorted(BINS, maf, side="right") - 1
            if not 0 <= b < len(BIN_NAMES):
                continue
            alt = v.gt_types[order]
            alt = np.where(alt == 3, 0, alt)
            minor = alt if af <= 0.5 else 2 - alt
            counts[k, b] += minor
            hom[k, b] += minor == 2
            n_var[k, b] += 1
        if k % 1000 == 0:
            print(f"  {k:,} / {len(gene_ix):,} genes, {time.time() - t0:.0f} s", flush=True)
    return counts, hom, n_var, has


gene_ix = np.sort(out.gene.unique())
KEYS = ["counts", "hom", "n_var", "has"]
if CACHE.exists():  # the cache keeps every gene read so far; read only the outlier genes it lacks
    z = dict(np.load(CACHE))
    new = np.setdiff1d(gene_ix, z["gene_ix"])
    if len(new):
        print(f"reading {len(new):,} gene windows not in the cache", flush=True)
        both = np.concatenate([z["gene_ix"], new])
        order = np.argsort(both)
        z = dict(gene_ix=both[order], **{k: np.concatenate([z[k], a])[order] for k, a in zip(KEYS, load_windows(new))})
        np.savez_compressed(CACHE, **z)
else:
    z = dict(gene_ix=gene_ix, **dict(zip(KEYS, load_windows(gene_ix))))
    np.savez_compressed(CACHE, **z)
rows = np.searchsorted(z["gene_ix"], gene_ix)  # back to the outlier genes (the shuffle control draws from them)
counts, hom, n_var, has = (z[k][rows] for k in KEYS)
g_row = {g: k for k, g in enumerate(gene_ix)}
# chrX is in the VCF, but male hemizygous genotypes read as homozygous and X / Y outliers track sex (XIST, Y genes)
has &= meta.chromosome.reindex(genes.gene_id.to_numpy()[gene_ix]).isin([str(c) for c in range(1, 23)]).to_numpy()
print(f"{has.sum():,} of {len(gene_ix):,} outlier genes with an autosomal window; median variants per window "
      + ", ".join(f"{n} {int(np.median(n_var[has, b]))}" for b, n in enumerate(BIN_NAMES)))

# --- outlier sets ----------------------------------------------------------------------------------
tested_donors = {t: np.array([d_ix[d] for d in pq.read_schema(RESULTS / f"bench{args.suffix}" / f"clean_{t.replace(' ', '_')}.parquet").names
                              if d in d_ix]) for t in tested.cell_type.unique()}
noisy = out.groupby(["cell_type", "donor"]).size()
noisy = set(noisy[noisy > args.max_per_donor].index)
out["d"] = out.donor.map(d_ix)
out["k"] = out.gene.map(g_row)
keep = (~out.gene_name.str.match(IG_TR) & has[out.k]
        & ~pd.Series(list(zip(out.cell_type, out.donor))).isin(noisy).to_numpy())
print(f"dropped {(~has[out.k]).sum():,} rows without autosomal window, {out.gene_name.str.match(IG_TR).sum():,} IG / TR, "
      f"{len(noisy)} noisy (cell type, donor) pairs")
excluded = out.groupby(["cell_type", "k"]).d.apply(set).to_dict()  # all p < 1e-3 donors are not "normal"
out = out[keep]


def expected(arr, t, k):
    """Mean count over the non-outlier donors tested in cell type t for window k."""
    ds = tested_donors[t]
    ex = excluded.get((t, k), set())
    return arr[k][:, ds[~np.isin(ds, list(ex))]].mean(axis=1)


def ratio(rows, arr, shuffle=False):
    ks = rows.k.to_numpy()
    if shuffle:
        ks = rng.choice(np.flatnonzero(has), size=len(ks))
    obs = np.stack([arr[k][:, d] for k, d in zip(ks, rows.d)]).astype(float)
    exp = np.stack([expected(arr, t, k) for t, k in zip(rows.cell_type, ks)])
    r = obs.sum(0) / exp.sum(0)
    bs = rng.integers(len(obs), size=(args.boot, len(obs)))
    boot = np.stack([obs[i].sum(0) / exp[i].sum(0) for i in bs])
    return r, np.quantile(boot, 0.025, axis=0), np.quantile(boot, 0.975, axis=0)


tiers = {"call (BY < 5 %)": out.p_by < 0.05, "p < 1e-5": out.p < 1e-5, "p < 1e-3": out.p < 1e-3}
res = []
for tier, mask in tiers.items():
    for scope in ["cell types", "bulk"]:
        o = out[mask & ((out.cell_type == "bulk") == (scope == "bulk"))]
        if scope == "cell types":
            o = o.sort_values("p").drop_duplicates(["gene", "donor", "direction"])
        for direction, od in [("under", o[o.direction < 0]), ("over", o[o.direction > 0]), ("both", o)]:
            if len(od) < 20:
                continue
            for stat, arr, shuffle in [("minor alleles", counts, False), ("hom. minor", hom, False),
                                       ("minor alleles, other gene", counts, True)]:
                r, lo, hi = ratio(od, arr, shuffle)
                for b, name in enumerate(BIN_NAMES):
                    res.append(dict(tier=tier, scope=scope, direction=direction, n=len(od), stat=stat, maf=name,
                                    ratio=r[b], lo=lo[b], hi=hi[b]))
res = pd.DataFrame(res)
res.to_csv(RESULTS / f"genotype_enrichment{args.suffix}.csv", index=False)
fmt = res.assign(v=res.ratio.map("{:.2f}".format) + " (" + res.lo.map("{:.2f}".format) + "-" + res.hi.map("{:.2f}".format) + ")")
for stat in fmt.stat.unique():
    print(f"\nobserved / expected, {stat}:")
    print(fmt[fmt.stat == stat].pivot_table(index=["tier", "scope", "direction", "n"], columns="maf", values="v",
                                             aggfunc="first")[BIN_NAMES].to_string())
