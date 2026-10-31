"""Is the low-frequency variant enrichment of scripts/05 more than known cis-eQTLs?

Known eQTLs: eQTL Catalogue r7 SuSiE credible sets of OneK1K (QTS000038, QTD000606-629, one dataset per Azimuth l2
cell type, same labels as here), in data/raw/eqtl/. Lead variant = highest PIP per credible set.

  A  genes without any credible set in any OneK1K cell type: the scripts/05 statistic on their outliers only.
  B  genes with credible sets: the expectation uses only non-outlier donors with the outlier donor's genotype at
     the gene's lead variants (the --max-leads strongest by p-value, from the outlier's cell type; for bulk, from
     all cell types). Outliers whose stratum has < --min-stratum such donors are dropped.

Same outlier sets, filters, windows (cache of scripts/05) and bootstrap as scripts/05. Writes
results/eqtl_adjusted.csv.
--suffix runs on the calls of 04 with that suffix (e.g. _noeqtl) and writes results/eqtl_adjusted<suffix>.csv.
Usage: python scripts/06_eqtl_adjusted.py [--max-leads 3] [--min-stratum 10] [--suffix _noeqtl]
"""
import argparse

import cyvcf2
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from sc_outlier.paths import DATA, ONEK1K_VCF, RAW, RESULTS, genotype_id

p = argparse.ArgumentParser()
p.add_argument("--max-leads", type=int, default=3)
p.add_argument("--min-stratum", type=int, default=10)
p.add_argument("--max-per-donor", type=int, default=50)
p.add_argument("--boot", type=int, default=1000)
p.add_argument("--seed", type=int, default=0)
p.add_argument("--suffix", default="")
args = p.parse_args()
rng = np.random.default_rng(args.seed)
BIN_NAMES = ["1-5%", "5-10%", "10-25%", "25-50%"]
IG_TR = r"^(IG[HKL][VJCD]|TR[ABDG][VJC])"

out = pd.read_parquet(DATA / f"outliers/outliers{args.suffix}.parquet")
tested = pd.read_parquet(DATA / f"outliers/tested{args.suffix}.parquet")
donors = np.array(sorted(pd.read_parquet(DATA / "pseudobulk/donors.parquet").donor))
d_ix = {d: j for j, d in enumerate(donors)}
genes = pd.read_parquet(DATA / "pseudobulk/genes.parquet")
meta = pd.read_csv(RAW / "genotypes/gene_counts_Ensembl_105_phenotype_metadata.tsv.gz", sep="\t",
                   index_col="gene_id", dtype={"chromosome": str})
z = np.load(DATA / "genotypes/windows_r20.6_flank10000.npz")
gene_ix, counts, hom, has = z["gene_ix"], z["counts"], z["hom"], z["has"]
has &= meta.chromosome.reindex(genes.gene_id.to_numpy()[gene_ix]).isin([str(c) for c in range(1, 23)]).to_numpy()
g_row = {g: k for k, g in enumerate(gene_ix)}

# --- known eQTLs -----------------------------------------------------------------------------------
ds = pd.read_csv(RAW / "eqtl/datasets.tsv", sep="\t")
cs = []
for r in ds.itertuples():
    c = pd.read_csv(RAW / f"eqtl/{r.dataset_id}.credible_sets.tsv.gz", sep="\t",
                    usecols=["gene_id", "cs_id", "variant", "pip", "pvalue"])
    cs.append(c.sort_values("pip").drop_duplicates("cs_id", keep="last").assign(sample_group=r.sample_group))
leads = pd.concat(cs, ignore_index=True)
leads["cell_type"] = leads.sample_group.str.replace("_", " ").replace({"NK CD56bright": "NK_CD56bright"})
gid = genes.gene_id.to_numpy()
eqtl_genes = set(leads.gene_id)
print(f"{len(leads):,} credible sets in {len(eqtl_genes):,} genes over {ds.shape[0]} cell types")


leads = leads.sort_values("pvalue")
by_type = leads.groupby(["cell_type", "gene_id"]).variant.apply(list).to_dict()
by_gene = leads.groupby("gene_id").variant.apply(list).to_dict()


def lead_variants(t, g):
    vs = by_gene.get(gid[g], []) if t == "bulk" else by_type.get((t, gid[g]), [])
    return list(dict.fromkeys(vs))[:args.max_leads]


# --- outlier sets (as scripts/05) ------------------------------------------------------------------
tested_donors = {t: np.array([d_ix[d] for d in pq.read_schema(RESULTS / f"bench{args.suffix}" / f"clean_{t.replace(' ', '_')}.parquet").names
                              if d in d_ix]) for t in tested.cell_type.unique()}
noisy = out.groupby(["cell_type", "donor"]).size()
noisy = set(noisy[noisy > args.max_per_donor].index)
out["d"] = out.donor.map(d_ix)
out["k"] = out.gene.map(g_row)
keep = (~out.gene_name.str.match(IG_TR) & has[out.k]
        & ~pd.Series(list(zip(out.cell_type, out.donor))).isin(noisy).to_numpy())
excluded = out.groupby(["cell_type", "k"]).d.apply(set).to_dict()
out = out[keep].copy()
out["eqtl"] = out.gene.map(lambda g: gid[g] in eqtl_genes)
print(f"{out.eqtl.mean():.0%} of outlier rows are in genes with a known OneK1K eQTL")

# --- lead-variant genotypes ------------------------------------------------------------------------
need = out[out.eqtl & (out.p < 1e-3)][["cell_type", "gene"]].drop_duplicates()
need["leads"] = [lead_variants(t, g) for t, g in zip(need.cell_type, need.gene)]
variants = sorted({v for vs in need.leads for v in vs})
vcf = cyvcf2.VCF(str(ONEK1K_VCF), gts012=True)
vcf.set_samples([genotype_id(d) for d in donors])
to_donor = {genotype_id(d): j for j, d in enumerate(donors)}
order = np.argsort([to_donor[s] for s in vcf.samples])
geno = {}
for v in variants:
    chrom, pos = v.split("_")[:2]
    for rec in vcf(f"{chrom.removeprefix('chr')}:{pos}-{pos}"):
        if rec.ID == v:
            geno[v] = np.where(rec.gt_types[order] == 3, 0, rec.gt_types[order])
print(f"{len(geno):,} of {len(variants):,} lead variants found in the VCF (the rest are below MAF 1 % or not imputed)")
lead_of = {(t, g): [v for v in vs if v in geno] for t, g, vs in zip(need.cell_type, need.gene, need.leads)}


# --- statistic -------------------------------------------------------------------------------------
def pool(t, k):
    ds_ = tested_donors[t]
    return ds_[~np.isin(ds_, list(excluded.get((t, k), set())))]


def ratio(rows, arr, matched):
    obs, exp = [], []
    for t, g, k, d in zip(rows.cell_type, rows.gene, rows.k, rows.d):
        ref = pool(t, k)
        if matched:
            for v in lead_of.get((t, g), []):
                ref = ref[geno[v][ref] == geno[v][d]]
            if len(ref) < args.min_stratum:
                continue
        obs.append(arr[k][:, d])
        exp.append(arr[k][:, ref].mean(axis=1))
    obs, exp = np.array(obs, float), np.array(exp)
    bs = rng.integers(len(obs), size=(args.boot, len(obs)))
    boot = np.stack([obs[i].sum(0) / exp[i].sum(0) for i in bs])
    return len(obs), obs.sum(0) / exp.sum(0), np.quantile(boot, 0.025, axis=0), np.quantile(boot, 0.975, axis=0)


tiers = {"call (BY < 5 %)": out.p_by < 0.05, "p < 1e-5": out.p < 1e-5, "p < 1e-3": out.p < 1e-3}
res = []
for tier, mask in tiers.items():
    for scope in ["cell types", "bulk"]:
        o = out[mask & ((out.cell_type == "bulk") == (scope == "bulk"))]
        if scope == "cell types":
            o = o.sort_values("p").drop_duplicates(["gene", "donor", "direction"])
        for direction, od in [("under", o[o.direction < 0]), ("over", o[o.direction > 0]), ("both", o)]:
            for analysis, rows, matched in [("A: no known eQTL", od[~od.eqtl], False),
                                            ("B: eQTL genes, unmatched", od[od.eqtl], False),
                                            ("B: eQTL genes, genotype-matched", od[od.eqtl], True)]:
                if len(rows) < 20:
                    continue
                for stat, arr in [("minor alleles", counts), ("hom. minor", hom)]:
                    n, r, lo, hi = ratio(rows, arr, matched)
                    for b, name in enumerate(BIN_NAMES):
                        res.append(dict(tier=tier, scope=scope, direction=direction, analysis=analysis, n=n,
                                        stat=stat, maf=name, ratio=r[b], lo=lo[b], hi=hi[b]))
res = pd.DataFrame(res)
res.to_csv(RESULTS / f"eqtl_adjusted{args.suffix}.csv", index=False)
fmt = res.assign(v=res.ratio.map("{:.2f}".format) + " (" + res.lo.map("{:.2f}".format) + "-" + res.hi.map("{:.2f}".format) + ")")
for stat in fmt.stat.unique():
    for scope in ["cell types", "bulk"]:
        print(f"\nobserved / expected, {stat}, {scope}:")
        f = fmt[(fmt.stat == stat) & (fmt.scope == scope)]
        print(f.pivot_table(index=["tier", "direction", "analysis", "n"], columns="maf", values="v",
                            aggfunc="first")[BIN_NAMES].to_string())
