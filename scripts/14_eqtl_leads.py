"""Lead-eQTL genotypes for every tested (cell type, gene): the covariates of the genotype-aware test (02, 04, 07, 10).

Known eQTLs as in scripts/06_eqtl_adjusted.py: eQTL Catalogue r7 SuSiE credible sets of OneK1K, lead variant =
highest PIP per credible set. Per tested (cell type, gene) of data/outliers/tested.parquet, up to --max-leads
leads: those of that cell type's credible sets by p-value, then those of the other cell types (most cis-eQTLs are
shared, and a rare cell type's own eQTL map has little power; MAIT has 30 tested genes with an own credible set).
Bulk: all cell types by p-value. Genotypes of all 981 donors, read once per variant, as hard calls (0 / 1 / 2 ALT
alleles) and imputed dosages (DS); leads not in the VCF (MAF < 1 % or not imputed) are dropped.

Writes data/genotypes/eqtl_leads.parquet (test, gene, variants) and data/genotypes/eqtl_dosages.npz (variants,
genotypes: variant x donor int8 hard calls, dosages: float32, donors in sorted order as in the pseudobulk).
Usage: python scripts/14_eqtl_leads.py [--max-leads 3]
"""
import argparse
import time

import cyvcf2
import numpy as np
import pandas as pd

from sc_outlier.paths import DATA, ONEK1K_VCF, RAW, genotype_id

p = argparse.ArgumentParser()
p.add_argument("--max-leads", type=int, default=3)
args = p.parse_args()

tested = pd.read_parquet(DATA / "outliers/tested.parquet")
genes = pd.read_parquet(DATA / "pseudobulk/genes.parquet")
donors = np.array(sorted(pd.read_parquet(DATA / "pseudobulk/donors.parquet").donor))
ds = pd.read_csv(RAW / "eqtl/datasets.tsv", sep="\t")
cs = []
for r in ds.itertuples():
    c = pd.read_csv(RAW / f"eqtl/{r.dataset_id}.credible_sets.tsv.gz", sep="\t",
                    usecols=["gene_id", "cs_id", "variant", "pip", "pvalue"])
    cs.append(c.sort_values("pip").drop_duplicates("cs_id", keep="last").assign(sample_group=r.sample_group))
leads = pd.concat(cs, ignore_index=True).sort_values("pvalue")
leads["cell_type"] = leads.sample_group.str.replace("_", " ").replace({"NK CD56bright": "NK_CD56bright"})
by_type = leads.groupby(["cell_type", "gene_id"]).variant.apply(lambda v: list(dict.fromkeys(v))).to_dict()
by_gene = leads.groupby("gene_id").variant.apply(lambda v: list(dict.fromkeys(v))).to_dict()

gid = genes.gene_id.to_numpy()
tested["variants"] = [list(dict.fromkeys(by_type.get((t, gid[g]), []) + by_gene.get(gid[g], [])))[:args.max_leads]
                      for t, g in zip(tested.cell_type, tested.gene)]
tested["own"] = [(t, gid[g]) in by_type for t, g in zip(tested.cell_type, tested.gene)]
need = sorted({v for vs in tested.variants for v in vs})
print(f"{(tested.variants.str.len() > 0).sum():,} of {len(tested):,} tested (cell type, gene) pairs have a credible "
      f"set; {len(need):,} lead variants", flush=True)

vcf = cyvcf2.VCF(str(ONEK1K_VCF), gts012=True)
vcf.set_samples([genotype_id(d) for d in donors])
order = np.argsort([list(map(genotype_id, donors)).index(s) for s in vcf.samples])
geno, dos, t0 = {}, {}, time.time()
for k, v in enumerate(need):
    chrom, pos = v.split("_")[:2]
    for rec in vcf(f"{chrom.removeprefix('chr')}:{pos}-{pos}"):
        if rec.ID == v:
            geno[v] = np.where(rec.gt_types[order] == 3, 0, rec.gt_types[order]).astype(np.int8)
            dos[v] = rec.format("DS")[order, 0].astype(np.float32)
    if k % 2000 == 0:
        print(f"  {k:,} / {len(need):,} variants, {time.time() - t0:.0f} s", flush=True)
print(f"{len(geno):,} of {len(need):,} lead variants in the VCF")

tested["variants"] = [[v for v in vs if v in geno] for vs in tested.variants]
out = tested[tested.variants.str.len() > 0][["cell_type", "gene", "variants"]].rename(columns={"cell_type": "test"})
out.to_parquet(DATA / "genotypes/eqtl_leads.parquet")
names = sorted(geno)
np.savez_compressed(DATA / "genotypes/eqtl_dosages.npz", variants=np.array(names), donors=donors,
                    genotypes=np.stack([geno[v] for v in names]), dosages=np.stack([dos[v] for v in names]))
print(tested[tested.variants.str.len() > 0].assign(n=lambda d: d.variants.str.len()).groupby("cell_type")
      .agg(genes=("gene", "size"), own_cell_type=("own", "sum"), leads_mean=("n", "mean")).round(2).to_string())
