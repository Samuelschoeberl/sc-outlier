"""Do outlier donors carry variants that AlphaGenome 2 predicts to move the called gene, in the called cell type?

The calls of 04 say *that* a donor's gene is aberrant in one cell type, not *why*. AlphaGenome 2 (Gayoso et al. 2026,
bioRxiv 10.64898/2026.11.11.765857) predicts a variant's effect on expression per cell type from DNA sequence. If
the calls are genetic, the low-frequency variants an outlier donor carries near the called gene should have larger
predicted effects on that gene, in that cell type, than matched variants the donor does not carry, and the
predicted sign of the donor's minor allele should agree with the call's direction.

Calls: the primary set of 17 (BY < 5 %, passes the three checks: not single-cell, not genotype-discordant, rank-
stable; without donors with >= 20 such calls), autosomes, IG / TR genes dropped.
Variants: open OneK1K VCF, biallelic SNVs, R2 >= --min-r2, MAF 1-5 % (the lead-eQTL genotypes are already in the
test's expectation, so common variants are mostly accounted for), gene body +- --flank (as in 05).
  carried: variants where the outlier donor has >= 1 minor allele
  control: up to --n-control per call from the same window and MAF bin, not carried by the donor (seeded)
Scoring: one AlphaGenome 2 call per (variant, cell-type condition), 1-Mb interval centred on the variant, scorer
SC_GENE_EXPRESSION (gene-level log fold change ALT vs REF). Only rows for genes that have a call are kept.
Conditions: Azimuth l2 cell type -> AlphaGenome reference condition (blood, matching CL term), from
results/alphagenome_conditions.csv. --conditions writes a proposal from the API's condition list; check it by hand.

The API needs ALPHA_GENOME_API_KEY or the key in ~/.config/alphagenome/api_key (free for non-commercial use:
alphagenome.google/api). Scores are appended to
data/alphagenome/scores.parquet every --chunk jobs, so an interrupted run resumes where it stopped.

Usage:
  python scripts/18_alphagenome_scores.py --dry-run                 # count jobs, no API calls
  python scripts/18_alphagenome_scores.py --conditions              # write the condition-mapping proposal
  python scripts/18_alphagenome_scores.py --limit 20                # pilot: 20 jobs
  python scripts/18_alphagenome_scores.py                           # all jobs (resumes)
  python scripts/18_alphagenome_scores.py --eqtl                    # sign check on fine-mapped OneK1K eQTLs

--eqtl: calibration set. Fine-mapped OneK1K eQTLs (eQTL Catalogue credible sets, PIP > 0.9, autosomal SNVs), up to
--n-eqtl per cell type, scored in that cell type's condition; beta is the ALT allele's effect, so sign agreement
with AlphaGenome's ALT-vs-REF score shows whether the model and the condition map work on this cohort. Writes
data/alphagenome/eqtl_jobs.parquet, eqtl_scores.parquet.
"""
import argparse
import os
import time

import cyvcf2
import numpy as np
import pandas as pd
from tqdm import tqdm

from sc_outlier.paths import DATA, ONEK1K_VCF, RAW, RESULTS, genotype_id

p = argparse.ArgumentParser()
p.add_argument("--min-r2", type=float, default=0.6)
p.add_argument("--flank", type=int, default=10_000)
p.add_argument("--n-control", type=int, default=2)
p.add_argument("--max-passing", type=int, default=20)
p.add_argument("--seed", type=int, default=0)
p.add_argument("--chunk", type=int, default=50)
p.add_argument("--workers", type=int, default=5)
p.add_argument("--limit", type=int, default=0)
p.add_argument("--dry-run", action="store_true")
p.add_argument("--conditions", action="store_true")
p.add_argument("--eqtl", action="store_true")
p.add_argument("--n-eqtl", type=int, default=30)
args = p.parse_args()
rng = np.random.default_rng(args.seed)
IG_TR = r"^(IG[HKL][VJCD]|TR[ABDG][VJC])"
OUT = DATA / "alphagenome"
OUT.mkdir(exist_ok=True)
JOBS, SCORES = OUT / "jobs.parquet", OUT / "scores.parquet"
if args.eqtl:
    JOBS, SCORES = OUT / "eqtl_jobs.parquet", OUT / "eqtl_scores.parquet"
COND = RESULTS / "alphagenome_conditions.csv"


def client():
    key = os.environ.get("ALPHA_GENOME_API_KEY")
    key_file = os.path.expanduser("~/.config/alphagenome/api_key")  # fallback, chmod 600, outside the repo
    if not key and os.path.exists(key_file):
        key = open(key_file).read().strip()
    if not key:
        raise SystemExit(f"set ALPHA_GENOME_API_KEY or write the key to {key_file} (free key: alphagenome.google/api)")
    from alphagenome.models.v2 import dna_client
    return dna_client.create(key)


# --- condition mapping -----------------------------------------------------------------------------
if args.conditions:
    sc = client().supported_conditions()
    sc.to_csv(OUT / "supported_conditions.csv", index=False)
    blood = sc[sc.condition.astype(str).str.contains("UBERON:0000178")]  # blood
    cts = sorted(pd.read_parquet(DATA / "outliers/outliers.parquet").cell_type.unique())
    cts = [c for c in cts if c != "bulk"]
    pd.DataFrame({"cell_type": cts, "condition": "", "biosample_name": ""}).to_csv(COND, index=False)
    print(blood[["condition", "biosample_name"]].to_string())
    print(f"\n{len(sc):,} conditions in data/alphagenome/supported_conditions.csv, {len(blood)} in blood (above).\n"
          f"Fill in {COND.relative_to(RESULTS.parent)} (one condition per cell type) by hand.")
    raise SystemExit


# --- calls (primary set of 17) ---------------------------------------------------------------------
out = pd.read_parquet(DATA / "outliers/outliers.parquet")
top = pd.read_csv(RESULTS / "top_cell_calls.csv")
calls = out[(out.cell_type != "bulk") & (out.p_by < 0.05)].merge(
    top[["cell_type", "gene", "donor", "single_cell"]], on=["cell_type", "gene", "donor"], how="left")
assert calls.single_cell.notna().all()
calls = calls[~calls.single_cell.astype(bool) & ~calls.genotype_discordant & calls.rank_stable]
n_per_donor = calls.donor.value_counts()
calls = calls[calls.donor.map(n_per_donor) < args.max_passing]
calls = calls[~calls.gene_name.str.match(IG_TR)]
genes = pd.read_parquet(DATA / "pseudobulk/genes.parquet")
meta = pd.read_csv(RAW / "genotypes/gene_counts_Ensembl_105_phenotype_metadata.tsv.gz", sep="\t",
                   index_col="gene_id", dtype={"chromosome": str})
calls["gene_id"] = genes.gene_id.to_numpy()[calls.gene]
calls = calls[calls.gene_id.isin(meta.index)]
calls = calls[meta.chromosome.reindex(calls.gene_id).isin([str(c) for c in range(1, 23)]).to_numpy()]
calls = calls.reset_index(drop=True)
print(f"{len(calls):,} calls ({calls.gene_id.nunique():,} genes, {calls.donor.nunique()} donors, "
      f"{calls.cell_type.nunique()} cell types)")


# --- variants per call -----------------------------------------------------------------------------
def variant_sets():
    vcf = cyvcf2.VCF(str(ONEK1K_VCF), gts012=True)
    donors = sorted(calls.donor.unique())
    vcf.set_samples([genotype_id(d) for d in donors])
    col = {s: j for j, s in enumerate(vcf.samples)}
    rows = []
    for gid, g in tqdm(calls.groupby("gene_id"), desc="gene windows"):
        m = meta.loc[gid]
        vs, minor = [], []
        for v in vcf(f"{m.chromosome}:{max(1, m.gene_start - args.flank)}-{m.gene_end + args.flank}"):
            maf, af = v.INFO.get("MAF"), v.INFO.get("AF")
            if (v.INFO.get("R2") < args.min_r2 or len(v.ALT) != 1 or len(v.REF) != 1 or len(v.ALT[0]) != 1
                    or not 0.01 <= maf < 0.05):
                continue
            gt = np.where(v.gt_types == 3, 0, v.gt_types)  # 0 / 1 / 2 ALT copies (3 = missing)
            vs.append((f"chr{v.CHROM}", v.POS, v.REF, v.ALT[0], maf, af <= 0.5))
            minor.append(gt if af <= 0.5 else 2 - gt)
        if not vs:
            continue
        minor = np.array(minor)
        for c in g.itertuples():
            n_minor = minor[:, col[genotype_id(c.donor)]]
            carried = np.flatnonzero(n_minor > 0)
            other = np.flatnonzero(n_minor == 0)
            ctrl = rng.choice(other, size=min(args.n_control * max(len(carried), 1), len(other)), replace=False)
            for k, kind in [(i, "carried") for i in carried] + [(i, "control") for i in ctrl]:
                chrom, pos, ref, alt, maf, alt_minor = vs[k]
                rows.append(dict(call=c.Index, cell_type=c.cell_type, gene_id=gid, donor=c.donor, direction=c.direction,
                                 kind=kind, chrom=chrom, pos=pos, ref=ref, alt=alt, maf=maf, alt_is_minor=alt_minor,
                                 n_minor=int(n_minor[k])))
    return pd.DataFrame(rows)


def eqtl_set():
    ds = pd.read_csv(RAW / "eqtl/datasets.tsv", sep="\t")
    out_ = []
    for r in ds.itertuples():
        c = pd.read_csv(RAW / f"eqtl/{r.dataset_id}.credible_sets.tsv.gz", sep="\t",
                        usecols=["gene_id", "cs_id", "variant", "pip", "beta"])
        c = c[c.pip > 0.9].drop_duplicates("variant")
        if c.empty:  # small cell types can have no PIP > 0.9 eQTL
            continue
        parts = c.variant.str.split("_", expand=True)
        c = c.assign(chrom=parts[0], pos=parts[1].astype(int), ref=parts[2], alt=parts[3])
        c = c[(c.ref.str.len() == 1) & (c.alt.str.len() == 1) & c.chrom.isin([f"chr{i}" for i in range(1, 23)])]
        ct = r.sample_group.replace("_", " ").replace("NK CD56bright", "NK_CD56bright")
        out_.append(c.sample(min(args.n_eqtl, len(c)), random_state=args.seed).assign(cell_type=ct))
    return pd.concat(out_, ignore_index=True)


if JOBS.exists():
    var = pd.read_parquet(JOBS)
else:
    var = eqtl_set() if args.eqtl else variant_sets()
    var.to_parquet(JOBS)
var["variant"] = var.chrom + ":" + var.pos.astype(str) + ":" + var.ref + ">" + var.alt
jobs = var[["variant", "chrom", "pos", "ref", "alt", "cell_type"]].drop_duplicates(["variant", "cell_type"])
if args.eqtl:
    print(f"{len(var):,} fine-mapped eQTLs in {var.cell_type.nunique()} cell types, {len(jobs):,} jobs")
else:
    per_call = var.groupby(["call", "kind"]).size().unstack(fill_value=0)
    print(f"{len(var):,} (call, variant) rows: carried per call median {per_call.carried.median():.0f} "
          f"(no carried variant: {(per_call.get('carried', 0) == 0).sum()} calls); "
          f"{len(jobs):,} unique (variant, cell type) jobs")
if args.dry_run:
    raise SystemExit

# --- scoring ---------------------------------------------------------------------------------------
cond = pd.read_csv(COND).dropna(subset=["condition"])
cond = cond[cond.condition.astype(str).str.len() > 0].set_index("cell_type").condition
missing = sorted(set(jobs.cell_type) - set(cond.index))
if missing:
    print(f"no condition for {missing}: their jobs are skipped")
jobs = jobs[jobs.cell_type.isin(cond.index)]
done = pd.read_parquet(SCORES, columns=["variant", "cell_type"]).drop_duplicates() if SCORES.exists() else None
if done is not None:
    jobs = jobs.merge(done, how="left", indicator=True).query("_merge == 'left_only'").drop(columns="_merge")
if args.limit:
    jobs = jobs.head(args.limit)
print(f"{len(jobs):,} jobs to score")

from alphagenome.data import genome
from alphagenome.models.v2 import dna_client, variant_scorers

model = client()
scorer = [variant_scorers.RECOMMENDED_VARIANT_SCORERS["SC_GENE_EXPRESSION"]]
keep_genes = {g.split(".")[0] for g in var.gene_id.unique()}
t0 = time.time()
for start in range(0, len(jobs), args.chunk):
    j = jobs.iloc[start:start + args.chunk]
    variants = [genome.Variant(chromosome=r.chrom, position=int(r.pos), reference_bases=r.ref, alternate_bases=r.alt)
                for r in j.itertuples()]
    res = model.score_variants([v.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB) for v in variants],
                               variants, conditions=[cond[c] for c in j.cell_type], variant_scorers=scorer,
                               progress_bar=False, max_workers=args.workers)
    parts = []
    for r, scores in zip(j.itertuples(), res):  # results come back in input order: tag each job's rows directly
        t = variant_scorers.tidy_scores(scores)
        t["gene_id"] = t.gene_id.astype(str).str.split(".").str[0]
        t = t[t.gene_id.isin(keep_genes)].copy()
        t["variant"], t["cell_type"], t["condition_used"] = r.variant, r.cell_type, cond[r.cell_type]
        parts.append(t)
    tidy = pd.concat(parts, ignore_index=True)
    for c in tidy.columns[tidy.dtypes == object]:  # Variant / Interval objects -> strings for parquet
        tidy[c] = tidy[c].astype(str)
    pd.concat([pd.read_parquet(SCORES), tidy] if SCORES.exists() else [tidy]).to_parquet(SCORES)
    n = start + len(j)
    rate = n / (time.time() - t0)
    print(f"{n:,} / {len(jobs):,} jobs, {rate * 60:.0f} / min, ETA {(len(jobs) - n) / rate / 60:.0f} min", flush=True)
