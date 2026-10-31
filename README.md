# sc-outlier

Prototype for a possible Master's thesis (Gagneur lab, TUM: *aberrant expression in rare disease*, thesis 1: single-cell RNA-seq). Companion of `~/projects/lr-outlier` (thesis 2, long reads). Topic note: `~/uni/orga/master thesis/Topic - single-cell aberrant expression.md`.

**Question:** RNA-seq diagnostics call aberrant expression per person on bulk tissue (OUTRIDER, DROP). Blood is accessible, but a gene's aberrant expression may sit in one cell type that makes up a few percent of the sample. How much does bulk miss that a per-cell-type test finds, and how does that depend on the cell type's abundance and depth? I found no published method for per-person aberrant expression from single-cell data.

## At a glance (31 Oct 2026)

- **Bulk misses almost all cell-type-specific outliers.** Of outliers injected into one cell type, an OUTRIDER-like test on that cell type's pseudobulk calls **34 %**, the same test on whole-PBMC pseudobulk **4 %**. Bulk adds nothing the cell-type tests miss (0.1 %).
- **Global effects reverse it.** With the same fold change in every cell type (a cis-acting germline variant), bulk calls **94 %** of up- and **88 %** of down-regulations, the cell-type tests (pooled per donor) 90 % and 68 %. Effects confined to one lineage sit in between and follow the lineage's share of UMIs. The two are complementary: a diagnostic would run both.
- **Down-regulation is invisible in bulk** (≤ 0.2 % recall in every cell type, 6–18 % in the cell type). A 4.8-fold up-regulation in one cell type is a 1.13-fold change in bulk.
- **Bulk only works for abundant cell types:** recall of up-regulations 33 % when the cell type is > 20 % of the donor's UMIs, 0.1 % below 1 %.
- **Real positive control, unplanned:** donors with the most calls in B-cell tests have 47–83 % B cells (median 9 %) and extreme **κ/λ light-chain restriction** (7 of 8 donors with > 40 % B cells): clonal B-cell expansions *(gen.: probably monoclonal B-cell lymphocytosis / CLL-like, common in this elderly cohort)*. The cell-type tests flag them.
- **Y-gene calls in women are an artifact, not loss of Y:** ambient RNA from the pool's male donors plus a floor on the test's expected count. The same floor drives 3–25 % of real-data calls per cell type (not fixed yet).
- **Open genotypes contain no rare variants:** OneK1K's imputed VCF starts at MAF 1 %, so the GTEx-style "outliers are enriched for rare variants" check is limited to low-frequency variants.

## Data

**OneK1K** (Yazar 2022, *Science*): 1,248,980 PBMCs, 981 donors (elderly, European ancestry), 10x 3′ v2, 75 sequencing pools. Open: raw UMI counts on CELLxGENE (4.4 GB h5ad, Azimuth l2 cell-type labels), imputed genotypes on Zenodo 7619796 (CC-BY 4.0). Donor IDs in the h5ad (`691_692`) differ from the VCF's (`OneK1K_1`): donor `A_B` is VCF sample `OneK1K_B` (see Donor mapping).

**Pseudobulk** (`01_pseudobulk.py`): raw UMIs summed per donor × cell type, doublets dropped: 22,721 groups. Depth differs ~50× between cell types:

| cell type | donors | median cells / donor | median UMIs / donor |
|---|---|---|---|
| CD4 TCM | 981 | 276 | 958 k |
| NK | 981 | 144 | 341 k |
| CD14 Mono | 959 | 21 | 85 k |
| MAIT | 900 | 6 | 20 k |
| cDC2 | 869 | 4 | 38 k |
| pDC | 639 | 2 | 11 k |

## Benchmark 1: cell-type test vs bulk (30 Oct 2026)

`02_bulk_vs_celltype.py`. 17 cell types (≥ 500 donors with ≥ 5 cells), genes with ≥ 10 UMIs in ≥ 25 % of donors (366 genes for NK_CD56bright to 6,793 for CD4 TCM; bulk 11,142). 400 outliers injected per cell type (6,800 in total) at z ±{2, 3, 4} of the gene's log2 expression in that cell type, as in lr-outlier and the OUTRIDER paper; the donor's bulk count changes by the same UMIs. Test: NB with rank-q SVD expectation (Gavish-Donoho, q = 30–90) and leave-one-out dispersion, calls BY per donor < 5 %.

| cell type (sorted by share) | median share of donor UMIs | recall, cell-type test | recall, bulk | down: cell type | down: bulk |
|---|---|---|---|---|---|
| CD4 TCM | 0.250 | 0.31 | 0.08 | 0.07 | 0.00 |
| CD4 Naive | 0.211 | 0.40 | 0.12 | 0.14 | 0.00 |
| NK | 0.084 | 0.31 | 0.07 | 0.06 | 0.00 |
| CD14 Mono | 0.022 | 0.44 | 0.09 | 0.18 | 0.01 |
| MAIT | 0.008 | 0.31 | 0.00 | 0.09 | 0.00 |
| NK_CD56bright | 0.006 | 0.28 | 0.00 | 0.08 | 0.00 |

Full table: `results/bulk_vs_celltype.csv`. By injected level (all cell types):

| z | fold change in cell type | fold change in bulk | recall, cell-type test | recall, bulk |
|---|---|---|---|---|
| +4 | 4.8 | 1.13 | **0.87** | 0.16 |
| +3 | 3.2 | 1.06 | 0.64 | 0.05 |
| +2 | 2.1 | 1.03 | 0.21 | 0.01 |
| −2 | 0.44 | 0.99 | 0.03 | 0.00 |
| −3 | 0.33 | 0.98 | 0.09 | 0.00 |
| −4 | 0.21 | 0.98 | 0.19 | 0.00 |

Up-regulations by the cell type's share of the donor's UMIs:

| share | n | recall, cell-type test | recall, bulk | fold change in bulk |
|---|---|---|---|---|
| ≤ 1 % | 770 | 0.33 | 0.001 | 1.02 |
| 1–3 % | 1,249 | 0.58 | 0.01 | 1.04 |
| 3–10 % | 829 | 0.71 | 0.09 | 1.14 |
| 10–20 % | 308 | 0.67 | 0.21 | 1.30 |
| > 20 % | 300 | 0.73 | 0.33 | 1.56 |

- The injections are cell-type-specific by construction, so bulk dilution is expected; the benchmark quantifies it. A variant acting in all cell types is easier for bulk (benchmark 2).
- **Down-regulation is hard for every test** at pseudobulk depth: a 5-fold drop is called in 19 % of cases in the cell type. In the rare cell types few genes pass the filter, so most of the transcriptome is not tested there.
- **Calibration on clean data** (`results/clean_calls.csv`): 0.05–0.5 calls per donor per cell type (mean), 1.3 in bulk; 1.7–5.4× too many p < 1e-4, like lr-outlier's NB. The B-cell tests have the largest excess, driven by the clonal donors below.

### Clonal B-cell donors

Donors with the most clean-data calls in B-cell tests (B memory: 121 calls in one donor; bulk: 101):

| donor | B-cell share of PBMCs | log2 κ / λ in B cells |
|---|---|---|
| 226_227 | 0.76 | 5.26 |
| 793_794 | 0.83 | −6.04 |
| 702_703 | 0.63 | 2.87 |
| 433_434 | 0.47 | 4.23 |
| 781_782 | 0.46 | −1.86 |
| population | median 0.09 | median 0.42 (1st–99th pct −1.26 to 2.74) |

7 of the 8 donors with > 40 % B cells have |robust z| > 4 for κ / λ. These are real aberrant samples, not noise: an expanded clone uses one light chain. For rare-disease use they are both a positive control (the method finds a real per-person abnormality) and a confounder (one clone dominates a donor's B-cell pseudobulk and its call list). DROP's answer for bulk is to flag such samples.

## Benchmark 2: lineage and global outliers (31 Oct 2026)

`07_global_outliers.py`. Same cell types, gene filter and tests as benchmark 1. 3,600 injections: a seed (tested cell type, gene, donor) whose count is multiplied by f ∈ {0.2, 0.33, 0.5, 2, 3, 5} in the seed cell type only (*one*), in every cell type of its lineage (T, NK / ILC, B, myeloid; *lineage*), or in every cell type of the donor (*all*), tested or not; bulk changes by the sum. The fold change acts on the donor's own counts so that it is the same in every cell type (benchmark 1 used each cell type's z-scores). *Pooled*: called in any cell-type test, with one BY family per donor over all 17 tests (`methods.calls_by_pooled`). On clean data it gives 1.8 calls per donor (mean) against 3.1 for separate BY per test, and costs 0–4 points of recall.

| scope | cell-type tests changed (median) | direction | seed cell type | any cell type, pooled | bulk |
|---|---|---|---|---|---|
| one | 1 | up | 0.57 | 0.55 | 0.07 |
| | | down | 0.16 | 0.13 | 0.005 |
| lineage | 3 | up | 0.56 | 0.81 | 0.60 |
| | | down | 0.15 | 0.46 | 0.35 |
| all | 12 | up | 0.53 | 0.90 | **0.94** |
| | | down | 0.17 | 0.68 | **0.88** |

By fold change, pooled / bulk:

| f | 0.2 | 0.33 | 0.5 | 2 | 3 | 5 |
|---|---|---|---|---|---|---|
| one | 0.20 / 0.01 | 0.11 / 0.00 | 0.09 / 0.00 | 0.23 / 0.01 | 0.58 / 0.05 | 0.80 / 0.16 |
| lineage | 0.63 / 0.46 | 0.47 / 0.38 | 0.27 / 0.19 | 0.60 / 0.41 | 0.86 / 0.61 | 0.96 / 0.75 |
| all | 0.81 / 0.95 | 0.70 / 0.90 | 0.49 / 0.77 | 0.80 / 0.86 | 0.93 / 0.98 | 0.99 / 0.99 |

- **Bulk wins for global down-regulation** (0.88 vs 0.68): summing all cell types gives more depth than any one of them, and the seed cell type alone calls 0.17. For up-regulation the two are close.
- **Bulk follows the affected share of UMIs.** Up-regulations in the T lineage (71 % of a donor's UMIs) are called by bulk as often as by the cell-type tests (0.87 vs 0.90); in the B, NK or myeloid lineage (9–11 %) bulk calls 19–28 %, the cell-type tests 63–80 %.
- **Complementary:** bulk calls 12 % of the global outliers the pooled cell-type tests miss; the cell-type tests call 30 % (one) and 19 % (lineage) that bulk misses.
- **The gene filter limits the cell-type tests:** for global outliers in genes tested in ≤ 3 cell types, pooled recall is 0.06 (down) / 0.50 (up) against bulk's 0.27 / 0.69 (next step 2).

Full table: `results/global_vs_celltype.csv`; calibration: `results/global_clean_calls.csv`.

## Genotype check

`00_genotype_check.py` samples 30 byte ranges of the 12.7 GB bgzipped VCF without downloading it: 38,508 records, minimum MAF 0.0100, minimum R² 0.40; 30 % of records at MAF 1–5 %. Rare-variant enrichment (MAF < 1 %, the GTEx outlier papers' standard) is not possible with the open genotypes; TenK10K (WGS, 1,925 donors) is controlled access.

## Donor mapping

`03_donor_mapping.py` matches each donor's CD4 Naive pseudobulk (log-CPM, 6,090 genes) to the eQTL Catalogue's OneK1K CD4 Naive phenotype matrix (Zenodo 7619796, keyed `ind_N` = VCF `OneK1K_N`) by a one-to-one assignment on Pearson r. For all 974 donors with ≥ 20 CD4 Naive cells, the match is the **second** part of the ID (`691_692` → `OneK1K_692`; the first part agrees for only 14 %), with sex agreeing for all of them (median r 0.53 vs 0.25 for the runner-up). All 981 mapped IDs are among the VCF's 1,098 samples. A plain argmax per donor gets 91 %: the rest pile onto one near-average sample. The rule is `paths.genotype_id`.

## Genotypes: outliers carry low-frequency variants near their gene

`04_outlier_table.py` re-runs the real-data NB tests of benchmark 1 with direction (identical p-values): 4,336 calls (BY < 5 %) in 3,116 (gene, donor) pairs, 25 % under-expression. `05_genotype_enrichment.py` counts each donor's minor alleles per MAF bin within gene body ± 10 kb (imputation R² ≥ 0.6, autosomal genes; IG / TR genes and 31 (cell type, donor) pairs with > 50 outliers dropped) and compares outlier donors with the same gene's non-outlier donors (observed / expected, 95 % bootstrap CI). With MAF ≥ 1 %, every donor carries some 1–5 % variant near most genes, so a GTEx-style carrier yes / no would saturate.

| Calls (BY < 5 %), cell types pooled | n | MAF 1–5 % | 5–10 % | 10–25 % | 25–50 % |
|---|---|---|---|---|---|
| minor alleles, all | 1,143 | **1.45** (1.18–1.75) | 1.15 (0.97–1.35) | 1.21 (1.12–1.29) | 0.98 (0.94–1.02) |
| minor alleles, under-expression | 220 | **1.97** (1.19–2.96) | 1.14 (0.83–1.52) | 1.53 (1.09–2.02) | 1.09 (0.93–1.28) |
| homozygous minor, all | 1,143 | **5.2** (1.6–10.8) | 2.7 (1.3–5.0) | 2.0 (1.6–2.5) | 1.27 (1.12–1.42) |
| homozygous minor, under-expression | 220 | **23** (3.6–56) | 4.0 (1.8–7.0) | 4.1 (2.5–5.9) | 1.8 (1.3–2.4) |
| control: another gene's window | 1,143 | 0.92 (0.80–1.06) | 1.00 (0.87–1.13) | 1.07 (0.99–1.14) | 1.00 (0.96–1.04) |

The enrichment rises as allele frequency falls, is strongest for under-expression and for homozygous carriers, holds for bulk calls and at looser cut-offs (p < 1e-3: 12,532 bulk outliers, minor alleles 1–5 % 1.34, homozygous 4.4), and vanishes when outliers are paired with another gene. The pattern matches GTEx's rare-variant result one frequency band up. Full table: `results/genotype_enrichment.csv`.

**Known eQTLs explain most of it.** `06_eqtl_adjusted.py` uses the eQTL Catalogue's SuSiE credible sets for OneK1K (r7, 24 cell types, 17,500 credible sets in 5,113 genes; 47 % of outlier rows are in these genes) in two ways: (A) outliers in genes without any known eQTL, (B) for eQTL genes, the expectation from non-outlier donors with the same genotype at the gene's (up to 3) lead variants. Calls, cell types pooled:

| | n | MAF 1–5 % | 10–25 % | homozygous 1–5 % |
|---|---|---|---|---|
| eQTL genes, unmatched | 673 | 1.76 (1.32–2.19) | 1.22 (1.11–1.34) | 7.4 (1.7–15.6) |
| eQTL genes, genotype-matched | 633 | 1.25 (0.99–1.53) | 1.11 (1.02–1.22) | 0.33 (0.10–0.64) |
| genes without known eQTL | 470 | 0.98 (0.78–1.28) | 1.17 (1.05–1.33) | 1.7 (0.05–5.2) |
| under-expression, eQTL genes, unmatched → matched | 128 → 105 | 2.54 → 1.27 | 1.53 → 1.34 | 35 → 0.76 |

The 1–5 % and homozygous signals are carriers of known low-frequency eQTLs, not evidence for rare causal variants. What survives is small: ~1.1–1.2 in the 10–25 % bin in both analyses (secondary or unmapped eQTLs are the simplest explanation), and 1.23 (1.13–1.33) at 1–5 % for bulk outliers (p < 1e-3) in genes without a known cell-type eQTL. Matching on lead genotypes can over-correct (homozygous 1–5 % falls below 1). Two consequences: the GTEx-style rare-variant validation needs WGS (TenK10K, controlled access), and an outlier test should know the donor's eQTL genotypes, or homozygous carriers of strong eQTLs get called (a thesis angle). Full table: `results/eqtl_adjusted.csv`.

**Y genes in women: ambient RNA and a floor on the expectation, not loss of Y.** The most recurrent calls are Y genes (BY < 5 %: RPS4Y1 63 donors, DDX3Y 57, USP9Y 53, EIF1AY 36, UTY 20), and 242 of the 243 calls are over-expression in donors labelled female. The labels are right (XIST median 177 CPM in women, 15 in men; Y genes 897 CPM in men). Women carry ~43 CPM of Y transcripts, rising with their pool's share of men (Spearman 0.62): ambient RNA or doublets from the male donors of the same 10x lane. The calls come from the model on top of that. In CD8 TEM every Y-gene call is a woman with 2–4 UMIs whose expectation sits at the 1e-3 floor of `nb_expression` (SVD fit at or below the +1 pseudocount), giving p 1e-6 to 1e-13. The called women have *less* Y than the rest (26 vs 43 CPM; pools with few men), which the SVD fits as zero. The same floor carries 25 % of real-data calls in CD8 TEM, 22 % in CD14 Mono, 7 % in CD4 TCM and 3 % in B memory, also in genes where some donors have almost no expression (HLA-DQA1, TMEM176A / B: strong eQTLs). Not fixed yet: it inflates benchmark 1's clean-data calibration and may feed part of the homozygous-eQTL signal of 05–06 (X and Y genes are already left out there; male X genotypes read as homozygous). Ambient RNA per pool is a confounder of its own for per-donor calls.

## Next steps

1. **Expectation floor:** replace the 1e-3 floor in `nb_expression` (e.g. keep the SVD fit on the count scale without subtracting the pseudocount below the gene's ambient level), re-run 02 and 04–07, and see how many calls and how much of the eQTL signal remain. Ambient RNA per pool: pool as a covariate, or SoupX / CellBender before pseudobulk.
2. **Low counts:** a gene filter per cell type drops most genes in rare cell types. Test genes at lower expression, and share information across cell types (one autoencoder over all cell types, thesis angle B).
3. **Aberrant donors:** flag clonal / composition outliers before gene-level calls; a composition test (thesis angle E).
4. **Genotypes:** the enrichment is mostly known eQTLs (above). Next: genotype-aware expectation in the NB test (known lead-eQTL dosages as covariates) and how many calls it removes; ask about TenK10K WGS access for rare variants.
5. **Reference size:** subsample donors (20, 50, 100, 981) to see how large a reference a clinic needs; OUTRIDER itself on a few cell types as a check of the NB-SVD stand-in.

## Setup

Intel Mac, CPU only, 16 GB RAM. Python 3.11.

```bash
python3.11 -m venv .venv && .venv/bin/pip install -r requirements.in && .venv/bin/pip install -e .
mkdir -p data/raw/onek1k
curl -L -o data/raw/onek1k/onek1k_cellxgene.h5ad https://datasets.cellxgene.cziscience.com/81d84489-bff9-4fb6-b0ee-78348126eada.h5ad
# sha256 8aacc5bf8d0e4e155ced3910c938e50c68c55cdb7ddea177cf7f91d1bf10bd96
```

## Pipeline

| Script | What | Output |
|---|---|---|
| `00_genotype_check.py` | allele-frequency range of the open genotypes, from sampled byte ranges | `results/genotype_check.log` |
| `01_pseudobulk.py` | donor × cell-type pseudobulk, streamed in chunks of 50k cells, ~2.5 min | `data/pseudobulk/` |
| `02_bulk_vs_celltype.py` | benchmark 1: injected cell-type outliers, cell-type test vs bulk, clean-data calls, ~12 min | `results/bulk_vs_celltype.csv`, `clean_calls.csv`, `bench/` |
| `03_donor_mapping.py` | CELLxGENE donor ID → VCF sample ID, by CD4 Naive expression matching; needs the eQTL Catalogue CD4 Naive files from Zenodo 7619796 in `data/raw/genotypes/` | `results/donor_mapping.log`, `data/genotypes/donor_map.parquet` |
| `04_outlier_table.py` | real-data outliers (p < 1e-3) with direction per cell type and bulk, ~3 min | `data/outliers/outliers.parquet`, `tested.parquet` |
| `05_genotype_enrichment.py` | minor alleles near outlier genes vs non-outlier donors, by MAF bin; first run reads 9,326 gene windows from the 12.7 GB VCF (~13 min, cached) | `results/genotype_enrichment.csv`, `results/logs/05_genotype_enrichment.log` |
| `06_eqtl_adjusted.py` | the 05 statistic in genes without known OneK1K eQTLs, and matched on lead-eQTL genotypes; needs the eQTL Catalogue r7 credible sets QTD000606–629 in `data/raw/eqtl/`, ~5 min | `results/eqtl_adjusted.csv`, `results/logs/06_eqtl_adjusted.log` |
| `07_global_outliers.py` | benchmark 2: one-cell-type, lineage and global injections (fold changes), cell-type tests pooled per donor vs bulk; needs `results/bench/` from 02, ~5 min | `results/global_vs_celltype.csv`, `global_clean_calls.csv`, `bench_global/`, `results/logs/07_global_outliers.log` |

Methods (`src/sc_outlier/methods.py`) are adapted from lr-outlier: NB with SVD expectation and leave-one-out dispersion, BY calls per donor; pooled BY across cell-type tests per donor.
