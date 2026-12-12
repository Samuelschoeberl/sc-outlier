# sc-outlier

Independent prototype, not affiliated with any lab. It explores a Master's thesis topic posted by the Gagneur lab at TUM (*aberrant expression in rare disease*, thesis 1: single-cell RNA-seq), using open data only. A companion prototype for thesis 2 (long-read RNA-seq) is not public.

**Question:** RNA-seq diagnostics call aberrant expression per person on bulk tissue (OUTRIDER, DROP). Blood is accessible, but a gene's aberrant expression may sit in one cell type that makes up a few percent of the sample. How much does bulk miss that a per-cell-type test finds, and how does that depend on the cell type's abundance and depth? I found no published method for per-person aberrant expression from single-cell data.

## At a glance (31 Oct – 6 Dec 2026)

- **Bulk misses almost all cell-type-specific outliers.** Of outliers injected into one cell type, an OUTRIDER-like test on that cell type's pseudobulk calls **38 %** (95 % CI 36–39 %), the same test on whole-PBMC pseudobulk **4 %** (3–4 %). Bulk calls 3 of the 6,800 injections that the cell-type test misses.
- **Global effects reverse it.** With the same fold change in every cell type (a cis-acting germline variant), bulk calls **96 %** of up- and **89 %** of down-regulations, the cell-type tests (pooled per donor) 92 % and 68 % (bulk ahead by 4 points, CI 2–6, and 21 points, CI 17–24). Effects confined to one lineage sit in between and follow the lineage's share of UMIs. The two are complementary: a diagnostic would run both.
- **Bulk calls almost no down-regulation confined to one cell type:** 3 of 3,344 (0.1 %; at most 1.1 % in any cell type, none in 15 of 17), the cell-type test 7–19 %. A 4.8-fold up-regulation in one cell type is a 1.13-fold change in bulk.
- **Bulk only works for abundant cell types:** recall of up-regulations 33 % when the cell type is > 20 % of the donor's UMIs, 0.1 % below 1 %.
- **Real positive control, unplanned:** donors with the most calls in B-cell tests have 47–83 % B cells (median 9 %) and extreme **κ/λ light-chain restriction** (7 of 8 donors with > 40 % B cells): clonal B-cell expansions *(gen.: probably monoclonal B-cell lymphocytosis / CLL-like, common in this elderly cohort)*. The cell-type tests flag them.
- **Y-gene calls in women were an artifact, not loss of Y:** ambient RNA from the pool's male donors plus a too-low floor on the test's expected count. Fixed: it removed 10 % of real-data calls (Y genes, XIST in men, HLA genes) and almost no injected outliers (0.3 points of down-regulation recall at z = −4).
- **No detectable link between foreign RNA and calls; single cells do make calls.** Ambient RNA is at most ~7 % in the median pool (upper bound; 4–16 % across pools); 7 women carry 10–31 % male cells, and a woman's male-cell share shows no detectable correlation with her calls (Spearman −0.02, CI −0.10 to 0.06). With genotypes in the expectation the two most contaminated women do get calls (25 and 7). Single cells matter more: 7 % of cell-type calls rest on one cell (a plasma cell labelled T cell, a monocyte doublet, a cycling cell) and vanish without it. A filter after the test removes them for ~1 point of recall; testing a pseudobulk without each donor's top cell costs 5 points and reshuffles the other calls.
- **The SVD rank matters:** chosen by recovery of injected outliers (10–45) instead of Gavish–Donoho (31–80), the cell-type tests gain 2 points of recall (unpaired CI 0.6–3.8) at the same number of clean-data calls, but call more carriers of common eQTLs (HLA-DQA1 / -DQB1; mostly removed by the next point), and only 67 % of cell-type calls hold at neighbouring ranks. 57 % of cell-type calls pass all three checks (not single-cell, not genotype-discordant, rank-stable).
- **Lead-eQTL genotypes in the expectation shrink the eQTL-driven signal** (enrichment of homozygous carriers at MAF 1–5 % 8.4×, CI 2.3–16, → 1.7×, CI 0.3–3.8; the paired change has no CI) and gain a point of recall (+1.1, CI 0.8–1.5): adopted. Where a donor's expression contradicts its imputed genotype (RPS26), the test now calls it; these 299 of 4,021 calls (7 %; imputed dosages, LD-pruned leads) are flagged genotype-discordant and reported separately.
- **The open genotypes start at MAF 1 %:** no variant below it in 38,508 sampled records of OneK1K's imputed VCF, so the GTEx-style "outliers are enriched for rare variants" check is limited to low-frequency variants.
- **No evidence that AlphaGenome 2 explains the calls (2 Dec 2026):** it gets the sign of fine-mapped OneK1K eQTLs right (70 %, 99 % in the top quarter), but the 1–5 % variants an outlier donor carries within ±10 kb score no higher than matched non-carried variants (carried > control in 48 % of 388 calls, CI 43–53 %, p = 0.58), and there is no evidence that they predict the call's direction (35 % agreement for 51 strong variants, CI 22–50 %). Experiment 13.
- **About half the detected up-regulations are cell-type-specific; most detected down-regulations are global (3 Dec 2026):** fitted with benchmark 2's injections, 47 % (42–53 %) of the up-regulations the cell-type tests detect act in one cell type, 16 % in one lineage and 37 % in every cell type; 77 % (64–84 %) of the detected down-regulations act in every cell type, where bulk works too. Experiment 14.
- **Aberrant donors can be flagged before the test (5 Dec 2026):** light-chain restriction in B cells (19 donors), TRBC1 / TRBC2 restriction in T cells (7), a B-lineage expansion (5) and an interferon signature (24) cover 10 of the 12 donors with ≥ 20 called genes. The 19 clonal-B donors (2 % of the cohort) hold 35 % of all genes with passing calls. Experiment 15.
- **Low counts are a counting limit, not a filter problem (5–6 Dec 2026):** over all 17 cell-type tests, a complete loss is callable in two thirds of entries at a gene mean of 20–50 UMIs per pseudobulk and in 92–99 % above 50; a half loss (heterozygous loss of function) only above ~100 (64 %). Per tested gene, callability shows no trend with the cell type's size (complete loss 39–56 % in every test); rare cell types test fewer genes. Lowering the gene filter adds genes where only a large gain can be called, worse calibrated; donor factors shared across cell types change AUPRC by ±0.01 (one exception, CD8 TEM, is itself a source of the factors). Experiment 16.
- **A reference of ~200 donors gets most of the recall (6 Dec 2026):** random references of 25–981 donors: recall 0.22 at 25, 0.30 at 100, 0.34 at 200 (92 % of the recall at 981, CI 83–102 %), 0.37 at 400 and 981 (mean of 6 tests); calibration still improves up to the full cohort (excess of p < 1e-4 10× at 25 donors, 3.2× at 200, 2.7× at 981, one draw). Rare cell types need more, since only some donors have ≥ 5 of their cells. Experiment 17.
- **At the same rank OUTRIDER ranks injected outliers better in two of three cell types; at its own rank it fails (5–6 Dec 2026):** its estimateBestQ picks q = 93 (MAIT) and 133 (CD14 Mono) and calls 9 % and 27 % of injected outliers. At the rank chosen by injected-outlier recovery its AUPRC is higher than the NB-SVD stand-in's in MAIT (+0.04, CI 0.02–0.06) and CD14 Mono (+0.05, CI 0.03–0.06), with no evidence of a difference in CD4 Naive (+0.01, CI −0.01 to +0.02). Recall shows no detectable difference in any of the three (39 vs 36 % in MAIT, 46 vs 46 % in CD14 Mono, 44 vs 43 % in CD4 Naive; every CI includes or reaches 0). OUTRIDER makes fewer false calls in CD14 Mono and CD4 Naive (no detectable difference in MAIT) and fewer small p-values on clean data in all three. The rank matters more than the model (MAIT recall 9 % at OUTRIDER's own rank, 39 % at the selected one). Experiment 18.

## Experiments and their role in the project

The goal is a per-person aberrant-expression test for single-cell data. *Per person* means the test looks at one individual at a time, not at groups. For each donor and gene it asks whether the donor's expression is far from what the rest of the cohort predicts for that donor. RNA-seq diagnostics for rare disease do this on bulk tissue (OUTRIDER in DROP). A patient's causal gene can stand out as one of the few genes strongly under- or over-expressed in that patient alone, for instance because a rare variant silences it. This is not differential expression, which compares groups (cases vs controls) for genes that shift on average. An aberrant-expression test needs no control group and no shared phenotype, and it reports outliers per person. The expected expression is learned from the cohort. Each gene's count in a donor is predicted from the donor's sequencing depth, from hidden factors shared across genes (batch, sex, age, cell state: an SVD of the donor × gene matrix), and from the donor's genotypes at known eQTLs. A negative-binomial p-value then measures how surprising the observed count is. Single-cell data add the cell type: the same test runs on each cell type's pseudobulk. An outlier confined to a rare cell type is then not diluted by the other cell types, as it is in bulk.

The benchmarks show why it is needed and where bulk suffices, the genotype analyses check whether its calls are genetic, and the remaining experiments shaped the test itself. The test as it stands: donor × cell-type pseudobulk; NB with an SVD expectation (rank per cell type from injected-outlier recovery, Gavish–Donoho in bulk), lead-eQTL dosages as covariates and an expected count of at least 0.1 × size factor; BY per donor, pooled across cell types for "called in any cell type"; each call flagged as single-cell, genotype-discordant or rank-stable; bulk run alongside.

| # | Experiment (scripts) | Question | Method | Result | Role in the project |
|---|---|---|---|---|---|
| 1 | Benchmark 1 (`02`) | When an outlier sits in one cell type, does a test on that cell type's pseudobulk find what bulk misses? | Inject 400 outliers per cell type (z ±2–4) into one cell type's pseudobulk; the donor's bulk gets the same extra UMIs. Run the NB test on both; recall = share of injections called (BY < 5 %). | Yes: 38 % vs 4 % recall. Bulk sees almost no down-regulation, and ≤ 1 % of up-regulations in cell types below 3 % of a donor's UMIs. | **Motivation.** The case for single-cell diagnostics, and the recall measure behind every method change below. |
| 2 | Benchmark 2 (`07`) | And when the effect is in every cell type, as for most germline variants? | Multiply one donor's gene by 0.2–5× in one cell type, in its whole lineage, or in all cell types; bulk gets the sum. Compare the cell-type tests (pooled per donor) with bulk. | Bulk catches up and is ahead: down-regulation 89 % vs 68 % (+21 points, CI 17–24), up 96 % vs 92 % (+4, CI 2–6); effects in one lineage follow its share of UMIs. | **Scope.** Single-cell complements bulk instead of replacing it: a diagnostic runs both, with the cell-type tests pooled per donor. |
| 3 | Clonal B-cell donors (`02`, real data) | Which donors get the most calls? | Rank donors by calls on real, uninjected data; check the top donors' B-cell share and κ / λ light-chain ratio. | Donors with 47–83 % B cells and one light chain: clonal B-cell expansions. | **Positive control and confounder.** The test finds a real per-person abnormality; such donors need flagging before gene-level calls (composition test, next steps). |
| 4 | Expectation floor (Y genes in women) | Why were Y genes the most recurrent calls, in women? | Check the sex labels (XIST, Y genes), relate women's Y expression to their pool's share of men, and inspect the called counts' expectations; add a floor and compare calls and recall. | Ambient Y transcripts met a near-zero expected count. A floor tied to depth removed 10 % of the calls and almost no injected outliers (0.3 points of recall at z = −4). | **Method fix.** Low expected counts need a depth-scaled floor. |
| 5 | Foreign RNA (`08`, `09`) | How much of a donor's pseudobulk comes from other donors, and does it make calls? | Women's cells cannot hold Y transcripts: test each female cell's Y UMIs against an ambient Poisson rate (flags doublets and male cells), bound ambient RNA by Y per UMI, correlate with calls. | Ambient RNA at most ~7 % in the median pool (4–16 % across pools); 1.4 % of female cells are male-like, mostly doublets with men; 7 women carry 10–31 % male cells. No detectable correlation of male-cell share with calls (Spearman −0.02, CI −0.10 to 0.06); with genotypes in the test the two most contaminated women get calls. | **QC, no correction.** Flag heavily contaminated donors. SoupX-style correction is not needed (and not possible here: no empty droplets). |
| 6 | Single-cell artifacts (`10`, `11`) | Can one cell make a pseudobulk outlier? | For each call, the share of its count in the top cell, and the test re-run without that cell. Compare a filter after the test with trimming every pseudobulk's top cell (real calls, benchmark recall). | Yes: 7 % of cell-type calls rest on one cell (a plasma cell labelled T cell, a doublet, a cycling cell). A filter after the test costs ≤ 1.2 points of recall; trimming every count costs 5 and adds noise. | **Method component.** A false positive that bulk cannot have; the single-cell filter is part of the test. |
| 7 | SVD rank (`12`, `13`) | Which rank should the expectation use, and are calls stable? | Inject a separate set of outliers, test at ranks 2–200, pick the rank with the best AUPRC (as OUTRIDER); check on benchmark 1; compare calls at neighbouring ranks. | Gavish–Donoho overshoots in all 18 tests (31–80 vs 10–45); the chosen ranks gain 2 points of recall (unpaired CI 0.6–3.8). 67 % of calls hold at neighbouring ranks; the others are borderline. | **Method component.** Rank per cell type from injected-outlier recovery; rank-stable calls form the high-confidence tier. |
| 8 | Genotype check, donor mapping (`00`, `03`) | Can calls be checked against genotypes? | Read sampled byte ranges of the VCF for its MAF and R² range; match each donor's CD4 Naive expression to the eQTL Catalogue's per-sample matrix (one-to-one on Pearson r). | The open genotypes are imputed and start at MAF 1 %; CELLxGENE donor `A_B` is VCF sample `OneK1K_B`. | **Prerequisite and limitation.** Genotype checks are possible, but only for low-frequency variants: rare variants need WGS (TenK10K). |
| 9 | Genotype enrichment (`04`, `05`) | Do outlier donors carry variants near their gene, as in GTEx? | Count minor alleles within gene ± 10 kb, by MAF bin, in outlier donors vs the same gene's other donors (observed / expected); control: another gene's window. | Yes, in the test without genotypes: minor alleles at MAF 1–5 % 1.8×, homozygous carriers 8.4×, strongest for under-expression; not seen with another gene's window (0.83–1.16 across re-runs). | **Validation.** The calls carry a genetic signal, not just noise. |
| 10 | Known eQTLs (`06`) | Is that signal rare causal variants or common eQTLs? | Repeat 9 in genes without a known OneK1K eQTL, and with the comparison donors matched on the gene's lead-eQTL genotypes. | Much of it is known eQTLs: in eQTL genes, matching on lead-eQTL genotypes removes the homozygous signal (14× → 0.3×) and shrinks the 1–5 % excess (2.39 → 1.57, CI 1.16–2.00, still above 1); genes without a known eQTL show none (0.99, CI 0.82–1.18). | **Reframes the validation.** Carriers of known eQTLs are false positives for diagnostics; the rare-variant check needs WGS. |
| 11 | Genotype-aware expectation (`14`, `16`) | Can the test account for each donor's eQTL genotypes? | Regress each gene's expression on the dosages of up to 3 LD-pruned lead eQTLs before the SVD, add the effect back to the expectation; compare recall, calls and enrichment with the test without. | Lead-eQTL dosages as covariates: homozygous carriers 8.4× → 1.7×, recall +1 point (CI 0.8–1.5). 299 calls (7 %) are genotype-discordant: the donor's expression contradicts its imputed genotype. | **Method component.** Genotypes become part of the test; genotype-discordant calls are reported separately. |
| 12 | Sample mismatch (`15`) | Does each donor's expression fit its own genotypes? | Per donor, the mean squared standardised residual of expression given genotype over the 200 strongest eQTL genes, in 3 cell types (~1 if the genotypes fit; a swap gives ~2–3). | No clear sample swap; 814_815 is a candidate. | **QC.** A genotype–expression check, as DROP runs for bulk. |
| 13 | AlphaGenome 2 (`18`, `19`, 2 Dec 2026) | Do the low-frequency variants an outlier donor carries make a sequence model predict the call, in that cell type? | AlphaGenome 2 API (Gayoso 2026), reference condition per cell type (`results/alphagenome_conditions.csv`), 10x 3′ track. 980 calls of the primary set of 17; 1–5 % SNVs within gene ±10 kb carried by the outlier donor vs equally many non-carried controls from the same window. Calibration: 354 fine-mapped OneK1K eQTLs (PIP > 0.9). | Model works here: eQTL sign 70 % (top quarter by \|score\| 99 %). But no evidence that carried variants score higher than controls: carried > control in 48 % of 388 calls (CI 43–53 %, p = 0.58); 3.0 % vs 2.9 % of variants reach the eQTLs' median \|effect\|; no evidence of sign agreement (35 % of 51 strong carried variants, CI 22–50 %; nominal p = 0.049, one of several thresholds). 576 of 980 calls carry no 1–5 % variant in the window. | **Negative result.** No evidence that low-frequency variants within ±10 kb explain the calls. If the calls are genetic, the causes may be rarer (< 1 %, needs WGS) or farther away; some are not genetic (cell state, clones). |
| 14 | Effect reach (`17`, 3 Dec 2026) | Among the outliers the cell-type tests detect, how many act in one cell type, one lineage or all of them? | Benchmark 2's injections give the pattern of tests that an effect of each reach and fold change produces (tests with p < 1e-3, lineages spanned, tests possible). The real patterns are fitted as an EM mixture over them, up and down separately; validated on held-out injection seeds (error ≤ 0.05); bootstrap intervals. Primary set: calls passing all three checks, without donors with ≥ 20 such calls. | Up: one cell type 47 % (42–53 %), lineage 16 %, all 37 %. Down: one 21 %, lineage 2 %, all 77 % (64–84 %). Shares of *detected* pairs: effects too weak to be called anywhere are not in them. | **Scope, from real data.** About half the detected up-regulations need the cell-type tests; most detected down-regulations are global, where bulk works too. |
| 15 | Aberrant donors (`20`, 5 Dec 2026) | Can the donors that flood the call list be flagged before gene-level calls? | Robust z over donors, \|z\| ≥ 4: κ / λ (IGKC vs IGLC1–3, 7) in B cells; TRBC1 / TRBC2 in five T effector types; logit of each lineage's share (expansions); an 8-gene interferon score in bulk. Burden: ≥ 20 distinct genes with passing calls. Benchmark 1's injections by flag; the clean tests re-run without the flagged donors. | 50 donors flagged (19 clonal B, 7 clonal T, 5 B expansions, 24 interferon). They cover 10 of the 12 high-burden donors and hold 39 % of the genes with passing calls. A called injection ranks in its donor's top 10 in 88 % of flagged donors (CI 81–93 %) vs 98 % (98–99 %). Without them in the reference, other donors get 4 % more calls, mostly in B cells (whether real is untested). | **QC component.** Donor flags come before gene-level calls; a flagged donor's calls are read as one finding (a clone, an infection), not as gene candidates. |
| 16 | Low counts (`21`, `22`, 5–6 Dec 2026) | What can a pseudobulk test detect at a given depth, and does a lower gene filter or information shared across cell types help? | Ceiling: from the fitted mean and dispersion, the smallest p a complete loss, a half loss or a 5-fold gain can reach, against the donor's most lenient BY threshold. Fold changes ×0–5 injected by gene mean count, gene filter lowered to ≥ 2 UMIs in 25 % of donors. Donor factors from bulk or the four deepest cell types as covariates of the expectation. All 17 cell-type tests. | A complete loss is callable in 67 % of entries at a gene mean of 20–50 UMIs, 92 % at 50–100; a half loss only above ~100 (64 %). Within the default genes of each test 39–56 % (loss) and 7–17 % (half loss) of entries are callable, rare cell types included. The lower filter adds genes with means of 1–5 (median 4.9× excess p < 1e-4 vs 2.2×) and costs the default genes 1–4 points of recall. Shared factors: ±0.01 AUPRC in 16 of 17 tests; CD8 TEM +0.09 with factors that include its own data. | **A limit, not a fix.** At pseudobulk depth the binding constraint is counting noise, not the gene filter; shared donor factors barely lift it (±0.01 AUPRC in 16 of 17 tests). |
| 17 | Reference size (`23`, 6 Dec 2026) | How many reference donors does the test need? | Random references of 25–981 donors (3 draws each); gene filter re-applied; rank at most N / 3; benchmark 1's injection scheme within each; CD4 Naive, NK, CD14 Mono, B naive, MAIT and bulk. | Recall (mean of 6 tests) 0.22 at 25 donors, 0.30 at 100, 0.34 at 200, 0.37 at 400 and 981. Clean calls per donor 1.8 → 0.4 and excess p < 1e-4 10× → 2.7× from 25 to 981. | **Clinic.** A same-protocol reference of ~200 donors gets about 90 % of the recall (CI 83–102 %); calibration still improves beyond. |
| 18 | OUTRIDER itself (`24`, 5–6 Dec 2026; MAIT, CD14 Mono, CD4 Naive) | Does the NB-SVD stand-in behave like OUTRIDER on cell types? | OUTRIDER (Bioconductor) on benchmark 1's matrices, clean and injected, at its own encoding dimension (estimateBestQ) and at the selected rank; compared with NB-SVD with and without genotypes. | Own q (93, 133): recall 9 % and 27 %. Selected q: recall 39 % vs 36 % (MAIT), 46 % vs 46 % (CD14 Mono), 44 % vs 43 % (CD4 Naive), every CI of the difference includes or reaches 0; AUPRC 0.50 vs 0.46 and 0.54 vs 0.49 (CIs exclude 0), 0.315 vs 0.307 (CI includes 0); fewer small p-values on clean data in all three, fewer false calls in CD14 Mono and CD4 Naive. | **Check of the stand-in.** At a selected rank OUTRIDER ranks injected outliers better in MAIT and CD14 Mono and is detectably worse on no measure; its default rank fails at this size, as Gavish–Donoho does. |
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

`02_bulk_vs_celltype.py`. 17 cell types (≥ 500 donors with ≥ 5 cells), genes with ≥ 10 UMIs in ≥ 25 % of donors (366 genes for NK_CD56bright to 6,793 for CD4 TCM; bulk 11,142). 400 outliers injected per cell type (6,800 in total) at z ±{2, 3, 4} of the gene's log2 expression in that cell type, as in lr-outlier and the OUTRIDER paper; the donor's bulk count changes by the same UMIs. Test: NB with rank-q SVD expectation (q = 10–45 chosen by injected-outlier recovery in the cell types, see SVD rank; Gavish–Donoho q = 90 in bulk), lead-eQTL genotypes in the expectation (see Genotype-aware expectation) and leave-one-out dispersion, calls BY per donor < 5 %.

| cell type (sorted by share) | median share of donor UMIs | recall, cell-type test | recall, bulk | down: cell type | down: bulk |
|---|---|---|---|---|---|
| CD4 TCM | 0.250 | 0.33 | 0.08 | 0.07 | 0.00 |
| CD4 Naive | 0.211 | 0.43 | 0.11 | 0.16 | 0.00 |
| NK | 0.084 | 0.35 | 0.08 | 0.09 | 0.00 |
| CD14 Mono | 0.022 | 0.46 | 0.09 | 0.19 | 0.01 |
| MAIT | 0.008 | 0.36 | 0.00 | 0.10 | 0.00 |
| NK_CD56bright | 0.006 | 0.31 | 0.00 | 0.08 | 0.00 |

Full table: `results/bulk_vs_celltype.csv`. By injected level (all cell types):

| z | fold change in cell type | fold change in bulk | recall, cell-type test | recall, bulk |
|---|---|---|---|---|
| +4 | 4.8 | 1.13 | **0.93** | 0.17 |
| +3 | 3.2 | 1.06 | 0.72 | 0.05 |
| +2 | 2.1 | 1.03 | 0.25 | 0.01 |
| −2 | 0.44 | 0.99 | 0.03 | 0.00 |
| −3 | 0.33 | 0.98 | 0.10 | 0.00 |
| −4 | 0.21 | 0.98 | 0.21 | 0.00 |

Up-regulations by the cell type's share of the donor's UMIs:

| share | n | recall, cell-type test | recall, bulk | fold change in bulk |
|---|---|---|---|---|
| ≤ 1 % | 770 | 0.44 | 0.001 | 1.02 |
| 1–3 % | 1,249 | 0.62 | 0.01 | 1.04 |
| 3–10 % | 829 | 0.74 | 0.10 | 1.14 |
| 10–20 % | 308 | 0.71 | 0.21 | 1.30 |
| > 20 % | 300 | 0.75 | 0.33 | 1.56 |

- The injections are cell-type-specific by construction, so bulk dilution is expected; the benchmark quantifies it. A variant acting in all cell types is easier for bulk (benchmark 2).
- **Down-regulation is hard for every test** at pseudobulk depth: a 5-fold drop is called in 21 % of cases in the cell type. In the rare cell types few genes pass the filter, so most of the transcriptome is not tested there.
- **Calibration on clean data** (`results/clean_calls.csv`): 0.04–0.41 calls per donor per cell type (mean), 1.4 in bulk; 1.8–4.9× too many p < 1e-4, like lr-outlier's NB. The B-cell tests have the largest excess, driven by the clonal donors below.

### Clonal B-cell donors

Donors with the most clean-data calls in B-cell tests (B memory: 106 calls in one donor; bulk: 131):

| donor | B-cell share of PBMCs | log2 κ / λ in B cells |
|---|---|---|
| 226_227 | 0.76 | 5.26 |
| 793_794 | 0.83 | −6.04 |
| 702_703 | 0.63 | 2.87 |
| 433_434 | 0.47 | 4.23 |
| 781_782 | 0.46 | −1.86 |
| population | median 0.09 | median 0.42 (1st–99th pct −1.26 to 2.74) |

7 of the 8 donors with > 40 % B cells have |robust z| > 4 for κ / λ. These are real aberrant samples, not noise: an expanded clone uses one light chain. For rare-disease use they are both a positive control (the method finds a real per-person abnormality) and a confounder (one clone dominates a donor's B-cell pseudobulk and its call list). DROP's answer for bulk is to flag such samples.

### Y genes in women: ambient RNA and an expectation floor (fixed)

Before the fix, the most recurrent calls were Y genes (BY < 5 %: RPS4Y1 63 donors, DDX3Y 57, USP9Y 53, EIF1AY 36, UTY 20), and 242 of the 243 calls were over-expression in donors labelled female. The labels are right (XIST median 177 CPM in women, 15 in men; Y genes 897 CPM in men). Women carry ~43 CPM of Y transcripts, rising with their pool's share of men (Spearman 0.62): ambient RNA or doublets from the male donors of the same 10x lane. The calls came from the model on top of that. In CD8 TEM every Y-gene call was a woman with 2–4 UMIs whose expectation sat at the old 1e-3 floor of `nb_expression` (SVD fit at or below the +1 pseudocount), giving p 1e-6 to 1e-13. The called women had *less* Y than the rest (26 vs 43 CPM; pools with few men), which the SVD fits as zero.

`nb_expression` now keeps the expectation at ≥ 0.1 × the donor's size factor (floors of 0.1–1 give the same calls). This removes 449 of 4,336 real-data calls (10 %) and adds none: Y genes 240 → 6, XIST in men 29 → 0 (the same artifact), and genes some donors barely express (HLA-DRB5 16 → 0, HLA-DQA1 23 → 11, HLA-DQB1 13 → 4, TMEM176A / B 9 → 0). Clean-data calls fall by up to a third per test (CD8 TEM, CD4 CTL). Injected recall barely changes: benchmark 1 loses 0.3 points of down-regulation recall at z = −4, and benchmark 2 is identical to two decimals. The genotype enrichment of calls rises (MAF 1–5 % 1.45 → 1.65), so the removed calls were non-genetic noise. Ambient RNA per pool is still a confounder of its own for per-donor calls (next steps).

## Benchmark 2: lineage and global outliers (31 Oct 2026)

`07_global_outliers.py`. Same cell types, gene filter and tests as benchmark 1. 3,600 injections: a seed (tested cell type, gene, donor) whose count is multiplied by f ∈ {0.2, 0.33, 0.5, 2, 3, 5} in the seed cell type only (*one*), in every cell type of its lineage (T, NK / ILC, B, myeloid; *lineage*), or in every cell type of the donor (*all*), tested or not; bulk changes by the sum. The fold change acts on the donor's own counts so that it is the same in every cell type (benchmark 1 used each cell type's z-scores). *Pooled*: called in any cell-type test, with one BY family per donor over all 17 tests (`methods.calls_by_pooled`). On clean data it gives 1.6 calls per donor (mean) against 2.7 for separate BY per test, and costs 0–4 points of recall.

| scope | cell-type tests changed (median) | direction | seed cell type | any cell type, pooled | bulk |
|---|---|---|---|---|---|
| one | 1 | up | 0.60 | 0.57 | 0.07 |
| | | down | 0.16 | 0.14 | 0.00 |
| lineage | 3 | up | 0.60 | 0.82 | 0.61 |
| | | down | 0.16 | 0.48 | 0.37 |
| all | 12 | up | 0.55 | 0.92 | **0.96** |
| | | down | 0.17 | 0.68 | **0.89** |

By fold change, pooled / bulk:

| f | 0.2 | 0.33 | 0.5 | 2 | 3 | 5 |
|---|---|---|---|---|---|---|
| one | 0.21 / 0.01 | 0.11 / 0.00 | 0.10 / 0.00 | 0.26 / 0.00 | 0.60 / 0.05 | 0.84 / 0.17 |
| lineage | 0.66 / 0.48 | 0.48 / 0.39 | 0.28 / 0.24 | 0.60 / 0.43 | 0.88 / 0.63 | 0.98 / 0.76 |
| all | 0.85 / 0.95 | 0.70 / 0.91 | 0.46 / 0.79 | 0.84 / 0.91 | 0.94 / 0.98 | 0.99 / 1.00 |

- **Bulk wins for global down-regulation** (0.89 vs 0.68; +0.21, 95 % CI 0.17–0.24, paired bootstrap over donors, `25`): summing all cell types gives more depth than any one of them, and the seed cell type alone calls 0.17. For up-regulation bulk is ahead by less (0.96 vs 0.92; +0.04, CI 0.02–0.06).
- **Bulk follows the affected share of UMIs.** Up-regulations in the T lineage (71 % of a donor's UMIs) are called by bulk as often as by the cell-type tests (0.89 vs 0.91); in the B, NK or myeloid lineage (9–11 %) bulk calls 22–30 %, the cell-type tests 64–83 %.
- **Complementary:** bulk calls 12 % of the global outliers the pooled cell-type tests miss; the cell-type tests call 31 % (one) and 19 % (lineage) that bulk misses.
- **The gene filter limits the cell-type tests:** for global outliers in genes tested in ≤ 3 cell types, pooled recall is 0.06 (down) / 0.52 (up) against bulk's 0.26 / 0.71 (next step 2).

Full table: `results/global_vs_celltype.csv`; calibration: `results/global_clean_calls.csv`.

## Genotype check

`00_genotype_check.py` samples 30 byte ranges of the 12.7 GB bgzipped VCF without downloading it: 38,508 records, minimum MAF 0.0100, minimum R² 0.40; 30 % of records at MAF 1–5 %. Rare-variant enrichment (MAF < 1 %, the GTEx outlier papers' standard) is not possible with the open genotypes; TenK10K (WGS, 1,925 donors) is controlled access.

## Donor mapping

`03_donor_mapping.py` matches each donor's CD4 Naive pseudobulk (log-CPM, 6,090 genes) to the eQTL Catalogue's OneK1K CD4 Naive phenotype matrix (Zenodo 7619796, keyed `ind_N` = VCF `OneK1K_N`) by a one-to-one assignment on Pearson r. For all 974 donors with ≥ 20 CD4 Naive cells, the match is the **second** part of the ID (`691_692` → `OneK1K_692`; the first part agrees for only 14 %), with sex agreeing for all of them (median r 0.53 vs 0.25 for the runner-up). All 981 mapped IDs are among the VCF's 1,098 samples. A plain argmax per donor gets 91 %: the rest pile onto one near-average sample. The rule is `paths.genotype_id`.

## Genotypes: outliers carry low-frequency variants near their gene

`04_outlier_table.py` re-runs the real-data NB tests of benchmark 1 with direction (identical p-values): 4,021 calls (BY < 5 %) in 2,824 (gene, donor) pairs, 26 % under-expression. The analysis of this section was done on the test without genotypes (`04 --no-eqtl`, 05 / 06 `--suffix _noeqtl`: 3,878 calls), where the eQTL signal shows; with genotypes in the expectation (the default) much of it is gone (Genotype-aware expectation). `05_genotype_enrichment.py` counts each donor's minor alleles per MAF bin within gene body ± 10 kb (imputation R² ≥ 0.6, autosomal genes; IG / TR genes and 26 (cell type, donor) pairs with > 50 outliers dropped) and compares outlier donors with the same gene's non-outlier donors (observed / expected, 95 % bootstrap CI). With MAF ≥ 1 %, every donor carries some 1–5 % variant near most genes, so a GTEx-style carrier yes / no would saturate.

| Calls (BY < 5 %), cell types pooled | n | MAF 1–5 % | 5–10 % | 10–25 % | 25–50 % |
|---|---|---|---|---|---|
| minor alleles, all | 1,185 | **1.82** (1.44–2.22) | 1.16 (0.99–1.33) | 1.15 (1.07–1.22) | 0.98 (0.94–1.01) |
| minor alleles, under-expression | 211 | **2.05** (1.21–3.01) | 1.13 (0.79–1.50) | 1.36 (1.07–1.67) | 1.05 (0.93–1.21) |
| homozygous minor, all | 1,185 | **8.4** (2.3–16.0) | 2.2 (1.3–3.4) | 1.8 (1.4–2.2) | 1.19 (1.05–1.34) |
| homozygous minor, under-expression | 211 | **24** (3.5–56) | 3.6 (1.3–6.5) | 3.8 (2.3–5.6) | 1.7 (1.2–2.2) |
| control: another gene's window | 1,185 | 0.83 (0.71–0.97) | 0.86 (0.75–0.98) | 0.94 (0.86–1.02) | 1.00 (0.97–1.04) |

The enrichment rises as allele frequency falls, is strongest for under-expression and for homozygous carriers, holds for bulk calls and at looser cut-offs (p < 1e-3: 12,548 bulk outliers, minor alleles 1–5 % 1.34, homozygous 4.4), and is not seen when outliers are paired with another gene. That control moves between 0.83 and 1.16 at 1–5 % across re-runs, more than its CI says: the CI covers the bootstrap over outliers, not the one random draw of genes. The pattern resembles GTEx's rare-variant result one frequency band up. Full table: `results/genotype_enrichment.csv`.

**Known eQTLs explain much of it.** `06_eqtl_adjusted.py` uses the eQTL Catalogue's SuSiE credible sets for OneK1K (r7, 24 cell types, 17,500 credible sets in 5,113 genes; 47 % of outlier rows are in these genes) in two ways: (A) outliers in genes without any known eQTL, (B) for eQTL genes, the expectation from non-outlier donors with the same genotype at the gene's (up to 3) lead variants. Calls, cell types pooled:

| | n | MAF 1–5 % | 10–25 % | homozygous 1–5 % |
|---|---|---|---|---|
| eQTL genes, unmatched | 646 | 2.39 (1.78–2.97) | 1.18 (1.09–1.27) | 14 (4.0–29.7) |
| eQTL genes, genotype-matched | 597 | 1.57 (1.16–2.00) | 1.03 (0.96–1.10) | 0.29 (0.05–0.62) |
| genes without known eQTL | 539 | 0.99 (0.82–1.18) | 1.07 (0.98–1.18) | 0.49 (0.04–1.31) |
| under-expression, eQTL genes, unmatched → matched | 117 → 93 | 2.62 → 0.93 | 1.30 → 1.06 | 36 → 0.35 |

The homozygous signal is carriers of known low-frequency eQTLs, and so is part of the 1–5 % signal (about 60 % of its excess in eQTL genes, point estimates; the change has no CI): no evidence for rare causal variants. What survives is small but holds: 1.57 (1.16–2.00) at 1–5 % in eQTL genes after matching on up to 3 lead variants (no evidence for under-expression, 0.93; secondary eQTLs are the simplest explanation), no evidence of enrichment at 10–25 % (1.03, 0.96–1.10 matched; 1.07, 0.98–1.18 without a known eQTL), and 1.23 (1.13–1.32) at 1–5 % for bulk outliers (p < 1e-3) in genes without a known cell-type eQTL. Matching on lead genotypes can over-correct (homozygous 1–5 % falls below 1). Two consequences: the GTEx-style rare-variant validation needs WGS (TenK10K, controlled access), and an outlier test should know the donor's eQTL genotypes, or homozygous carriers of strong eQTLs get called (a thesis angle). Full table: `results/eqtl_adjusted.csv`.

**The SVD rank moves this signal.** At the selected ranks (SVD rank section) the eQTL-driven part is larger than at Gavish–Donoho ranks: unmatched eQTL genes 2.00 → 2.39 at 1–5 %, homozygous 9 → 14, all calls 1.65 → 1.82; HLA-DQA1 is called in 9 → 17 donors and HLA-DQB1 in 4 → 16. A lower rank absorbs less genotype-driven variation, so more carriers of common eQTLs are called.

X and Y genes are left out of the genotype tests: male X genotypes read as homozygous, and sex-chromosome calls track sex (see Y genes in women).

## Foreign RNA and single cells (31 Oct 2026)

The h5ad holds called cells only, no empty droplets, so SoupX / CellBender cannot run. The sex genes measure foreign RNA instead: OneK1K pools ~13 donors per 10x lane, and Y transcripts in a woman's cells can only come from the pool's men. `08_cell_markers.py` extracts per-cell counts of the sex genes and some cell-type markers; `09_ambient.py` tests each female cell's Y UMIs against Poisson(UMIs × ambient rate). XIST is too sparse per cell (~0.5 UMIs in a female cell) to do the same in men.

- **Ambient RNA is not uniform: 1.4 % of female cells are male-like.** 14,047 female cells have ≥ 3 Y UMIs where uniform ambient RNA predicts 206. The 10,234 flagged cells (P < 1e-4) carry 46 % of women's Y UMIs. In most donors they are doublets of two donors: 1.7× the UMIs of the donor's other cells of that type, half the XIST. Doublets between two women or two men are invisible this way, so the doublet rate between donors is about twice this.
- **Seven women carry 10–31 % whole male cells** (normal UMIs, no XIST, male Y level): 869_870 (31 %), 781_782, 403_404, 576_577, 780_781, 823_824, 825_826; three of them in pool 29, two in pool 10. This looks like sample contamination or misassigned cells, not doublets.
- **No detectable link between foreign cells and calls:** the male-like share per woman shows no detectable correlation with her calls (Spearman −0.02, 95 % CI −0.10 to 0.06, 565 women, calls with genotypes in the expectation; `25`). Without genotypes in the expectation the six contaminated donors other than 781_782 had 0–2 calls each (781_782's are its B-cell clone): a 10–30 % admixture of another person's PBMCs shifts most genes too little. With genotypes the two most contaminated get calls (869_870, 31 % male cells: 14 cell-type and 11 bulk calls; 823_824: 7): another person's cells pull strong-eQTL genes away from what the donor's genotypes predict.
- **Ambient upper bound:** in the non-flagged cells, Y per UMI relative to the pool average gives a contamination of 6.7 % (median pool; range 4.2–15.5 %), 5–10 % by cell type (highest in CD4 CTL and NK, lowest in cell types with many UMIs per cell). It includes doublets with a small male share. Full tables: `results/ambient_donors.csv`, `results/ambient_cell_types.csv`.

**Calls driven by one cell.** A pseudobulk count is a sum over cells, so one mislabelled cell can make it an outlier. At Gavish–Donoho ranks, of the 15 immunoglobulin calls (panel genes) in T, NK or monocyte tests, 14 have 79–99 % of the count in one JCHAIN-positive cell (the 15th 73 % in two): a plasma cell labelled as T cell, not RNA from pool-mates. `10_top_cell.py` measures, for all 2,614 calls of the cell-type tests, the share of the count in the top cell, and re-runs the test with the called count minus that cell:

| over-expression calls, top cell's share | calls | still called without the top cell |
|---|---|---|
| ≤ 10 % | 1,407 | 0.72 |
| 10–25 % | 216 | 0.31 |
| 25–50 % | 98 | 0.04 |
| > 50 % | 175 | 0.02 |

- **173 of 2,614 cell-type calls (7 %) rest on one cell** (> 50 % of the count, not called without it), in every cell type: immunoglobulins (plasma cells labelled T / NK / monocyte, or inside B memory: IGKC 16, IGHA1 15, IGHM 7, IGHG1 4, IGLC1 4), monocyte and erythrocyte doublets (S100A8 / 9 11, HBA1 5, HBB 4, CST3 4), cycling cells in a resting population (HMGB2 4, GAPDH 5), and cytotoxic or activated cells (GNLY 7, CRIP1 8). The top cells have 2.5× the median UMIs and a lower Azimuth score (0.66 vs 0.85). At Gavish–Donoho ranks without genotypes it was 131 (5 %).
- Under-expression barely depends on single cells: 715 of 718 calls survive.
- Only the called count loses its top cell, while the other donors keep theirs, so the survival rates of low-share calls are conservative; > 50 % is unaffected by that.
- Bulk RNA-seq cannot have this artifact. A single-cell outlier method has to check that the excess is spread over cells. Full table: `results/top_cell_calls.csv`.

### A single-cell filter, not a trimmed pseudobulk

Two ways to stop single cells from making calls, compared on the real calls and on benchmarks 1–2 (same genes; injected effects scale every cell, so the top cell scales with them):

- **Trimmed pseudobulk** (`11_top_cell_matrix.py` stores each group's largest single-cell count; 02 / 04 / 07 `--trim --gd` test counts minus it, at Gavish–Donoho ranks): removes 130 of the 131 single-cell calls, but 678 other calls are lost and 453 new ones appear (2,643 → 2,288 cell-type calls), although the lost calls had a median of 4 % of their count in the top cell. Subtracting each donor's top cell is noise of its own: with the SVD rank fixed at its untrimmed value, the churn is the same. Recall drops from 0.342 to 0.289 in benchmark 1, in every cell type (CD4 TCM 0.31 → 0.24, where the top cell is 3 % of a donor's UMIs), and by 1–6 points in benchmark 2. The top cell is a large part of a rare cell type's pseudobulk (median 40 % of UMIs with 6 cells per donor).
- **Filter after the test** (`10_top_cell.py`, column `single_cell`): drop a call when its top cell holds > 50 % of the count and it is not called without that cell. This removes the single-cell calls and nothing else, and costs at most 1.2 points of benchmark 1's recall (0.375 → 0.363; 80 of 2,178 injected up-regulation calls, 1 of 374 down; 0.8 at Gavish–Donoho ranks without genotypes). That is an upper bound: proportional scaling keeps a donor's top-cell share, while a real up-regulation spreads over cells. **Adopted.**

**Calls depend on the SVD rank.** The Gavish–Donoho rank moves with small changes to the matrix (trimming: CD4 TCM 68 → 86, CD14 Mono 47 → 32), and re-running the untrimmed test at the other rank alone swaps 9 % (CD4 TCM), 13 % (CD14 Mono) and 22 % (B intermediate) of the calls. Borderline calls are not stable; OUTRIDER picks the rank by how well injected outliers are recovered instead.

## SVD rank (31 Oct 2026)

`12_rank_selection.py` picks each test's rank as OUTRIDER's `findEncodingDim` does: a separate set of injected outliers (seed 1, 0.1 % of entries, |z| ~ lognormal(log 3, log 1.6), random sign), the NB test at q ∈ {2, 5, …, 200}, and the area under the precision-recall curve (AUPRC) of the injected entries. Benchmark 1 (seed 0) is the held-out check (02 at these ranks against `02 --gd`), but it uses the same injection model, so it is not fully independent.

| test | Gavish–Donoho q | AUPRC | best q | AUPRC | benchmark 1 recall, GD → best q |
|---|---|---|---|---|---|
| CD4 TCM | 65 | 0.489 | 30 | 0.507 | 0.31 → 0.31 |
| CD4 Naive | 80 | 0.526 | 20 | 0.557 | 0.40 → 0.42 |
| CD8 TEM | 66 | 0.532 | 20 | 0.556 | 0.34 → 0.36 |
| B intermediate | 56 | 0.394 | 20 | 0.426 | 0.34 → 0.39 |
| CD14 Mono | 44 | 0.531 | 20 | 0.545 | 0.44 → 0.45 |
| CD8 TCM | 44 | 0.398 | 10 | 0.442 | 0.26 → 0.32 |
| MAIT | 39 | 0.414 | 10 | 0.468 | 0.31 → 0.34 |
| NK_CD56bright | 31 | 0.342 | 10 | 0.382 | 0.28 → 0.31 |
| bulk | 88 | 0.285 | 60 | 0.290 | 0.038 → 0.039 |

Full grid: `results/rank_selection.csv`.

- **Gavish–Donoho overshoots in every test** (all 17 cell-type tests and bulk in the full grid). The best rank is 20–30 in most large cell types (CD4 TEM 45) and 10 in the rare ones (≤ 16 cells per donor), against Gavish–Donoho's 31–80. The AUPRC curve is flat between 10 and 30 and falls beyond (CD4 CTL: 0.48 at 10, 0.39 at 80).
- **Held out, the chosen ranks gain 2 points of recall** (benchmark 1: 0.342 → 0.364; unpaired 95 % CI +0.6 to +3.8 points, conservative: the Gavish–Donoho run's per-injection calls were not kept for a paired interval), mostly in up-regulation in the rare cell types (CD8 TCM 0.44 → 0.55, MAIT 0.54 → 0.62, gdT 0.59 → 0.66), at the same number of clean-data calls (2.86 per donor over the 17 cell-type tests). For bulk the lower rank gains no recall (0.038 → 0.039) and calls more (1.27 → 1.70 per donor): bulk keeps Gavish–Donoho.
- **Calls are not stable across nearby ranks** (`13_rank_stability.py`): the call set at the best rank and at its grid neighbours overlap with a Jaccard index of 0.37–0.85 (CD4 TCM 0.75 / 0.82, B intermediate 0.43 / 0.51). 63 % of the 2,634 calls are also made at both neighbouring ranks. These stable calls are the strong ones (median p 8e-8 vs 4e-6), so the instability sits at the call threshold, not in the ranking. A call that holds at neighbouring ranks is more trustworthy than one that depends on the exact rank. Full table: `results/rank_stability.csv`.
- **04 flags it** (`rank_stable`): with genotypes in the expectation, 67 % of the cell-type calls are also made at both neighbouring ranks. Requiring it costs 2.8 points of benchmark 1's recall (0.375 → 0.347; 1.2 points in CD4 TCM to 5.3 in B intermediate), so it marks a high-confidence tier instead of filtering.
- **Adopted** for the cell-type tests (`paths.svd_ranks`; bulk keeps Gavish–Donoho): all results in this README are at these ranks unless marked. The real-data cell-type calls go from 2,643 to 2,634, but the two call sets share only 58 % (Jaccard). The cost is more calls driven by common eQTLs (genotype section).

## Genotype-aware expectation (31 Oct 2026)

`14_eqtl_leads.py` gives every tested (cell type, gene) up to 3 lead eQTL variants from the OneK1K credible sets: the cell type's own by p-value, then those of the other cell types (a rare cell type's own eQTL map has little power: MAIT has 30 tested genes with an own credible set, 265 with any). 18,791 of 48,617 tested pairs get covariates, from 8,958 lead variants (all in the VCF). The covariates are the imputed dosages of the leads, pruned so that no two have |r| > 0.9 (see Encoding). `nb_expression(cis=…)` regresses each such gene's centred log expression on the donors' genotypes (additive, least squares), fits the SVD to the residual and adds the genotype effect back to the expectation, so a carrier is compared with its genotype group. Compared with the test without genotypes (02 / 04 / 07 `--no-eqtl`, 05 / 06 `--suffix _noeqtl`):

| | without genotypes | with genotypes |
|---|---|---|
| benchmark 1 recall, cell-type tests | 0.364 | 0.375 |
| clean-data calls per donor, 17 cell-type tests / bulk | 2.86 / 1.27 | 2.82 / 1.43 |
| real calls, cell-type tests / bulk | 2,634 / 1,244 | 2,614 / 1,407 |
| calls: minor alleles at MAF 1–5 % (05) | 1.82 (1.44–2.22) | 1.25 (1.03–1.50) |
| calls: homozygous minor at MAF 1–5 % | 8.4 (2.3–16.0) | 1.7 (0.3–3.8) |
| calls, under-expression: homozygous minor at 1–5 % | 24 (3.5–56) | 4.0 (0.2–10.0) |
| calls in eQTL genes: homozygous minor at 1–5 % (06) | 14 (4.0–29.7) | 2.4 (0.3–5.9) |
| bulk outliers (p < 1e-3): minor alleles / homozygous at 1–5 % | 1.34 / 4.4 | 1.15 / 2.5 |

- **It shrinks the eQTL-driven signal and gains a point of recall.** The enrichment of calls for low-frequency variants drops to 1.25 (1.03–1.50, still above 1), homozygous carriers to 1.7 (0.3–3.8; the paired changes have no CI), and benchmark 1 gains 1.1 points (95 % CI 0.8–1.5, paired bootstrap over donors; 115 injections gained, 38 lost). With hard calls (first version), lost calls were mostly in genes with covariates (73 %): GAS5 105, RPS18 52, PLP2 32, HLA-DQA1 18, HLA-DQB1 14 (HLA-DQA1 22 → 5 calls). Bulk calls more on clean data (1.27 → 1.43 per donor).
- **It makes calls of its own where genotype and expression disagree.** With hard calls, RPS26 (5,400 / 3,000 / 470 CPM for 0 / 1 / 2 ALT alleles at its lead) went from 1 call to 54: over-expression in 15 donors imputed homozygous ALT (dosage 1.93–1.99 in 7 of the 9 checked) whose expression is at the heterozygous or reference level (2,200–5,200 CPM). These donors fit their genotypes elsewhere (below), so the disagreement is local: the lead tags the causal haplotype imperfectly, or the donor carries something that undoes the eQTL. Imputed genotypes cannot tell which. New calls are 79 % in genes with covariates (RPS26 54, RPS18 48, SNHG5 19).
- **No donor is clearly a sample swap** (`15_genotype_mismatch.py`): per donor, the mean squared standardised residual of expression given genotype over the 200 strongest eQTL genes (median 0.93; a wrong genotype should give ~1.7–3). The highest scores are specific to one cell type (88_88 8.6, 49_49 8.0, 264_265 6.0, all in CD4 Naive; ≤ 1.9 in CD4 TCM and NK), not a swap. Only 814_815 is consistently high (2.3–2.9 in all three cell types): a candidate. Full table: `results/genotype_mismatch.csv`.
- **Adopted, with genotype-discordant calls reported separately** (04, column `genotype_discordant`): a call in a gene with genotype covariates whose p-value without genotypes is ≥ 1e-3, i.e. the donor is unremarkable until its genotype is known. With dosages and LD-pruned leads, 299 of the 4,021 calls (7 %; 206 in cell types, 93 in bulk): RPS26 30, RPS18 22, SNHG5 16, EIF5A 8, SNHG7 6, SNHG8 6. A looser rule (not called without genotypes) flagged 832 of the hard-call version's 4,104, but 465 of those had p < 1e-3 without genotypes and only cross the BY threshold: threshold noise, as with the rank. Requiring a call in both tests would also drop real outliers that only the genotype-aware test can see (a donor at the population average whose genotype predicts high expression).

### Encoding of the genotypes

The genotype-discordant calls of the first, hard-call version had a pattern: 90 % of the donors looked like another genotype group of the main lead, 28 % had an uncertain dosage (|DS − hard call| > 0.2; 4 % of all donors at these leads), and 60 % were in genes whose leads are near-duplicates (r > 0.9). `16_cis_encoding.py` compares four encodings on the real calls and on a separate set of injected outliers (seed 2, as in 12; benchmark 1 stays held out):

| encoding | calls | genotype-discordant | AUPRC, mean of 18 tests | covariates per gene |
|---|---|---|---|---|
| hard calls (first version) | 4,104 | 367 | 0.501 | 2.2 |
| dosages | 4,023 | 297 | 0.501 (+0.001) | 2.2 |
| **dosages, LD-pruned (\|r\| ≤ 0.9)** | 4,021 | 299 | 0.502 (+0.001) | 1.5 |
| dosages, LD-pruned, heterozygote term | 4,281 | 526 | 0.498 (−0.002) | 2.6 |

Dosages remove a fifth of the discordant calls and raise the AUPRC of injected outliers by about 0.001 in 17 of 18 tests; pruning keeps that with a third fewer covariates (adopted). A heterozygote term for leads where every genotype class has ≥ 20 donors makes both worse: RPS26's discordant donors are far from their genotype group whatever its fitted level, so a better group fit only sharpens the contrast. Full table: `results/cis_encoding.csv`.

## Effect reach (3 Dec 2026)

`17_effect_reach.py`. A call in one cell type does not mean the effect is confined to it: the other cell types may lack the power to call it. Benchmark 2 knows the reach of each injection (seeds 0–2 of `07`), so it gives the pattern of tests that an effect of a given reach and fold change produces: the number of cell-type tests with p < 1e-3, whether they span more than one lineage, and how many tests the gene and donor can be tested in. Each detected (gene, donor) pair in the real data is described the same way, and the real patterns are fitted by EM as a mixture over (reach, fold change), up- and down-regulation separately. Pairs testable in fewer than 2 tests are left out. Validation: mixtures of known reach drawn from the last seed's injections and fitted with the others (RMSE of the shares 0.014 up, 0.032 down). 95 % bootstrap intervals over the real pairs and the injections.

| call set | pairs up / down | up: one / lineage / all | down: one / lineage / all |
|---|---|---|---|
| **passes all checks, without donors with ≥ 20 such calls** | 409 / 182 | **0.47** / 0.16 / 0.37 | 0.21 / 0.02 / **0.77** |
| without donors with ≥ 10 | 313 / 141 | 0.48 / 0.14 / 0.38 | 0.19 / 0.01 / 0.80 |
| without donors with ≥ 50 | 549 / 201 | 0.50 / 0.18 / 0.32 | 0.23 / 0.03 / 0.74 |
| all donors | 672 / 226 | 0.51 / 0.24 / 0.25 | 0.25 / 0.06 / 0.69 |
| all calls (no checks), without donors with ≥ 20 | 953 / 251 | 0.68 / 0.11 / 0.21 | 0.30 / 0.05 / 0.64 |

- **Detected down-regulations are mostly global.** That is where bulk calls 89 % (benchmark 2), so for loss of expression the cell-type tests add little on top of bulk in this cohort. Detected up-regulations split about evenly between one cell type and wider effects.
- **The shares are of detected pairs.** Cell-type-specific down-regulations are the hardest to detect at all (benchmark 1: 7–19 %), so they are under-represented here by construction; the mixture cannot say how many exist undetected.
- Without the checks, more pairs look cell-type-specific (up: 0.68): single-cell artifacts and rank-unstable calls sit in one test. Including the clonal donors moves up-regulations from "all" to "lineage" (their B-cell calls).

Full tables: `results/effect_reach.csv`, `effect_reach_fit.csv`, `effect_reach_validation.csv`.

## Aberrant donors (5 Dec 2026)

`20_aberrant_donors.py`. Donor-level flags from data the test already has, each a robust z (median / MAD over donors), |z| ≥ 4:

| flag | what | donors | genes with passing calls | calls |
|---|---|---|---|---|
| clonal B | log2 κ / λ (IGKC vs IGLC1, 2, 3, 7) in B naive + intermediate + memory, donors with ≥ 20 B cells | **19** | 671 | 1,096 |
| clonal T | log2 TRBC1 / TRBC2 in CD8 TEM, CD4 TEM, CD4 CTL, CD8 TCM or gdT (≥ 20 cells); a T-cell clone uses one of the two TCR β constant genes *(gen.: the basis of the clinical TRBC1 flow-cytometry assay)* | 7 | 32 | 70 |
| expansion | logit of a lineage's share of the donor's cells (T, NK, B, myeloid), positive z | 5 (all B) | 429 | 721 |
| interferon | mean log2 CPM of IFI6, ISG15, IFI44L, MX1, RSAD2, IFIT1, IFIT3, OAS1 in bulk, positive z | 24 | 44 | 99 |
| any of these (pre-test) | | **50** | 747 of 1,929 (39 %) | 1,265 of 4,021 (31 %) |
| burden (after the test) | ≥ 20 distinct genes with a passing call (genes, not calls: a germline effect called in 10 cell types is one gene) | 12 | 722 | 1,199 |

The 12 high-burden donors:

| donor | genes | flag | what the calls look like |
|---|---|---|---|
| 702_703, 793_794, 433_434, 351_352, 781_782, 226_227, 543_544, 499_500 | 30–200 | clonal B (4 also B expansion) | B-cell calls; 47–83 % B cells or a skewed κ / λ alone (543_544, 499_500: 24–37 % B cells) |
| 1068_1069 | 27 | clonal T (CD8 TEM, z −5.4) | 46 of 61 calls in CD8 TEM *(gen.: a CD8 T-cell clone, T-LGL-like; common at this age)* |
| 807_808 | 20 | interferon (z 7.6) | ISG15, IFI6, GBP1, EIF2AK2, PARP9, DDX60 across cell types: an acute interferon state |
| 436_437 | 31 | none | mostly bulk; VMA21 in every tested cell type (4.1–9.8×): a germline-looking effect. The bulk calls are secretory genes (SSR1, TRAM1, SEC61G, P4HB), and 38 % of the donor's UMIs are in plasmablasts (cohort median 0.8 %, highest of 981) *(gen.: a plasmablast expansion; the expansion flag uses cell shares, and 99 plasmablasts are 9 % of its cells)* |
| 813_814 | 26 | none | spread over CD4 TCM, NK and bulk; unexplained |

- **A causal gene would sit deeper in a flagged donor's list.** Of benchmark 1's injections that were called, 88 % rank in their donor's top 10 (all of the donor's p-values in 17 cell-type tests and bulk, other injections left out) in flagged donors (112 of 128, 95 % CI 81–93 %), 98 % in the rest (98–99 %); recall shows no detectable difference (35 %, CI 30–40 %, vs 38 %).
- **Clonal B is the flag that matters.** It holds 35 % of all genes with passing calls in 2 % of donors. The interferon flag rarely comes with many calls (median 1 gene; only 807_808, at z 7.6, floods): *(gen.: the SVD probably absorbs an interferon state unless it is extreme)*, so this flag annotates rather than excludes. A first version on log shares (each tested cell type and lineage, both directions) flagged 54 donors at the same threshold, most with no calls, and named "T lineage depleted" for every B expansion: not used.
- **Aberrant donors also change the reference.** Re-run without the 50 flagged donors, the other donors' calls go from 2,752 to 2,875 (92 % of the old calls kept), most of the gain in the B-cell tests (B memory 124 → 145, B intermediate 110 → 132, B naive 109 → 121). Whether the new calls are real needs injected outliers (next steps). Full tables: `results/aberrant_donors.csv`, `aberrant_summary.csv`, `aberrant_refit.csv`.
- Donors with > 10 % foreign cells (7) and the genotype-mismatch candidate 814_815 (15 genes) stay QC flags of their own (columns in `aberrant_donors.csv`).

## Low counts (5–6 Dec 2026)

`21_detectability.py` and `22_shared_factors.py`, all 17 cell-type tests (pilots on two cell types each agreed).

**Ceiling.** From the clean fit (expected count μ and dispersion θ of every gene × donor), the smallest p-value an event can reach against the donor's most lenient BY threshold (rank 1: 0.05 / (m · H_m) for m tested genes). Below it no method calls the event with this many genes tested. Gene filter lowered to ≥ 2 UMIs in ≥ 25 % of donors; share of gene × donor entries where the event is callable, genes counted once per test:

| gene mean (UMIs) | genes | median μ | complete loss | half loss | 5-fold gain |
|---|---|---|---|---|---|
| < 1 | 576 | 0.6 | 0 | 0 | 0 |
| 1–2 | 30,752 | 0.9 | 0 | 0 | 0 |
| 2–5 | 35,611 | 1.9 | 0 | 0 | 0.07 |
| 5–10 | 19,450 | 4.6 | 0.03 | 0 | 0.62 |
| 10–20 | 12,945 | 9.5 | 0.26 | 0 | 0.92 |
| 20–50 | 9,122 | 21 | 0.67 | 0.01 | 0.98 |
| 50–100 | 3,151 | 49 | 0.92 | 0.14 | 0.99 |
| > 100 | 3,894 | 216 | 0.99 | 0.64 | 1.00 |

**Per tested gene, no trend with the cell type's size.** Within the genes that pass the default filter, a complete loss is callable in 39–56 % of entries per test with no trend in test size (CD4 TCM, 6,793 genes, and NK_CD56bright, 366, both 56 %; CD14 Mono and CD8 Naive 39 %), a half loss in 7–17 %, highest in the small tests (NK_CD56bright 17 %, MAIT 15 %, CD8 TEM 7 %), a 5-fold gain in 83–99 %: the filter keeps only the well-covered genes of a rare cell type, and its BY family is small. What rare cell types lack is genes, not power per gene.

**Recall** of injected fold changes (round(f × count), entries with ≥ 1 UMI, ~1,500 per test) follows the ceiling: a complete loss is called in 22 % of genes with means of 10–20, 56 % at 20–50, 88 % at 50–100 and 98 % above 100; a 0.2-fold drop in 25 / 56 / 92 % of the last three bins; a 0.5-fold drop only above 100 (47 %). A 5-fold gain is called from low means (14–37 % below 5 UMIs, 62 % at 5–10).

**A lower gene filter adds untestable genes and costs the testable ones.** The tests go from 366–6,793 to 2,829–11,729 genes, nearly all added genes with means of 1–5, where only a 5-fold gain can ever be called. The added genes are worse calibrated (excess of p < 1e-4 median 4.9×, range 2.4–9.3×, against 2.2× for the default genes), and the larger BY family costs the default genes 1–4 points of recall (complete loss 0.64 → 0.61, 2-fold gain 0.38 → 0.35).

**Shared donor factors** (`22`; injections as in 12 with seed 3): 10 or 30 factors from bulk or from the four deepest cell types stacked (CD4 TCM, CD4 Naive, CD8 TEM, NK), as covariates of the expectation. Added to each test's own SVD at the selected rank they change AUPRC by −0.010 to +0.010 in 16 of 17 tests (mean −0.001 with bulk factors, +0.003 with deep ones; the 8 smallest tests ±0.001); replacing the own SVD costs 0.04–0.05. The exception is CD8 TEM with deep factors: AUPRC 0.467 → 0.555, false calls per donor 1.5 → 0.3. CD8 TEM is one of the four source cell types, so this is a better expectation for a deep cell type, not information carried to a rare one *(gen.: its own rank-20 SVD misses structure the stacked factors capture; worth a look, with clonal CD8 expansions in mind)*. NK makes 3.7 false calls per donor in every configuration of this injection set (not explored).

So the low-count problem is a counting limit: at pseudobulk depth a loss of expression is callable only in genes with tens of UMIs per donor and cell type, whatever the gene filter, and shared donor factors barely move it (±0.01 AUPRC). The ceiling is computed from the fitted dispersion, so a model with less dispersion would raise it somewhat. What would move it is depth (more cells per donor, deeper sequencing) or fewer tests per donor (a smaller BY family, e.g. a candidate-gene list).

## Reference size (6 Dec 2026)

`23_reference_size.py`. A clinic tests a patient against a reference sequenced the same way. Random subsets of N donors (3 draws, 1 at 981) stand in for references: gene filter re-applied, rank min(selected, N / 3) (bulk: Gavish–Donoho capped at N / 3), genotypes in the expectation, benchmark 1's injection scheme within each subset (200 per test). Mean of 6 tests (CD4 Naive, NK, CD14 Mono, B naive, MAIT, bulk):

| reference donors | 25 | 50 | 100 | 200 | 400 | 981 |
|---|---|---|---|---|---|---|
| recall | 0.22 | 0.25 | 0.30 | 0.34 | 0.37 | 0.37 |
| clean calls per donor | 1.76 | 0.77 | 0.60 | 0.45 | 0.48 | 0.42 |
| excess of p < 1e-4 | 10.1× | 6.0× | 4.4× | 3.2× | 3.1× | 2.7× |

Recall by test at 25 / 100 / 200 / 981 donors: CD4 Naive 0.23 / 0.37 / 0.37 / 0.41, CD14 Mono 0.28 / 0.32 / 0.35 / 0.44, B naive 0.21 / 0.32 / 0.32 / 0.39, bulk 0.22 / 0.32 / 0.37 / 0.41, NK 0.20 / 0.22 / 0.30 / 0.25, MAIT 0.16 / 0.23 / 0.30 / 0.29. Full table: `results/reference_size.csv`.

- **About 200 donors get about 90 % of the recall** (0.34 of 0.37: 92 %, 95 % CI 83–102 %, bootstrap over draws and injections, `25`); below 100 recall falls and calibration collapses (at 25 donors 10× too many p < 1e-4 and 1.8 clean calls per donor, 3.9 in bulk).
- **Rare cell types need a larger reference:** only donors with ≥ 5 cells of the type enter its test, so a reference of 200 gives 109 MAIT donors and 164 CD14 Mono donors.
- The single draw at 981 is noisy (200 injections; NK 0.25 against 0.33 at 400, where three draws vary by 0.01–0.09).
- *(gen.)* A same-protocol single-cell reference of a few hundred donors is a large investment for one clinic: a shared reference, or batch-robust expectations that let a patient be tested against OneK1K-like public data, would be the thesis-relevant problem.

## OUTRIDER on cell types (5–6 Dec 2026)

`24_outrider_check.py` and `R/outrider.R` (OUTRIDER 1.24 from lr-outlier's R library). Benchmark 1's injections are rebuilt with its seed (checked against `results/bench/truth.parquet`) and both clean and injected matrices go through OUTRIDER, at its own encoding dimension (estimateBestQ) and at the rank selected for the NB test (12).

| test | method | q | recall | up | down | AUPRC | false calls / donor | clean calls / donor | excess p < 1e-4 |
|---|---|---|---|---|---|---|---|---|---|
| MAIT (511 genes, 557 donors) | OUTRIDER, own q | 93 | 0.09 | 0.12 | 0.07 | 0.20 | 0.02 | 0.03 | 0.9 |
| | OUTRIDER, selected q | 10 | **0.39** | 0.64 | 0.15 | **0.50** | 0.08 | 0.07 | 2.4 |
| | NB-SVD + eQTL (the test) | 10 | 0.36 | 0.65 | 0.10 | 0.46 | 0.07 | 0.08 | 3.4 |
| | NB-SVD | 10 | 0.34 | 0.62 | 0.08 | 0.44 | 0.10 | 0.11 | 3.5 |
| CD14 Mono (2,196 genes, 810 donors) | OUTRIDER, own q | 133 | 0.27 | 0.34 | 0.18 | 0.34 | 0.06 | 0.06 | 0.7 |
| | OUTRIDER, selected q | 20 | **0.46** | 0.69 | 0.20 | **0.54** | 0.08 | 0.07 | 1.5 |
| | NB-SVD + eQTL (the test) | 20 | **0.46** | 0.69 | 0.19 | 0.49 | 0.11 | 0.10 | 1.9 |
| | NB-SVD | 20 | 0.45 | 0.68 | 0.17 | 0.48 | 0.11 | 0.11 | 1.9 |
| CD4 Naive (6,118 genes, 981 donors) | OUTRIDER, selected q | 20 | **0.44** | 0.69 | 0.18 | **0.31** | 0.22 | 0.21 | 1.4 |
| | NB-SVD + eQTL (the test) | 20 | 0.43 | 0.68 | 0.16 | **0.31** | 0.28 | 0.28 | 1.8 |
| | NB-SVD | 20 | 0.42 | 0.68 | 0.15 | 0.30 | 0.25 | 0.25 | 1.8 |

- **OUTRIDER's own rank overshoots and absorbs the outliers**, like Gavish–Donoho (12): calibrated but nearly blind. OUTRIDER's own `findEncodingDim` (injected-outlier recovery) is the fair setting, and that is what "selected q" approximates.
- **At the same rank OUTRIDER ranks injected outliers better in MAIT and CD14 Mono and is detectably worse on no measure** (OUTRIDER minus the stand-in, 95 % CI from a paired bootstrap over donors, `25`):

  | | MAIT | CD14 Mono | CD4 Naive |
  |---|---|---|---|
  | AUPRC | **+0.039** (0.022, 0.062) | **+0.046** (0.027, 0.064) | +0.007 (−0.008, 0.023) |
  | recall | +0.023 (0.000, 0.047) | +0.003 (−0.019, 0.026) | +0.015 (0.000, 0.031) |
  | recall, down | **+0.053** (0.022, 0.088) | +0.011 (−0.022, 0.046) | +0.026 (0.000, 0.054) |
  | false calls per donor | +0.005 (−0.020, 0.036) | **−0.031** (−0.054, −0.009) | **−0.062** (−0.107, −0.026) |
  | clean calls per donor | −0.005 (−0.031, 0.020) | **−0.033** (−0.056, −0.011) | **−0.065** (−0.109, −0.029) |

  Bold: CI excludes 0. Recall shows no detectable difference in any test (CIs include or reach 0; McNemar p 0.09, 1, 0.15); OUTRIDER has fewer small p-values on clean data in all three (excess 2.4 vs 3.4, 1.5 vs 1.9, 1.4 vs 1.8; no CI). Its autoencoder is fitted on the NB likelihood, the stand-in's SVD on log counts. The clean call sets overlap 34–43 % (Jaccard) in MAIT and CD14 Mono, 53–69 % in CD4 Naive.
- AUPRC is lower in CD4 Naive for every method because its 400 injections sit among 6 M gene × donor entries, against 0.3 M in MAIT; compare methods within a test, not across tests *(gen.)*.
- **CD4 Naive:** OUTRIDER's fit stops in a decoder update of its autoencoder with `L-BFGS-B needs finite values of 'fn'` for one gene (RPL15) of the 6,118, in the clean and the injected matrix; the same gene fits in a 600-gene subset. `R/outrider.R` drops a gene that fails this way, refits (at most 5 times) and writes it to `dropped.txt`; such genes count as not called (column `genes_dropped`). Here RPL15 was the only one, and none of the 400 injections fell on it. OUTRIDER's own rank was not run for CD4 Naive (estimateBestQ ~2 h).
- Run time on this Mac per fit: MAIT 1 min (q = 10) and 3 min (q = 93), CD14 Mono 3–3.5 min (q = 20) and 10–12 min (q = 133), CD4 Naive 9–16 min (q = 20, each with one failed attempt and a refit).

## What open data cannot close

- **Patients.** OneK1K donors are healthy. Two web searches (5 Dec 2026) found no open PBMC scRNA-seq with raw counts from patients with a known causal gene; the closest are a study of stimulated PBMCs from OAS–RNase L-deficient children (accession not found) and GSE277638 (EBV-stimulated PBMCs including some patients with inborn errors of immunity). A patient sequenced in another study also differs from OneK1K by a batch effect larger than most outliers, so a patient needs a reference sequenced the same way (17 sizes it) or a batch-robust reference. Patient single-cell data would have to come from a clinical collaboration.
- **Rare variants.** TenK10K phase 1 (1,925 donors, WGS plus PBMC scRNA-seq) is on EGA under controlled access (DAC EGAC50000000931, UNSW); a request goes through an institution. AlphaGenome 2 (13) found no evidence that low-frequency variants near the gene explain the calls.

## Next steps

1. **Genotype-discordant calls:** the remaining 299 sit where a donor looks like another genotype group of the lead. Phased haplotypes or the fine-mapped credible set instead of lead variants may resolve some; for the rest, WGS (TenK10K) decides whether a rare variant undoes the eQTL.
2. **Aberrant donors (15):** test flagged donors against a reference fitted without them (project them onto its factors) and check with injected outliers whether the extra calls of the cleaner reference are real. Add an expansion flag on UMI shares that includes plasmablasts (436_437: 38 % of UMIs; 639_640: 24 %). Look at 813_814.
3. **Low counts (16):** done; the ceiling holds over all 17 tests. The levers are depth and smaller BY families (candidate-gene lists per patient), not a lower gene filter or shared factors. Look at why CD8 TEM's own expectation gains from the stacked factors.
4. **Clinic (17, 18):** OUTRIDER at a selected rank ranks injected outliers better in MAIT and CD14 Mono and is detectably worse nowhere (recall: no detectable difference): use it (or fit the expectation on the NB likelihood) for the cell-type tests, with the rank still picked by injected-outlier recovery. A reference of ~200 same-protocol donors gets most of the recall; batch-robust expectations would lift that requirement.
5. **Rare variants and patients:** TenK10K WGS access for the GTEx-style rare-variant check; patient scRNA-seq with known causal genes, sequenced with a matching reference. Both need a lab and a data-access agreement.
6. ~~Why is a donor an outlier?~~ Done (13): no evidence that low-frequency variants within ±10 kb explain the calls.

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
| `04_outlier_table.py` | real-data outliers (p < 1e-3) with direction, the genotype-discordant and rank-stable flags, per cell type and bulk, ~11 min | `data/outliers/outliers.parquet`, `tested.parquet` |
| `05_genotype_enrichment.py` | minor alleles near outlier genes vs non-outlier donors, by MAF bin; first run reads 9,326 gene windows from the 12.7 GB VCF (~13 min, cached; later runs read only genes not in the cache) | `results/genotype_enrichment.csv`, `results/logs/05_genotype_enrichment.log` |
| `06_eqtl_adjusted.py` | the 05 statistic in genes without known OneK1K eQTLs, and matched on lead-eQTL genotypes; needs the eQTL Catalogue r7 credible sets QTD000606–629 in `data/raw/eqtl/`, ~5 min | `results/eqtl_adjusted.csv`, `results/logs/06_eqtl_adjusted.log` |
| `07_global_outliers.py` | benchmark 2: one-cell-type, lineage and global injections (fold changes), cell-type tests pooled per donor vs bulk; needs `results/bench/` from 02, ~5 min | `results/global_vs_celltype.csv`, `global_clean_calls.csv`, `bench_global/`, `results/logs/07_global_outliers.log` |
| `08_cell_markers.py` | per-cell counts of the sex genes and some cell-type markers, streamed, ~1 min | `data/ambient/cells.parquet` |
| `09_ambient.py` | male-like female cells (doublets, misassigned cells), foreign-cell share per donor vs calls, ambient fraction per pool and cell type | `results/ambient_donors.csv`, `ambient_cell_types.csv`, `results/logs/09_ambient.log` |
| `10_top_cell.py` | share of each cell-type call in its top cell, the call without it, and the single-cell filter (`single_cell`); streams the h5ad, ~4 min | `results/top_cell_calls.csv`, `results/logs/10_top_cell.log` |
| `11_top_cell_matrix.py` | largest single-cell count per donor × cell-type group and gene, streamed, ~4 min | `data/pseudobulk/top_cell.npz` |
| `12_rank_selection.py` | SVD rank per test by AUPRC of a separate set of injected outliers, q grid 2–200, ~40 min | `results/rank_selection.csv`, `results/logs/12_rank_selection.log` |
| `13_rank_stability.py` | real-data calls at the selected rank vs its grid neighbours and Gavish–Donoho, ~12 min | `results/rank_stability.csv`, `results/logs/13_rank_stability.log` |
| `14_eqtl_leads.py` | up to 3 lead-eQTL variants per tested (cell type, gene) and their genotypes, ~1 min | `data/genotypes/eqtl_leads.parquet`, `eqtl_dosages.npz` |
| `16_cis_encoding.py` | hard calls vs dosages, LD pruning and a heterozygote term for the genotype covariates: calls, genotype-discordant calls, AUPRC of separately injected outliers, ~40 min | `results/cis_encoding.csv`, `results/logs/16_cis_encoding.log` |
| `17_effect_reach.py` | reach of detected outliers (one cell type, lineage, all) as an EM mixture over benchmark 2's injection patterns; validation on held-out seeds, bootstrap intervals; needs `07` seeds 0–2 (`--seed`) | `results/effect_reach.csv`, `effect_reach_fit.csv`, `effect_reach_validation.csv` |
| `15_genotype_mismatch.py` | per-donor agreement of expression with genotypes over the 200 strongest eQTL genes, 3 cell types | `results/genotype_mismatch.csv`, `results/logs/15_genotype_mismatch.log` |
| `18_alphagenome_scores.py` | AlphaGenome 2 scores (Gayoso 2026, API; key in `ALPHA_GENOME_API_KEY` or `~/.config/alphagenome/api_key`) for the 1–5 % variants an outlier donor carries within gene ±10 kb, plus 2 matched non-carried controls per call, in the called cell type's reference condition; primary call set of 17. `--dry-run` counts jobs (980 calls, 5,427 jobs; ~40 min at ~140 jobs / min), `--conditions` writes the cell-type → condition proposal, `--limit` pilots; resumes. `--eqtl`: calibration set, fine-mapped OneK1K eQTLs (PIP > 0.9, ≤ 30 per cell type, 367 jobs with a condition) | `data/alphagenome/`, `results/alphagenome_conditions.csv` |
| `19_alphagenome_analysis.py` | reads 18 (10x 3′ track): eQTL sign check; per call, strongest carried vs control |effect| on the called gene (paired Wilcoxon); minor-allele sign vs call direction | `results/alphagenome_eqtl_sign.csv`, `alphagenome_calls.csv`, `alphagenome_summary.csv` |
| `20_aberrant_donors.py` | donor flags (κ / λ, TRBC1 / TRBC2, lineage expansion, interferon score, gene burden), benchmark 1's injections by flag and their rank in the donor's list, ~20 s; `--refit`: clean tests without the flagged donors, ~5 min | `results/aberrant_donors.csv`, `aberrant_summary.csv`, `aberrant_refit.csv` |
| `21_detectability.py` | detectability ceiling of complete loss, half loss and 5-fold gain from the fitted μ and θ; fold changes injected by gene mean count with a lower gene filter (`--low-umis 2`); calibration of the added genes; `--tests` for a subset, ~40 min for all 17 | `results/detectability.csv`, `detectability_ceiling.csv`, `low_counts_calibration.csv` |
| `22_shared_factors.py` | donor factors from bulk or the four deepest cell types as covariates of the expectation (`nb_expression(shared=…)`), AUPRC on injected outliers (seed 3), ~25 min | `results/shared_factors.csv` |
| `23_reference_size.py` | random references of 25–981 donors, recall and clean calls per donor, ~15 min | `results/reference_size.csv` |
| `24_outrider_check.py` | OUTRIDER (`R/outrider.R`, Bioconductor install in `~/R/library-4.4`) on benchmark 1's clean and injected matrices at its own and the selected rank, vs NB-SVD; `--runs test:q,…`, `--compare-only`; a gene on which OUTRIDER's fit fails is dropped and refit (`dropped.txt`); ~1.5 h for the default runs | `data/outrider/`, `results/outrider_check.csv` |
| `25_claim_intervals.py` | 95 % intervals for the comparisons this README states (paired bootstrap over donors, Clopper–Pearson, Fisher z); see `docs/claims_audit.md`, ~1 min | `results/claim_intervals.csv` |
| 02 / 04 / 07 `--no-eqtl`, 05 / 06 `--suffix _noeqtl` | the tests without lead-eQTL genotypes, and the genotype analyses of their calls (comparison) | `*_noeqtl` files |
| 02 / 04 / 07 `--gd` | the same tests at Gavish–Donoho ranks everywhere (comparison) | `*_gd` files next to the default ones |
| 02 / 04 / 07 `--trim --gd --no-eqtl` | the same tests on counts minus their top cell, at Gavish–Donoho ranks without genotypes (comparison only, not adopted) | `*_trim_gd_noeqtl` files |

Methods (`src/sc_outlier/methods.py`) are adapted from lr-outlier: NB with SVD expectation (rank per cell type from 12, Gavish–Donoho in bulk; lead-eQTL genotypes as covariates; at least 0.1 × size factor) and leave-one-out dispersion, BY calls per donor; pooled BY across cell-type tests per donor.

## License and data

Code: MIT (see `LICENSE`). No raw data is in the repository; the scripts download it. Results files are derived from:

- **OneK1K** (Yazar et al. 2022, *Science*): UMI counts from CELLxGENE, imputed genotypes from Zenodo 7619796 (CC-BY 4.0).
- **AlphaGenome** (`results/alphagenome_*.csv`): scores from the AlphaGenome API (Gayoso et al. 2026, bioRxiv, doi:10.64898/2026.11.11.765857), for non-commercial use only under the AlphaGenome Terms of Service; not to be used to train other models.
