# Claims audit (12 Dec 2026)

Every claim in `README.md` (At a glance, the experiment table, the bold lead-ins of each section, What open data
cannot close, Next steps) checked against its result file and its interval. Same rules as the ProtPred2 audit of
9 Dec 2026, adapted: this project has no pre-registered rules, so the verdict comes from the 95 % interval, and a
comparison stated without one got one (`scripts/25_claim_intervals.py` → `results/claim_intervals.csv`).

## Wording rules

| Result | Say | Never say |
|---|---|---|
| CI excludes 0 | "X beats Y (+0.04, CI 0.02–0.06)", "holds" | "clearly", "always", "proves" |
| CI includes or reaches 0 | "no evidence of a difference", "no detectable …" | "equal", "matches", "the same", "does not …", "none", "nothing", "no effect" |
| A share with a CI | its range; "most" only if the whole CI is above half; "about half" | "all", "none", "invisible", unless the CI reaches that bound |
| No interval computed | the numbers, and say the interval is missing | a verdict word ("removes most", "a little better") |
| Analogy or interpretation | "resembles", "consistent with", *(gen.)* | "matches", "explains" |

Compression (At a glance, the experiment table, vault notes, decks) keeps the qualifiers and the interval. A method
comparison needs a paired interval before it says "better" (pattern: `25`, bootstrap over donors).

## Number errors (5)

| Where | Old | Correct | Source |
|---|---|---|---|
| At a glance | bulk calls down-regulation "≤ 0.2 % in every cell type" | 0.1 % overall (3 of 3,344), at most **1.1 %** in one cell type (CD14 Mono, 2 of 183), none in 15 of 17 | `bulk_vs_celltype.csv`, `claim_intervals.csv` |
| At a glance, exp. 7, SVD rank | selected ranks "10–30", "20–30 in the large cell types" | **10–45**: CD4 TEM's best rank is 45 | `rank_selection.csv` |
| Genotype-aware expectation | bulk clean calls with genotypes "1.27 → 1.47 per donor" | **1.43** (the table above it already said 1.43) | `clean_calls.csv` |
| At a glance, exp. 4 | the expectation floor removed "no injected outliers" | almost none: the section itself reports 0.3 points of down-regulation recall lost at z = −4 | README, Y genes section |
| Exp. 18 row, OUTRIDER section | OUTRIDER has "fewer false calls … in all three" | not in MAIT: 0.075 vs 0.070 per donor (+0.005, CI −0.020 to 0.036) | `outrider_check.csv`, `claim_intervals.csv` |

Also updated: the male-cell share vs calls correlation is **−0.02** (CI −0.10 to 0.06) with the current calls; the
README's −0.01 came from an earlier call set.

## Wording beyond the evidence

| Where | Old | New | Why |
|---|---|---|---|
| At a glance, exp. 18 row (result and role), OUTRIDER section, Next steps 4 | OUTRIDER "is a little better", "matches or beats", "equal or a little better", "equal or better … in all three" | AUPRC higher in MAIT (+0.039, CI 0.022–0.062) and CD14 Mono (+0.046, CI 0.027–0.064), no evidence in CD4 Naive (+0.007, CI −0.008 to 0.023); recall: no detectable difference in any of the three; "detectably worse on no measure" | paired bootstrap: recall CIs (0.000, 0.047), (−0.019, 0.026), (0.000, 0.031); McNemar p 0.09, 1, 0.15 |
| At a glance | "Bulk adds nothing the cell-type tests miss (< 0.1 %)" | "Bulk calls 3 of the 6,800 injections that the cell-type test misses" | "nothing" is absolute; 3 of 6,800 (CI 0.01–0.13 %) |
| At a glance | "Down-regulation is invisible in bulk" | "Bulk calls almost no down-regulation confined to one cell type" | 0.1 % (CI 0.02–0.26 %), not 0 |
| At a glance, exp. 5 row, Foreign RNA section | "Ambient RNA and other donors' cells hardly drive calls", "contaminated donors get no more calls", "none of it drives calls", "Foreign cells hardly drive calls" | "No detectable link between foreign RNA and calls"; with genotypes in the expectation the two most contaminated women do get calls (25 and 7) | Spearman −0.02 (CI −0.10 to 0.06) is "no evidence"; the README's own section says 869_870 and 823_824 get calls with genotypes |
| At a glance, exp. 5 row | "Ambient RNA is ≤ 7 % per pool (median)" | "at most ~7 % in the median pool (upper bound; 4–16 % across pools)" | read as a cap on every pool; the range reaches 15.5 % |
| At a glance, Genotype-aware expectation | "remove most of the common-variant calls", "removes most of the common-eQTL signal at no cost in recall" | "shrink the eQTL-driven signal … and gain a point of recall (+1.1, CI 0.8–1.5)" | the paired change in enrichment has no CI (8.4×, CI 2.3–16, → 1.7×, CI 0.3–3.8); the residual 1.25 (1.03–1.50) is still above 1; the measure is enrichment, not a count of calls |
| Exp. 10 row, genotype section, data paragraph | "Known eQTLs explain most of it", "Mostly known eQTLs … it largely disappears", "nothing at 10–25 %", "none for under-expression", "most of it is gone" | "much of it"; matching removes the homozygous signal (14× → 0.3×) and shrinks the 1–5 % excess (2.39 → 1.57, CI 1.16–2.00, still above 1); "no evidence of enrichment" at 10–25 % and for under-expression | the residual 1–5 % enrichment holds; about 60 % of the excess removed by point estimate, no CI for the share |
| Exp. 9 row, genotype section | enrichment "absent with another gene's window" | "not seen with another gene's window (0.83–1.16 across re-runs)" | this run's control is 0.83 (0.71–0.97), off 1 in the other direction |
| At a glance | "Open genotypes contain no rare variants" | "start at MAF 1 %: no variant below it in 38,508 sampled records" | a sample of byte ranges, not the whole file |
| At a glance, exp. 13 row (result and role), What open data cannot close, Next steps 6 | AlphaGenome 2 "does not explain the calls", carried variants "look like" controls, "carried = control", "don't predict the call's direction", "no sign agreement", "do not explain" | "no evidence that …"; carried > control in 48 % (CI 43–53 %), sign agreement 35 % (CI 22–50 %, nominal p = 0.049 at one of several thresholds) | a test that finds nothing is "no evidence", not "does not"; the causes list ("rarer, farther away, or not genetic") is now possibilities |
| At a glance | "Detected up-regulations are half cell-type-specific" | "About half the detected up-regulations are cell-type-specific; most detected down-regulations are global" | 47 % (42–53 %); "most" holds for down, 77 % (64–84 %) |
| At a glance, exp. 15 row | the flags "explain 10 of the 12" high-burden donors | "cover 10 of the 12" | co-occurrence, not a tested explanation |
| At a glance | complete loss callable "almost always above 50" UMIs | "in 92–99 % above 50" | 92 % at 50–100 is not "almost always" |
| At a glance, Low counts section | "Per tested gene the rare cell types are not worse" | "no trend with the cell type's size (complete loss 39–56 % in every test)" | a no-difference claim with no test; the numbers show no trend |
| Exp. 16 row, Low counts section | binding constraint is counting noise, "not the gene filter or the expectation"; "whatever the filter or the expectation" | "not the gene filter; shared donor factors barely lift it (±0.01 AUPRC in 16 of 17 tests)"; the ceiling depends on the fitted dispersion | only shared factors were tested as a change of the expectation; a different model (OUTRIDER, exp. 18) changes AUPRC by up to 0.05 |
| Aberrant donors section | "Aberrant donors also blunt the reference" | "change the reference" (exp. 15 row: "whether real is untested") | 4 % more calls without them, but the section says whether the new calls are real needs injected outliers |
| Genotype section | "The pattern matches GTEx's rare-variant result" | "resembles" | an analogy |
| Encoding section | dosages "help injected-outlier recovery a little" | "raise the AUPRC … by about 0.001 in 17 of 18 tests" | +0.001 needs its number |
| Y genes section | "Injected recall does not change" | "barely changes" | the same sentence gives the 0.3-point loss |
| SVD rank section | "For bulk the lower rank gains nothing" | "gains no recall (0.038 → 0.039)" | number added |
| At a glance | "calibration keeps improving" | "still improves up to the full cohort (… 3.2× at 200, 2.7× at 981, one draw)" | the 981 point is one draw |

## Intervals added

From `results/claim_intervals.csv` (paired bootstrap over donors unless noted):

- Benchmark 1: recall 0.375 (0.364–0.387) vs bulk 0.039 (0.035–0.044), Clopper–Pearson; difference 0.336 (0.324–0.348).
- Benchmark 2, global effects, bulk minus pooled cell-type tests: up +0.041 (0.024–0.059), down +0.208 (0.172–0.244).
  "For up-regulation the two are close" now says bulk is ahead there too.
- Genotype-aware expectation: recall +0.011 (0.008–0.015); 115 injections gained, 38 lost.
- SVD rank: +0.022 recall, **unpaired** 95 % CI 0.006–0.038 (conservative; the Gavish–Donoho run's per-injection
  calls were not kept).
- Aberrant donors: top-10 rank 88 % (81–93 %) vs 98 % (98–99 %); recall 35 % (30–40 %) vs 38 % (37–39 %).
- Reference size: recall at 200 donors = 92 % of 981 (83–102 %); 100 donors 81 % (73–89 %); 400 donors 101 % (91–112 %).
- OUTRIDER vs NB-SVD + eQTL: AUPRC, recall, down-regulation recall, false and clean calls per donor, per test (table in
  the README's OUTRIDER section).

## Checked and kept

Benchmark 1's headline (38 % vs 4 %) and the share-of-UMIs table (0.1 % below 1 %, 33 % above 20 %, CIs in
`claim_intervals.csv`); benchmark 2's complementarity; the clonal B-cell donors (descriptive, labelled unplanned and
*(gen.)*); the Y-gene cause; 173 of 2,614 calls on one cell; 57 % of cell-type calls pass all three checks and 67 %
are rank-stable (recomputed from `outliers.parquet` and `top_cell_calls.csv`); 299 of 4,021 genotype-discordant;
Gavish–Donoho above the selected rank in all 18 tests; effect reach (own bootstrap intervals); "no donor is clearly a
sample swap" (hedged); the reference-size numbers.

Not re-derived: the tables of the genotype enrichment (05 / 06), detectability (21), shared factors (22) and
effect reach (17) were taken as written in their CSVs; only the claims built on them were checked. The paired
change in genotype enrichment with and without genotypes in the expectation has no interval (it would need 05 to
bootstrap both call sets together).
