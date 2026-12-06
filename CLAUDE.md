# sc-outlier

Aberrant expression per cell type from single-cell RNA-seq, pseudobulk outliers vs bulk (independent prototype for a posted Gagneur-lab thesis topic; companion of the private `lr-outlier`). Results and the experiment table live in `README.md`.

- **Interpreter:** `.venv/bin/python` (3.11). Package `src/sc_outlier/` (editable install); deps include anndata, h5py, cyvcf2.
- **Pipeline:** `scripts/00`–`24`, run from the project root (`01_pseudobulk.py` first; `02` benchmark 1, `07` benchmark 2, `14`/`16` genotype-aware expectation, `20`–`24` the open gaps; `R/outrider.R` for `24`). Shared matrix loading for 20+ in `src/sc_outlier/data.py`.
- **Data:** `data/raw/onek1k/` (4.4 GB h5ad), `data/raw/genotypes/`, `data/raw/eqtl/`; derived `data/pseudobulk/`, `data/outliers/`, `data/ambient/`. 17 GB in total, gitignored, never in the vault. `results/bench*/` per benchmark variant; parquet matrices gitignored.
- **Gitignored:** `data/`, `.venv/`, `results/**/*.parquet`. Commit and push only when asked.
- No unit tests; check a change by re-running the affected benchmark and comparing with the numbers in the README.
