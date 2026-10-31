"""Project paths. Raw downloads and derived matrices live in data/ (gitignored)."""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RAW = DATA / "raw"
RESULTS = ROOT / "results"

# OneK1K (Yazar 2022, Science): 1.25 M PBMCs, 981 donors, 10x 3' v2; raw UMI counts in X. CELLxGENE dataset
# 81d84489-bff9-4fb6-b0ee-78348126eada (sha256 8aacc5bf..., as in theislab/cellink's onek1k.yaml)
ONEK1K_H5AD = RAW / "onek1k/onek1k_cellxgene.h5ad"
# Imputed genotypes (Zenodo 7619796, CC-BY 4.0, 12.7 GB): MAF >= 1 % only (scripts/00_genotype_check.py)
ONEK1K_VCF_URL = "https://zenodo.org/records/7619796/files/OneK1K.noGP.vcf.gz?download=1"
ONEK1K_VCF = RAW / "genotypes/OneK1K.noGP.vcf.gz"
PSEUDOBULK = DATA / "pseudobulk"


def genotype_id(donor):
    """CELLxGENE donor "A_B" -> VCF sample "OneK1K_B" (checked by expression matching, scripts/03_donor_mapping.py)."""
    return "OneK1K_" + donor.split("_")[1]


RANK_GRID = [2, 5, 10, 20, 30, 45, 60, 80, 100, 130, 160, 200]  # SVD ranks tried in scripts/12_rank_selection.py


def neighbour_ranks(q):
    """The ranks next to q in RANK_GRID (the call-stability check of scripts/13_rank_stability.py and 04)."""
    k = RANK_GRID.index(q)
    return RANK_GRID[max(k - 1, 0)], RANK_GRID[min(k + 1, len(RANK_GRID) - 1)]


def svd_ranks():
    """SVD rank per cell-type test, chosen by recovery of injected outliers (scripts/12_rank_selection.py).

    Bulk is not in the dict: it keeps the Gavish-Donoho rank (nb_expression's q="auto"), as the lower rank gained
    no recall there and made more calls.
    """
    r = pd.read_csv(RESULTS / "rank_selection.csv")
    return r[r.best & (r.test != "bulk")].drop_duplicates("test").set_index("test").q.to_dict()


def pseudobulk_files():
    """counts.npz (group x gene, sparse), groups.parquet (donor, cell_type, n_cells, umis), genes.parquet, donors.parquet;
    top_cell.npz (group x gene, the largest single-cell count; scripts/11_top_cell_matrix.py)."""
    return {k: PSEUDOBULK / f for k, f in
            [("counts", "counts.npz"), ("groups", "groups.parquet"), ("genes", "genes.parquet"), ("donors", "donors.parquet"),
             ("top_cell", "top_cell.npz")]}
