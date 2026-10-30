"""Map CELLxGENE donor IDs ("691_692") to genotype IDs ("OneK1K_N") by matching CD4 Naive expression profiles.

The eQTL Catalogue's OneK1K CD4 Naive phenotype matrix (Zenodo 7619796) is keyed by ind_N, and its sample
metadata maps ind_N to the VCF sample OneK1K_N with sex. Its values are normalised, not counts, so both sides are
log-CPM'd / z-scored per gene over shared genes and donors are assigned one-to-one to ind_N maximising total Pearson
r (a plain argmax piles unmatched donors onto one near-average "hub" sample). A match is trusted when its r stands
clear of the donor's runner-up and the sexes agree.

Writes data/genotypes/donor_map.parquet (donor, sample_id, genotype_id, r, r_second, sex_ok).
Usage: python scripts/03_donor_mapping.py
"""
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import linear_sum_assignment

from sc_outlier.paths import DATA, RAW, genotype_id, pseudobulk_files

GT = RAW / "genotypes"
MIN_CELLS = 20


def zscore(m):
    return (m - m.mean(0)) / m.std(0)


def main():
    pf = pseudobulk_files()
    counts = sparse.load_npz(pf["counts"]).tocsr()
    groups, genes, donors = (pd.read_parquet(pf[k]) for k in ("groups", "genes", "donors"))
    sel = ((groups.cell_type == "CD4 Naive") & (groups.n_cells >= MIN_CELLS)).to_numpy()
    ours = pd.DataFrame(counts[sel].toarray(), index=groups.donor[sel].to_numpy(), columns=genes.gene_id)

    theirs = pd.read_csv(GT / "OneK1K_CD4_Naive.tsv.gz", sep="\t", index_col=0).T
    meta = pd.read_csv(GT / "OneK1K_CD4_Naive_sample_metadata.tsv.gz", sep="\t", index_col="sample_id")
    shared = ours.columns.intersection(theirs.columns)
    cpm = np.log1p(ours[shared].div(ours.sum(1), axis=0) * 1e6)
    shared = shared[(cpm.mean(0) > 2).to_numpy()]
    a, b = zscore(cpm[shared].to_numpy()), zscore(theirs[shared].to_numpy(dtype=float))
    a, b = np.nan_to_num(a), np.nan_to_num(b)
    r = a @ b.T / len(shared)
    print(f"{len(ours)} donors with >= {MIN_CELLS} CD4 Naive cells, {len(theirs)} eQTL Catalogue samples, {len(shared)} genes")

    _, best = linear_sum_assignment(-r)
    rows = np.arange(len(ours))
    r_best = r[rows, best]
    r[rows, best] = -np.inf
    sex = donors.set_index("donor").sex
    out = pd.DataFrame({"donor": ours.index, "sample_id": theirs.index[best], "r": r_best, "r_second": r.max(1)})
    out["genotype_id"] = meta.genotype_id.reindex(out.sample_id).to_numpy()
    out["sex_ok"] = sex.reindex(out.donor).to_numpy() == meta.sex.reindex(out.sample_id).to_numpy()
    first, second = (out.donor.str.split("_", expand=True)[i] for i in (0, 1))
    n = out.sample_id.str.removeprefix("ind_")
    clear = out.r - out.r_second > 0.1
    print(f"sex agrees {out.sex_ok.mean():.1%}, median r {out.r.median():.2f} vs runner-up {out.r_second.median():.2f}, "
          f"r clear of runner-up by > 0.1 for {clear.mean():.1%}")
    print(f"ind_N equals first ID part {(n == first).mean():.1%}, second part {(n == second).mean():.1%}")
    odd = out[out.genotype_id != out.donor.map(genotype_id)]
    print(f"{len(odd)} donors disagree with the rule in paths.genotype_id")
    if len(odd):
        print(odd.to_string(index=False))

    (DATA / "genotypes").mkdir(exist_ok=True)
    out.to_parquet(DATA / "genotypes/donor_map.parquet")


if __name__ == "__main__":
    main()
