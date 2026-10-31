"""Lead-eQTL genotypes as covariates of the NB test (methods.nb_expression's cis), from scripts/14_eqtl_leads.py."""
from functools import lru_cache

import numpy as np
import pandas as pd

from sc_outlier.paths import DATA


@lru_cache(maxsize=1)
def _load():
    z = np.load(DATA / "genotypes/eqtl_dosages.npz")
    leads = pd.read_parquet(DATA / "genotypes/eqtl_leads.parquet")
    v_ix = {v: i for i, v in enumerate(z["variants"])}
    d_ix = {d: j for j, d in enumerate(z["donors"])}
    return leads, z["genotypes"].astype(np.float64), v_ix, d_ix


def cis_covariates(test, gene_ix, donor_ids):
    """{row of gene_ix: donor x lead genotypes, rows in donor_ids order} for one test's genes with a known eQTL."""
    leads, G, v_ix, d_ix = _load()
    row = {g: i for i, g in enumerate(gene_ix)}
    cols = np.array([d_ix[d] for d in donor_ids])
    return {row[r.gene]: G[[v_ix[v] for v in r.variants]][:, cols].T
            for r in leads[leads.test == test].itertuples() if r.gene in row}
