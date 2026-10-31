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
    return leads, z["genotypes"].astype(np.float64), z["dosages"].astype(np.float64), v_ix, d_ix


def cis_covariates(test, gene_ix, donor_ids, dosage=True, max_r=0.9, dominance=0):
    """{row of gene_ix: donor x covariates, rows in donor_ids order} for one test's genes with a known eQTL.

    Per lead: the imputed dosage (dosage=False: the hard call). A lead whose dosage correlates with an earlier,
    stronger lead at |r| > max_r is dropped: near-duplicate leads let the few donors whose genotypes disagree
    between them steer the fit. dominance > 0 adds a heterozygote indicator for leads where each genotype class has
    at least that many donors (a genotype-group fit for non-additive eQTLs such as RPS26; rarer classes stay
    additive, so a single homozygote cannot absorb its own outlier).
    """
    leads, H, DS, v_ix, d_ix = _load()
    row = {g: i for i, g in enumerate(gene_ix)}
    cols = np.array([d_ix[d] for d in donor_ids])
    out = {}
    for r in leads[leads.test == test].itertuples():
        if r.gene not in row:
            continue
        keep = []
        for v in r.variants:
            x = DS[v_ix[v], cols]
            if all(abs(np.corrcoef(x, DS[v_ix[k], cols])[0, 1]) <= max_r for k in keep):
                keep.append(v)
        D = [(DS if dosage else H)[v_ix[v], cols] for v in keep]
        if dominance:
            for v in keep:
                h = H[v_ix[v], cols]
                if min((h == k).sum() for k in (0, 1, 2)) >= dominance:
                    D.append((h == 1).astype(np.float64))
        out[row[r.gene]] = np.column_stack(D)
    return out
