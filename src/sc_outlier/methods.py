"""Outlier tests for a gene x donor pseudobulk count matrix (one cell type, or whole PBMC as the bulk baseline).

Adapted from lr-outlier (src/lr_outlier/methods.py): the same NB model with a rank-q SVD expectation and a
leave-one-out dispersion. With ~1,000 donors the leave-one-out step matters little (it rescued 11-sample
cohorts there), but it is cheap and keeps the two projects comparable. Every function returns a gene x donor
matrix of two-sided p-values or z-scores.
"""
import numpy as np
from scipy import special, stats
from statsmodels.stats.multitest import multipletests


def size_factors(X):
    lib = X.sum(axis=0)
    return lib / np.exp(np.log(lib).mean())


def gavish_donoho_rank(s, shape):
    """Number of singular values above the optimal hard threshold for unknown noise (Gavish & Donoho 2014)."""
    beta = min(shape) / max(shape)
    omega = 0.56 * beta ** 3 - 0.95 * beta ** 2 + 1.82 * beta + 1.43
    return int((s > omega * np.median(s)).sum())


def nb_logpmf(k, theta, mu):
    """NB log-pmf (size theta, mean mu) via gammaln: ~10x faster than scipy.stats.nbinom.logpmf on large arrays."""
    return (special.gammaln(k + theta) - special.gammaln(theta) - special.gammaln(k + 1)
            + theta * np.log(theta / (theta + mu)) + k * np.log(mu / (theta + mu)))


def nb_expression(X, q="auto", theta_grid=np.logspace(-1, 3, 40), direction=False, floor=0.1, cis=None, shared=None,
                  fit=False):
    """OUTRIDER-like test: k ~ NB(mean = size factor * expected, size theta) per gene.

    Expected level: log normalised counts denoised by a rank-q SVD (Gavish-Donoho rank, at most n_donors / 3;
    q = 0 -> the gene's mean), at least floor * size factor counts: with the +1 pseudocount the log-scale fit
    does not resolve expectations below about one count, and a near-zero expectation turns 2-4 ambient UMIs
    into p < 1e-6 (Y genes in women; floors 0.1-1 give the same calls). cis: {row: donor x k genotypes} of known
    eQTL leads; the row's centred log expression is regressed on them (additive, least squares), the SVD is fit
    to the residual and the genotype effect is added back to the expectation, so carriers of a common eQTL are
    compared with their genotype group. theta: ML over a grid, leave-one-out (the tested donor's own term is
    removed from the likelihood). shared: donor x k factors estimated elsewhere (e.g. the bulk SVD's donor
    factors, scripts/22_shared_factors.py), regressed out of every gene before cis and the SVD and added back like
    the genotype effect: information shared across cell types. Returns (two-sided p-values, q used), plus with
    direction=True the sign of the count's deviation from its expectation (-1 under, +1 over), plus with fit=True
    a dict with the expected counts mu and the dispersions theta (gene x donor).
    """
    sf = size_factors(X)
    L = np.log((X + 1) / sf)
    row = L.mean(axis=1, keepdims=True)
    C = L - row
    G = np.zeros_like(C)
    if shared is not None:
        S = shared - shared.mean(axis=0)
        G += (S @ np.linalg.lstsq(S, C.T, rcond=None)[0]).T
        C = C - G
    for i, D in (cis or {}).items():
        D = D - D.mean(axis=0)
        gi = D @ np.linalg.lstsq(D, C[i], rcond=None)[0]
        G[i] += gi
        C[i] -= gi
    U, s, Vt = np.linalg.svd(C, full_matrices=False)
    if q == "auto":
        q = min(gavish_donoho_rank(s, C.shape), X.shape[1] // 3)
    mu = sf * np.exp(row + G + (U[:, :q] * s[:q]) @ Vt[:q]) if q > 0 else sf * np.exp(row + G)
    mu = np.maximum(mu - sf, floor * sf)  # undo the +1 pseudocount on the count scale
    best_ll = np.full(X.shape, -np.inf)
    theta = np.empty(X.shape)
    for t in theta_grid:
        cell = nb_logpmf(X, t, mu)
        ll = cell.sum(axis=1, keepdims=True) - cell  # leave the tested donor out
        better = ll > best_ll
        best_ll[better], theta[better] = ll[better], t
    pr = theta / (theta + mu)
    lo, hi = stats.nbinom.cdf(X, theta, pr), stats.nbinom.sf(X - 1, theta, pr)
    P = np.minimum(1, 2 * np.minimum(lo, hi))
    out = (P, q, np.sign(X - mu)) if direction else (P, q)
    return out + (dict(mu=mu, theta=theta),) if fit else out


def trim_top_cell(X_new, X, top):
    """Leave-top-cell-out pseudobulk: X_new minus its top cell, all gene x donor.

    X is the real pseudobulk and top its largest single-cell counts (scripts/11_top_cell_matrix.py). Where an
    injection changed X to X_new, every cell is taken to change by the same factor, so the top cell scales with it.
    """
    with np.errstate(invalid="ignore", divide="ignore"):
        scaled = np.where(X > 0, np.round(top * X_new / X), 0.0)
    return X_new - scaled


def robust_z(X):
    """Baseline: z-score of log CPM against the median and MAD over donors (IsoRanker / Ma 2026 style)."""
    L = np.log2(X / X.sum(axis=0) * 1e6 + 1)
    med = np.median(L, axis=1, keepdims=True)
    mad = 1.4826 * np.median(np.abs(L - med), axis=1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(mad > 0, (L - med) / mad, 0.0)


def calls_by(P, fdr=0.05):
    """OUTRIDER's rule: Benjamini-Yekutieli per donor (column) < fdr."""
    out = np.zeros(P.shape, bool)
    for j in range(P.shape[1]):
        out[:, j] = multipletests(P[:, j], method="fdr_by")[1] < fdr
    return out


def calls_by_pooled(tests, fdr=0.05):
    """BY per donor over all of a donor's tests at once: {name: (P gene x donor, donor ids)} -> {name: calls}.

    The fair version of "called in any cell type": one multiple-testing family per donor across cell types, as
    calls_by is one family per donor within one test.
    """
    cols = {}
    for name, (P, donor_ids) in tests.items():
        for j, d in enumerate(donor_ids):
            cols.setdefault(d, []).append((name, j))
    out = {name: np.zeros(P.shape, bool) for name, (P, _) in tests.items()}
    for parts in cols.values():
        p = np.concatenate([tests[name][0][:, j] for name, j in parts])
        q = multipletests(p, method="fdr_by")[1] < fdr
        k = 0
        for name, j in parts:
            n = tests[name][0].shape[0]
            out[name][:, j] = q[k:k + n]
            k += n
    return out
