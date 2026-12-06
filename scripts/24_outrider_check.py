"""Use in a clinic, part 2: OUTRIDER itself on cell-type pseudobulk against the NB-SVD stand-in (experiment 18).

The test of this project is OUTRIDER-like (NB with a rank-q SVD expectation instead of OUTRIDER's autoencoder,
leave-one-out dispersion, BY per donor) but has not been compared with OUTRIDER on cell types. Here OUTRIDER
(R/outrider.R, Bioconductor 1.x, BY per sample) runs on the same matrices as
benchmark 1, clean and injected: benchmark 1's injections are rebuilt with its seed and checked against
results/bench/truth.parquet. Compared per test (--tests; default CD4 Naive, CD14 Mono, MAIT: deep, 2 % and rare)
with the NB test with lead-eQTL genotypes (results/bench/) and without (results/bench_noeqtl/, OUTRIDER has no
genotypes): recall of the injected outliers at adjusted p < 5 %, AUPRC (-log p, all other entries negative), clean
calls per donor, excess of p < 1e-4, and the overlap of the clean calls. OUTRIDER's encoding dimension: its own
estimateBestQ ("auto", the optimal hard threshold, which overshoots like Gavish-Donoho) and the rank selected for the
NB test by injected-outlier recovery ("selected", scripts/12; OUTRIDER's own findEncodingDim works the same way).
--runs lists test:q pairs; the default skips "auto" for CD4 Naive (about 2 h on this Mac; MAIT auto: 3 min).
If OUTRIDER's fit fails on a gene, R/outrider.R drops it and refits (dropped.txt); such genes count as not called.

Writes data/outrider/<test>/ (counts and OUTRIDER output), results/outrider_check.csv, log via tee to
results/logs/24_outrider_check.log.
Usage: python scripts/24_outrider_check.py [--runs "MAIT:auto,MAIT:selected,..."] [--threads 4] [--compare-only]
"""
import argparse
import subprocess
import time

import numpy as np
import pandas as pd
from tqdm import tqdm

from sc_outlier.data import load_pseudobulk, test_matrices
from sc_outlier.methods import calls_by, size_factors
from sc_outlier.paths import DATA, RESULTS, ROOT, svd_ranks

p = argparse.ArgumentParser()
p.add_argument("--runs", default="MAIT:auto,MAIT:selected,CD14 Mono:selected,CD14 Mono:auto,CD4 Naive:selected")
p.add_argument("--threads", type=int, default=4)
p.add_argument("--compare-only", action="store_true")
args = p.parse_args()
RUNS = [tuple(r.strip().split(":")) for r in args.runs.split(",")]
TESTS = list(dict.fromkeys(t for t, _ in RUNS))
OUT = DATA / "outrider"
pd.set_option("display.width", 220)

# --- rebuild benchmark 1's injections (scripts/02, seed 0, 400 per cell type) -------------------------
C, groups, genes = load_pseudobulk()
mats = test_matrices(C, groups, bulk=False)
rng = np.random.default_rng(0)
used, truth, inj = set(), [], {}
for t, m in mats.items():
    X = m["X"]
    sf = size_factors(X)
    L = np.log2(X / sf + 1)
    mu, sd = L.mean(axis=1), L.std(axis=1, ddof=1)
    Xi = X.copy()
    n = 0
    while n < 400:
        i, j = rng.integers(X.shape[0]), rng.integers(X.shape[1])
        gene, donor = m["genes"][i], m["donors"][j]
        if (gene, donor) in used:
            continue
        used.add((gene, donor))
        z = rng.choice([-4, -3, -2, 2, 3, 4])
        Xi[i, j] = max(0.0, np.round(sf[j] * (2 ** (mu[i] + z * sd[i]) - 1)))
        truth.append(dict(cell_type=t, gene=gene, donor=donor, z=z, count_after=Xi[i, j], row=i, col=j))
        n += 1
    inj[t] = Xi
truth = pd.DataFrame(truth)
ref = pd.read_parquet(RESULTS / "bench/truth.parquet")
assert (truth[["cell_type", "gene", "donor", "z"]].to_numpy() == ref[["cell_type", "gene", "donor", "z"]].to_numpy()).all()
assert np.allclose(truth.count_after, ref.count_after)
print("benchmark 1 injections rebuilt", flush=True)


def write_counts(X, gix, donors, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(X.astype(np.int64), index=pd.Index(gix, name="gene"), columns=donors).to_csv(path, sep="\t")


def read_r(path):
    return pd.read_csv(path, sep="\t", index_col=0)


def read_dropped(d):
    f = d / "dropped.txt"
    return [g for g in f.read_text().split() if g] if f.exists() else []


def average_precision(score, pos):
    order = np.argsort(-score, kind="stable")
    hit = pos[order]
    return (np.cumsum(hit) / np.arange(1, len(hit) + 1))[hit].mean()


Q = svd_ranks()
for t, qmode in tqdm(RUNS, desc="OUTRIDER runs", unit="run"):
    m = mats[t]
    tag = t.replace(" ", "_")
    q = str(Q[t]) if qmode == "selected" else "auto"
    for mode, X in [("clean", m["X"]), ("injected", inj[t])]:
        d = OUT / tag / f"{mode}_{qmode}"
        if args.compare_only or (d / "pvalue.tsv.gz").exists():
            continue
        counts = OUT / tag / f"{mode}.tsv.gz"
        if not counts.exists():
            write_counts(X, m["genes"], m["donors"], counts)
        t0 = time.time()
        r = subprocess.run(["Rscript", str(ROOT / "R/outrider.R"), str(counts), str(d), q, str(args.threads)],
                           capture_output=True, text=True)
        msg = [s for s in (r.stdout + r.stderr).splitlines() if "OUTRIDER done" in s or "Error" in s]
        tqdm.write(f"{t} {mode} q {qmode}: {msg[-1] if msg else r.returncode} ({time.time() - t0:.0f} s)")
        if r.returncode != 0:
            raise SystemExit(r.stderr[-2000:])

rows = []
for t in TESTS:
    m = mats[t]
    tag = t.replace(" ", "_")
    tr = truth[truth.cell_type == t]
    pos = np.zeros(m["X"].shape, bool)
    pos[tr.row.to_numpy(), tr.col.to_numpy()] = True
    up = np.zeros(m["X"].shape, bool)
    up[tr.row.to_numpy(), tr.col.to_numpy()] = tr.z.to_numpy() > 0
    methods = {}
    for qmode in ["auto", "selected"]:
        d = {mode: OUT / tag / f"{mode}_{qmode}" for mode in ["clean", "injected"]}
        if all((x / "pvalue.tsv.gz").exists() for x in d.values()):
            # genes OUTRIDER dropped (R/outrider.R, dropped.txt) get p = 1: never called
            methods[f"OUTRIDER q {qmode}"] = {mode: (read_r(x / "pvalue.tsv.gz").reindex(m["genes"]).fillna(1.0),
                                                     read_r(x / "padjust.tsv.gz").reindex(m["genes"]).fillna(1.0) < 0.05)
                                               for mode, x in d.items()}
            methods[f"OUTRIDER q {qmode}"]["q"] = int((d["clean"] / "q.txt").read_text())
            methods[f"OUTRIDER q {qmode}"]["dropped"] = sum(len(read_dropped(x)) for x in d.values())
    for name, bench in [("NB-SVD + eQTL", "bench"), ("NB-SVD", "bench_noeqtl")]:
        methods[name] = {}
        for mode in ["clean", "injected"]:
            P = pd.read_parquet(RESULTS / bench / f"{mode}_{tag}.parquet")
            methods[name][mode] = (P, pd.DataFrame(calls_by(P.to_numpy()), index=P.index, columns=P.columns))
    clean_calls = {}
    for name, res in methods.items():
        Pc, cc = res["clean"]
        Pi, ci = res["injected"]
        Pc, cc, Pi, ci = (x.to_numpy() for x in (Pc, cc, Pi, ci))
        assert Pi.shape == pos.shape, (name, Pi.shape, pos.shape)
        clean_calls[name] = cc
        rows.append(dict(test=t, method=name, genes=pos.shape[0], donors=pos.shape[1],
                         q=res.get("q", Q[t]), genes_dropped=res.get("dropped", 0),
                         recall=ci[pos].mean(), recall_up=ci[pos & up].mean(), recall_down=ci[pos & ~up].mean(),
                         auprc=average_precision(-np.log(np.clip(Pi.ravel(), 1e-300, 1)), pos.ravel()),
                         false_calls_per_donor=(ci & ~pos).sum() / pos.shape[1],
                         clean_calls_per_donor=cc.sum() / pos.shape[1], excess_p1e4=(Pc < 1e-4).mean() / 1e-4))
    first = len(rows) - len(methods)
    for k, name in enumerate(methods):
        for other in [o for o in methods if o.startswith("OUTRIDER")]:
            if other != name:
                a_, b_ = clean_calls[name], clean_calls[other]
                rows[first + k][f"clean_jaccard_vs_{other}"] = (a_ & b_).sum() / max(1, (a_ | b_).sum())

res = pd.DataFrame(rows)
res.to_csv(RESULTS / "outrider_check.csv", index=False)
print(res.round(3).to_string())
