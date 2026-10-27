"""Gap statistic (secondary k criterion, docs/analysis_plan.md v1.2.1 §5) for the E1 spaces.

Tibshirani, Walther & Hastie (2001): W_k = pooled within-cluster sum of squares; reference data drawn
uniformly over the box aligned with the principal components of the data (their method (b)), B = 50;
k_gap = smallest k with Gap(k) >= Gap(k+1) - s_{k+1}, k in 1..8. Clustering as in E1: diagonal GMM
(10 initialisations) on the saved AE-16 latent spaces (5 seeds) and PCA-16; k-means on CLR.

Run: uv run python scripts/09_gap_statistic.py --jobs 18
"""
import argparse
import itertools

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from mgclust.clustering import gmm, kmeans
from mgclust.data import ROOT
from mgclust.preprocess import CLRTransformer, PrevalenceFilter
from mgclust.replication import COVARIANCE

UNITS, DATA = ROOT / "results" / "e1" / "units", ROOT / "data" / "e1"
OUT = ROOT / "results" / "e1" / "gap"
DATASETS = ("crc_all", "crc_patients", "ibd_patients")
VERSIONS = ("unadjusted", "mmuphin")
AE_SEEDS = tuple(2026 + s for s in range(5))
KS, N_REF, N_INIT = range(1, 9), 50, 10


def log_w(Z, k, method, seed):
    if k == 1:
        lab = np.zeros(len(Z), int)
    elif method == "kmeans":
        lab = kmeans(k, seed, N_INIT).fit_predict(Z)
    else:
        lab = gmm(k, seed, N_INIT, COVARIANCE).fit(Z).predict(Z)
    return np.log(sum(((Z[lab == c] - Z[lab == c].mean(0)) ** 2).sum() for c in np.unique(lab)))


def reference(Z, rng):
    """Uniform over the principal-component-aligned bounding box of Z."""
    mu = Z.mean(0)
    _, _, vt = np.linalg.svd(Z - mu, full_matrices=False)
    P = (Z - mu) @ vt.T
    return rng.uniform(P.min(0), P.max(0), size=P.shape) @ vt + mu


def space(d, v, m, s):
    if m == "kmeans":
        meta = pd.read_csv(DATA / f"{d}_metadata.csv").set_index("sample_id")
        X = pd.read_csv(DATA / f"{d}_{v}.csv.gz").set_index("sample_id").loc[meta.index].to_numpy()
        return CLRTransformer().fit_transform(PrevalenceFilter(0.10).fit_transform(X))   # as in E1 k-means
    return np.load(UNITS / f"{d}__{v}__{m}__{s}_latent.npy").astype(float)


def unit(d, v, m, s):
    path = OUT / f"{d}__{v}__{m}__{s}.csv"
    if path.exists():
        return path
    Z = space(d, v, m, s)
    rng = np.random.default_rng(s)
    refs = [reference(Z, rng) for _ in range(N_REF)]
    rows = []
    for k in KS:
        lw = log_w(Z, k, m, s)
        lw_ref = np.array([log_w(R, k, m, s + 1 + b) for b, R in enumerate(refs)])
        rows.append({"dataset": d, "version": v, "method": m, "seed": s, "k": k, "log_w": lw,
                     "gap": lw_ref.mean() - lw, "s_k": lw_ref.std() * np.sqrt(1 + 1 / N_REF)})
    T = pd.DataFrame(rows)
    T.to_csv(path, index=False)
    return path


def k_gap(T):
    g, s = T.gap.to_numpy(), T.s_k.to_numpy()
    ok = [i for i in range(len(g) - 1) if g[i] >= g[i + 1] - s[i + 1]]
    return int(T.k.iloc[ok[0]]) if ok else int(T.k.iloc[-1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=18)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    units = [(d, v, m, s) for d, v in itertools.product(DATASETS, VERSIONS)
             for m, seeds in (("ae", AE_SEEDS), ("pca", (2026,)), ("kmeans", (2026,))) for s in seeds]
    for p in Parallel(n_jobs=a.jobs, return_as="generator_unordered")(delayed(unit)(*u) for u in units):
        print(p.name, flush=True)
    T = pd.concat(pd.read_csv(OUT / f"{d}__{v}__{m}__{s}.csv") for d, v, m, s in units)
    K = T.groupby(["dataset", "version", "method", "seed"]).apply(k_gap, include_groups=False).rename("k_gap")
    K = K.reset_index()
    K.to_csv(ROOT / "results" / "tables" / "e1_gap_statistic.csv", index=False)
    T.to_csv(ROOT / "results" / "tables" / "e1_gap_curves.csv", index=False)
    print(K.pivot_table(index=["dataset", "version"], columns="method", values="k_gap",
                        aggfunc=lambda x: "/".join(map(str, x))).to_string())


if __name__ == "__main__":
    main()
