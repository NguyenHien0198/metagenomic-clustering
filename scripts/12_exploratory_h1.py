"""Exploratory robustness of the H1 result (docs/analysis_plan.md v1.2.1 §9; not confirmatory).

Variants of E1 existence (k* by prediction strength, PS at k_tested vs Gaussian null, H1 rule per unit),
each for AE (5 seeds) and the matched PCA:
  full_cov   full-covariance GMM on the saved E1 latent spaces (AE-16, PCA-16); all datasets and versions
  latent8    AE-8 / PCA-8 with diagonal GMM; all datasets and versions
  no_lowdepth  CRC datasets without GuptaA_2019 and HanniganGD_2017 (6-9 M reads); both versions
  cohort_std per-cohort standardisation of CLR features as batch handling (instead of MMUPHin), then AE/PCA
Settings as registered otherwise (k 1..8, 50 splits, threshold 0.8, 100 null datasets x 20 splits, 10 inits).
LOCO replication is not run: H2 is only assessed if H1 holds (it is run separately if a variant supports H1).

Run: uv run python scripts/12_exploratory_h1.py --jobs 16
"""
import argparse
import json
import time

import numpy as np
import pandas as pd
import torch
from joblib import Parallel, delayed
from sklearn.decomposition import PCA
from sklearn.metrics import normalized_mutual_info_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from mgclust.autoencoder import AutoencoderEmbedding
from mgclust.clustering import choose_k, gaussian_null, gmm, prediction_strength
from mgclust.data import ROOT
from mgclust.preprocess import CLRTransformer, PrevalenceFilter
from mgclust.replication import COVARIANCE

DATA, E1 = ROOT / "data" / "e1", ROOT / "results" / "e1" / "units"
OUT = ROOT / "results" / "exploratory" / "h1_units"
DATASETS = ("crc_all", "crc_patients", "ibd_patients")
VERSIONS = ("unadjusted", "mmuphin")
AE_SEEDS = tuple(2026 + s for s in range(5))
LOW_DEPTH = ("GuptaA_2019", "HanniganGD_2017")
KS, N_REPEATS, N_NULL, NULL_REPEATS, N_INIT = range(1, 9), 50, 100, 20, 10


def read(d, v):
    meta = pd.read_csv(DATA / f"{d}_metadata.csv").set_index("sample_id")
    X = pd.read_csv(DATA / f"{d}_{v}.csv.gz").set_index("sample_id").loc[meta.index].to_numpy()
    return X, meta["study_name"].to_numpy()


def per_cohort_std(F, cohort):
    F = F.copy()
    for g in np.unique(cohort):
        m = cohort == g
        sd = F[m].std(0)
        F[m] = (F[m] - F[m].mean(0)) / np.where(sd > 0, sd, 1)
    return F


def embed(X, cohort, method, seed, dim, cohort_std=False):
    F = CLRTransformer().fit_transform(PrevalenceFilter(0.10).fit_transform(X))
    if cohort_std:
        F = per_cohort_std(F, cohort)
    if method == "ae":
        return AutoencoderEmbedding(latent_dim=dim, seed=seed).fit_transform(F)
    return make_pipeline(StandardScaler(), PCA(n_components=dim, random_state=seed)).fit_transform(F)


def unit(variant, d, v, method, seed):
    tag = f"{variant}__{d}__{v}__{method}__{seed}"
    path = OUT / f"{tag}.json"
    if path.exists():
        return tag, "cached"
    torch.set_num_threads(1)
    t0 = time.time()
    X, cohort = read(d, v)
    cov = "full" if variant == "full_cov" else COVARIANCE
    if variant == "full_cov":
        Z = np.load(E1 / f"{d}__{v}__{method}__{seed}_latent.npy").astype(float)
    else:
        if variant == "no_lowdepth":
            keep = ~np.isin(cohort, LOW_DEPTH)
            X, cohort = X[keep], cohort[keep]
        Z = embed(X, cohort, method, seed, 8 if variant == "latent8" else 16, variant == "cohort_std")
    k_star, table = choose_k(Z, KS, "gmm", N_REPEATS, seed, n_init=N_INIT, covariance_type=cov)
    k_test = k_star if k_star > 1 else max(table[1:], key=lambda r: r["ps_mean"])["k"]
    observed = next(r["ps_mean"] for r in table if r["k"] == k_test)
    null = [prediction_strength(gaussian_null(Z, seed=seed + 1000 + i), k_test, "gmm", NULL_REPEATS, seed + i,
                                n_init=N_INIT, covariance_type=cov)[0] for i in range(N_NULL)]
    q95 = float(np.quantile(null, 0.95))
    lab = gmm(k_test, seed, N_INIT, cov).fit(Z).predict(Z)
    res = {"variant": variant, "dataset": d, "version": v, "method": method, "seed": seed, "n": len(Z),
           "dim": Z.shape[1], "covariance": cov, "k_star": k_star, "k_tested": k_test, "ps_table": table,
           "ps_observed": observed, "ps_null_q95": q95,
           "ps_null_p": float((1 + np.sum(np.array(null) >= observed)) / (1 + N_NULL)),
           "h1_unit": bool(k_star >= 2 and observed > q95),
           "nmi_cluster_cohort": normalized_mutual_info_score(cohort, lab),
           "cluster_sizes": np.bincount(lab).tolist(), "seconds": round(time.time() - t0)}
    path.write_text(json.dumps(res, indent=1, default=float))
    return tag, f"{res['seconds']}s k*={k_star} h1={res['h1_unit']}"


def summary():
    R = pd.DataFrame([json.loads(p.read_text()) for p in sorted(OUT.glob("*.json"))]).drop(columns="ps_table")
    R.to_csv(ROOT / "results" / "tables" / "exploratory_h1_units.csv", index=False)
    g = R.groupby(["variant", "dataset", "version", "method"])
    S = pd.DataFrame({"n": g.n.first(), "k_star": g.k_star.agg(lambda x: "/".join(map(str, x))),
                      "h1_units": g.h1_unit.sum().astype(int), "units": g.size(),
                      "ps_observed_median": g.ps_observed.median(), "ps_null_q95_median": g.ps_null_q95.median()})
    S["h1_majority"] = S.h1_units / S.units > 0.5
    S = S.reset_index()
    S.to_csv(ROOT / "results" / "tables" / "exploratory_h1_summary.csv", index=False)
    pd.set_option("display.width", 200)
    print(S.round(3).to_string(index=False))
    # H1 rule per dataset (both versions where both were run; cohort_std has one version)
    dec = S.groupby(["variant", "dataset", "method"]).h1_majority.all().unstack("method")
    print("\nH1 (all versions run):\n", dec.to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("run", "summary"), nargs="?", default="run")
    ap.add_argument("--jobs", type=int, default=16)
    a = ap.parse_args()
    if a.step == "summary":
        return summary()
    OUT.mkdir(parents=True, exist_ok=True)
    units = []
    for variant, datasets, versions in (("full_cov", DATASETS, VERSIONS), ("latent8", DATASETS, VERSIONS),
                                        ("no_lowdepth", DATASETS[:2], VERSIONS),
                                        ("cohort_std", DATASETS, ("unadjusted",))):
        units += [(variant, d, v, m, s) for d in datasets for v in versions
                  for m, seeds in (("ae", AE_SEEDS), ("pca", (2026,))) for s in seeds]
    # slow units (AE retraining) first, cheap full-covariance units fill in at the end
    units.sort(key=lambda u: (u[0] == "full_cov", u[3] != "ae"))
    print(len(units), "units", flush=True)
    for tag, msg in Parallel(n_jobs=a.jobs, return_as="generator_unordered")(delayed(unit)(*u) for u in units):
        print(time.strftime("%H:%M:%S"), tag, msg, flush=True)
    summary()


if __name__ == "__main__":
    main()
