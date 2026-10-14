"""Thi nghiem 0 — hieu chuan cac duong ong gom cum tren du lieu mo phong (R/03_simulate_e0.R).

For every simulated dataset and every method, choose k* by prediction strength
(k* = 1 means "no discrete clusters") and, when true clusters exist, measure
agreement with the truth (ARI at k*).

Methods (all after prevalence filter + CLR)
  ae{d}_{cov}  : autoencoder (latent d) -> GMM with covariance `cov`   (proposed; d and cov to be fixed)
  pca{d}_{cov} : PCA (d components)     -> GMM                         (ablation: linear)
  clr_kmeans   : k-means directly on CLR                               (classical baseline)
The grid of (d, cov) is used to choose the proposed configuration on simulated data
only, before registration; the chosen one is then frozen in docs/analysis_plan.md.

Outputs: results/tables/e0_calibration_runs.csv (one row per dataset x method)
         results/tables/e0_calibration_summary.csv (false-positive / detection rates)
Run: uv run python scripts/04_e0_calibration.py [--n-repeats 50] [--jobs 10]

Registered E0 (docs/analysis_plan.md §6), one call per sample size:
  uv run python scripts/04_e0_calibration.py --registered --sim-dir data/sim_registered/n650       --out-suffix _registered_n650 --jobs 18
--registered fixes the registered settings: methods ae16_diag, pca16_diag, clr_kmeans; PCA on
standardised CLR (as in E1); k in 1..8; 50 prediction-strength splits; 10 initialisations. Each
dataset is checkpointed to results/e0_registered/<suffix>/ so an interrupted run can be resumed.
"""
import argparse
import os
import re
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np
import pandas as pd
import torch
from joblib import Parallel, delayed
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from mgclust.autoencoder import AutoencoderEmbedding
from mgclust.clustering import choose_k, gmm, kmeans
from mgclust.data import ROOT
from mgclust.preprocess import CLRTransformer, PrevalenceFilter

SIM = ROOT / "data" / "sim"
TABLES = ROOT / "results" / "tables"
KS = range(1, 7)
METHODS = {  # name: (embedding, dimension, clustering, GMM covariance)
    "ae8_full": ("ae", 8, "gmm", "full"), "ae8_diag": ("ae", 8, "gmm", "diag"),
    "ae16_full": ("ae", 16, "gmm", "full"), "ae16_diag": ("ae", 16, "gmm", "diag"),
    "pca8_full": ("pca", 8, "gmm", "full"), "pca16_full": ("pca", 16, "gmm", "full"),
    "pca8_diag": ("pca", 8, "gmm", "diag"), "pca16_diag": ("pca", 16, "gmm", "diag"),
    "clr_kmeans": ("clr", None, "kmeans", None),
}


REGISTERED_METHODS = ("ae16_diag", "pca16_diag", "clr_kmeans")


def run_one(path, n_repeats, n_init, methods=tuple(METHODS), ks=KS, scale_pca=False, ckpt=None):
    torch.set_num_threads(1)
    name = path.name.replace(".csv.gz", "")
    if ckpt is not None and (ckpt / f"{name}.csv").exists():
        return pd.read_csv(ckpt / f"{name}.csv").to_dict("records")
    scenario, rep = re.match(r"(.+)_rep(\d+)", name).groups()
    X = pd.read_csv(path).set_index("sample_id").to_numpy()
    truth = pd.read_csv(path.parent / f"{name}_truth.csv")["truth"].to_numpy()
    true_k = int(re.search(r"_k(\d)_", scenario).group(1)) if scenario.startswith("clusters") else 1
    seed = 2026 + int(rep)
    clr = make_pipeline(PrevalenceFilter(0.10), CLRTransformer()).fit_transform(X)
    cache = {}
    rows = []
    for method in methods:
        emb, dim, algo, cov = METHODS[method]
        if (emb, dim) not in cache:
            cache[(emb, dim)] = (AutoencoderEmbedding(latent_dim=dim, seed=seed).fit_transform(clr) if emb == "ae"
                                 else PCA(n_components=dim, random_state=seed).fit_transform(
                                     StandardScaler().fit_transform(clr) if scale_pca else clr) if emb == "pca"
                                 else clr)
        Z = cache[(emb, dim)]
        k_star, table = choose_k(Z, ks, method=algo, n_repeats=n_repeats, seed=seed, n_init=n_init,
                                 covariance_type=cov or "full")
        row = {"scenario": scenario, "rep": int(rep), "method": method, "true_k": true_k, "k_star": k_star,
               **{f"ps_k{r['k']}": r["ps_mean"] for r in table}}
        if true_k > 1:
            make = (lambda kk: kmeans(kk, seed)) if algo == "kmeans" else (lambda kk: gmm(kk, seed, 10, cov))
            model = make(max(k_star, 2))
            row["ari_at_kstar"] = adjusted_rand_score(truth, model.fit(Z).predict(Z)) if k_star > 1 else 0.0
            model = make(true_k)
            row["ari_at_true_k"] = adjusted_rand_score(truth, model.fit(Z).predict(Z))
        rows.append(row)
    if ckpt is not None:
        pd.DataFrame(rows).to_csv(ckpt / f"{name}.csv", index=False)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-repeats", type=int, default=50)
    ap.add_argument("--n-init", type=int, default=10)
    ap.add_argument("--methods", default=",".join(METHODS), help="comma-separated subset of METHODS")
    ap.add_argument("--out-suffix", default="")
    ap.add_argument("--jobs", type=int, default=10)
    ap.add_argument("--sim-dir", default=str(SIM))
    ap.add_argument("--registered", action="store_true", help="registered E0 settings (see module docstring)")
    args = ap.parse_args()
    methods, ks, scale_pca, ckpt = args.methods.split(","), KS, False, None
    if args.registered:
        methods, ks, scale_pca = list(REGISTERED_METHODS), range(1, 9), True
        args.n_repeats, args.n_init = 50, 10
        ckpt = ROOT / "results" / "e0_registered" / args.out_suffix.strip("_")
        ckpt.mkdir(parents=True, exist_ok=True)

    files = sorted(p for p in Path(args.sim_dir).glob("*.csv.gz"))
    print(f"{len(files)} simulated datasets in {args.sim_dir}, methods={methods}, k<={max(ks)}, "
          f"n_repeats={args.n_repeats}, n_init={args.n_init}, jobs={args.jobs}", flush=True)
    out = Parallel(n_jobs=args.jobs, verbose=5)(
        delayed(run_one)(p, args.n_repeats, args.n_init, methods, ks, scale_pca, ckpt) for p in files)
    runs = pd.DataFrame([r for rows in out for r in rows])
    runs.to_csv(TABLES / f"e0_calibration_runs{args.out_suffix}.csv", index=False)

    runs["kstar_gt1"] = runs["k_star"] > 1
    runs["kstar_correct"] = runs["k_star"] == runs["true_k"]
    summary = (runs.groupby(["scenario", "method"])
               .agg(n=("rep", "size"), rate_kstar_gt1=("kstar_gt1", "mean"), rate_kstar_correct=("kstar_correct", "mean"),
                    kstar_median=("k_star", "median"),
                    ari_at_true_k=("ari_at_true_k", "mean") if "ari_at_true_k" in runs else ("k_star", "size"))
               .round(3).reset_index())
    summary.to_csv(TABLES / f"e0_calibration_summary{args.out_suffix}.csv", index=False)
    pd.set_option("display.width", 200)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
