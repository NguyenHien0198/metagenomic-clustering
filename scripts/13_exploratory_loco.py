"""LOCO replication (H2 rule) for the one exploratory variant that met the H1 rule per unit majority:
per-cohort standardisation (cohort_std), CRC-all, AE-16, unadjusted (scripts/12_exploratory_h1.py).
Exploratory (docs/analysis_plan.md v1.2.1 §9); the registered H1 also requires the MMUPHin version,
which this variant replaces, so it cannot support H1 as registered.

Per AE seed, as in E1 (src/mgclust/replication.py) with the cohort_std representation:
  for each held-out cohort, prevalence filter + CLR fitted on the other cohorts, each cohort standardised
  with its own mean/sd, AE fitted on the source cohorts; diagonal GMM at k = 2 fitted on the source latent
  and transferred vs fitted de novo on the held-out cohort -> ARI, NMI, transfer PS;
  Gaussian null of the median LOCO ARI (100 datasets matching the full-data latent mean/covariance).
Also: cluster-cohort NMI, cluster-disease CMH, and ARI with the E1 (no standardisation) AE partition.

Run: uv run python scripts/13_exploratory_loco.py --jobs 5
"""
import argparse
import json
import time

import numpy as np
import pandas as pd
import torch
from joblib import Parallel, delayed
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

from mgclust.autoencoder import AutoencoderEmbedding
from mgclust.clustering import gmm
from mgclust.data import ROOT
from mgclust.preprocess import CLRTransformer, PrevalenceFilter
from mgclust.replication import COVARIANCE, cmh_cluster_disease, loco_null, transfer_prediction_strength

DATA, E1 = ROOT / "data" / "e1", ROOT / "results" / "e1" / "units"
H1 = ROOT / "results" / "exploratory" / "h1_units"
OUT = ROOT / "results" / "exploratory" / "loco_units"
D, V, K, N_NULL, N_INIT = "crc_all", "unadjusted", 2, 100, 10
SEEDS = tuple(2026 + s for s in range(5))


def per_cohort_std(F, cohort):
    F = F.copy()
    for g in np.unique(cohort):
        m = cohort == g
        sd = F[m].std(0)
        F[m] = (F[m] - F[m].mean(0)) / np.where(sd > 0, sd, 1)
    return F


def unit(seed):
    path = OUT / f"cohort_std__{D}__{V}__ae__{seed}.json"
    if path.exists():
        return seed, "cached"
    torch.set_num_threads(1)
    t0 = time.time()
    meta = pd.read_csv(DATA / f"{D}_metadata.csv").set_index("sample_id")
    X = pd.read_csv(DATA / f"{D}_{V}.csv.gz").set_index("sample_id").loc[meta.index].to_numpy()
    cohort, y = meta["study_name"].to_numpy(), meta["label"].to_numpy()
    # full data: same embedding as scripts/12_exploratory_h1.py (cohort_std), for the null and the partition
    F = per_cohort_std(CLRTransformer().fit_transform(PrevalenceFilter(0.10).fit_transform(X)), cohort)
    Z = AutoencoderEmbedding(latent_dim=16, seed=seed).fit_transform(F)
    lab = gmm(K, seed, N_INIT, COVARIANCE).fit(Z).predict(Z)
    rows = []
    for g in np.unique(cohort):
        src, tgt = cohort != g, cohort == g
        pre = PrevalenceFilter(0.10).fit(X[src])
        clr = CLRTransformer()
        Fs = per_cohort_std(clr.fit_transform(pre.transform(X[src])), cohort[src])
        Ft = per_cohort_std(clr.transform(pre.transform(X[tgt])), cohort[tgt])
        ae = AutoencoderEmbedding(latent_dim=16, seed=seed).fit(Fs)
        Zs, Zt = ae.transform(Fs), ae.transform(Ft)
        transferred = gmm(K, seed, N_INIT, COVARIANCE).fit(Zs).predict(Zt)
        de_novo = gmm(K, seed + 1, N_INIT, COVARIANCE).fit(Zt).predict(Zt)
        rows.append({"seed": seed, "held_out": g, "n": int(tgt.sum()),
                     "ari": adjusted_rand_score(transferred, de_novo),
                     "nmi": normalized_mutual_info_score(transferred, de_novo),
                     "ps_transfer": transfer_prediction_strength(de_novo, transferred)})
    loco = pd.DataFrame(rows)
    null = loco_null(Z, cohort, K, n_null=N_NULL, seed=seed, n_init=N_INIT)
    e1_lab = np.load(E1 / f"{D}__{V}__ae__{seed}_labels.npy")
    h1 = json.loads((H1 / f"cohort_std__{D}__{V}__ae__{seed}.json").read_text())
    res = {"variant": "cohort_std", "dataset": D, "version": V, "method": "ae", "seed": seed, "k": K,
           "h1_unit": h1["h1_unit"], "loco_median_ari": float(loco.ari.median()),
           "loco_ari_null_q95": float(np.quantile(null, 0.95)),
           "loco_median_ps_transfer": float(loco.ps_transfer.median()),
           "loco_median_nmi": float(loco.nmi.median()),
           "nmi_cluster_cohort": normalized_mutual_info_score(cohort, lab),
           "cmh_cluster_disease": cmh_cluster_disease(lab, y, cohort),
           "ari_with_e1_partition": adjusted_rand_score(e1_lab, lab) if e1_lab.max() == 1 else None,
           "cluster_sizes": np.bincount(lab).tolist(), "seconds": round(time.time() - t0)}
    res["h2_unit"] = bool(res["loco_median_ari"] > res["loco_ari_null_q95"]
                          and res["loco_median_ps_transfer"] >= 0.8 and res["nmi_cluster_cohort"] < 0.10)
    loco.to_csv(OUT / f"cohort_std__{D}__{V}__ae__{seed}_loco.csv", index=False)
    path.write_text(json.dumps(res, indent=1, default=float))
    return seed, f"{res['seconds']}s ari={res['loco_median_ari']:.3f} q95={res['loco_ari_null_q95']:.3f}"


def summary():
    R = pd.DataFrame([json.loads(p.read_text()) for p in sorted(OUT.glob("*.json"))])
    R.to_csv(ROOT / "results" / "tables" / "exploratory_loco_cohort_std.csv", index=False)
    pd.set_option("display.width", 200)
    print(R.drop(columns=["variant", "dataset", "version", "method"]).round(3).to_string(index=False))
    print("H2 units:", int(R.h2_unit.sum()), "/", len(R))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("run", "summary"), nargs="?", default="run")
    ap.add_argument("--jobs", type=int, default=5)
    a = ap.parse_args()
    if a.step == "summary":
        return summary()
    OUT.mkdir(parents=True, exist_ok=True)
    for seed, msg in Parallel(n_jobs=a.jobs, return_as="generator_unordered")(delayed(unit)(s) for s in SEEDS):
        print(time.strftime("%H:%M:%S"), seed, msg, flush=True)
    summary()


if __name__ == "__main__":
    main()
