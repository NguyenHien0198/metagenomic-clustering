"""E1 on real data — existence (H1), added value of depth (H1b), reproducibility (H2).

Registered settings (docs/analysis_plan.md v1.2.1 §4–§7): datasets CRC-all, CRC-patients, IBD-patients;
two versions (unadjusted, MMUPHin-adjusted); AE-16 (5 seeds) and PCA-16 with diagonal GMM, k in 1..8,
k* by prediction strength >= 0.8 (50 splits, 10 inits); Gaussian null for PS at k* (100 datasets,
20 splits); LOCO replication (ARI, NMI, transfer PS, within-cohort PS) with a Gaussian null for the
median LOCO ARI (100 datasets); cluster-cohort NMI / Cramer's V; cluster-disease CMH (CRC-all).
k-means on CLR (10 inits) is run here; PAM-JSD and DMM in R/08_e1_classical.R.

Each unit (dataset, version, method, seed) is checkpointed to results/e1/units/, so the run resumes.
MMUPHin-adjusted inputs come from R/06_mmuphin_adjust.R (see `prepare`).

Run:  uv run python scripts/06_e1_existence_replication.py prepare     # writes data/e1/*_unadjusted.csv.gz
      (then R/06_mmuphin_adjust.R for each dataset, see scripts/run_e1.sh)
      uv run python scripts/06_e1_existence_replication.py run --jobs 18
"""
import argparse
import json
import time

import numpy as np
import pandas as pd
import torch
from joblib import Parallel, delayed
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
from sklearn.pipeline import make_pipeline

from mgclust.clustering import choose_k, kmeans, prediction_strength
from mgclust.data import ROOT, load
from mgclust.preprocess import CLRTransformer, PrevalenceFilter
from mgclust.replication import (cmh_cluster_disease, cramers_v, existence, loco_null, loco_replication,
                                 transfer_prediction_strength)

DATA, OUT = ROOT / "data" / "e1", ROOT / "results" / "e1"
UNITS = OUT / "units"
DATASETS = ("crc_all", "crc_patients", "ibd_patients")
VERSIONS = ("unadjusted", "mmuphin")
AE_SEEDS = tuple(2026 + s for s in range(5))
KS = range(1, 9)
N_REPEATS, N_NULL, NULL_REPEATS, N_INIT = 50, 100, 20, 10


def subset(name):
    ab, meta = load(name.split("_")[0])
    if name.endswith("patients"):
        keep = meta["label"] == 1
        ab, meta = ab[keep], meta[keep]
    return ab, meta


def prepare():
    DATA.mkdir(parents=True, exist_ok=True)
    for name in DATASETS:
        ab, meta = subset(name)
        ab.reset_index().to_csv(DATA / f"{name}_unadjusted.csv.gz", index=False)
        meta.reset_index()[["sample_id", "study_name", "label"]].to_csv(DATA / f"{name}_metadata.csv", index=False)
        print(name, ab.shape, meta["study_name"].nunique(), "cohorts")


def read(name, version):
    meta = pd.read_csv(DATA / f"{name}_metadata.csv").set_index("sample_id")
    ab = pd.read_csv(DATA / f"{name}_{version}.csv.gz").set_index("sample_id").loc[meta.index]
    return ab.to_numpy(), meta["study_name"].to_numpy(), meta["label"].to_numpy()


def clr_pipeline():
    return make_pipeline(PrevalenceFilter(0.10), CLRTransformer())


def kmeans_unit(X, cohort, seed):
    """k-means on CLR: k* by prediction strength; LOCO transfer vs de novo at k_tested."""
    Z = clr_pipeline().fit_transform(X)
    k_star, table = choose_k(Z, KS, "kmeans", N_REPEATS, seed, n_init=N_INIT)
    k_test = k_star if k_star > 1 else max(table[1:], key=lambda r: r["ps_mean"])["k"]
    lab = kmeans(k_test, seed, N_INIT).fit_predict(Z)
    rows = []
    for g in np.unique(cohort):
        src, tgt = cohort != g, cohort == g
        rep = clr_pipeline().fit(X[src])
        Zs, Zt = rep.transform(X[src]), rep.transform(X[tgt])
        transferred = kmeans(k_test, seed, N_INIT).fit(Zs).predict(Zt)
        de_novo = kmeans(k_test, seed + 1, N_INIT).fit_predict(Zt)
        rows.append({"kind": "kmeans", "seed": seed, "held_out": g, "n": int(tgt.sum()), "k": k_test,
                     "ari": adjusted_rand_score(transferred, de_novo),
                     "nmi": normalized_mutual_info_score(transferred, de_novo),
                     "ps_transfer": transfer_prediction_strength(de_novo, transferred),
                     "ps_target": prediction_strength(Zt, k_test, "kmeans", N_REPEATS, seed, N_INIT)[0]})
    res = {"kind": "kmeans", "seed": seed, "k_star": k_star, "ps_table": table, "k_tested": k_test,
           "ps_observed": next(r["ps_mean"] for r in table if r["k"] == k_test),
           "nmi_cluster_cohort": normalized_mutual_info_score(cohort, lab),
           "cramers_v_cluster_cohort": cramers_v(cohort, lab)}
    return res, Z, lab, pd.DataFrame(rows), None


def run_unit(name, version, method, seed):
    tag = f"{name}__{version}__{method}__{seed}"
    if (UNITS / f"{tag}.json").exists():
        return tag, "cached"
    torch.set_num_threads(1)
    t0 = time.time()
    X, cohort, y = read(name, version)
    if method == "kmeans":
        res, Z, lab, loco, null = kmeans_unit(X, cohort, seed)
    else:
        res, Z, lab = existence(X, cohort, method, seed=seed, ks=KS, n_repeats=N_REPEATS, n_null=N_NULL,
                                null_repeats=NULL_REPEATS, n_init=N_INIT)
        loco = loco_replication(X, cohort, method, k=res["k_tested"], seed=seed, ps_repeats=N_REPEATS,
                                n_init=N_INIT)
        null = loco_null(Z, cohort, res["k_tested"], n_null=N_NULL, seed=seed, n_init=N_INIT)
    res.update({"dataset": name, "version": version, "method": method, "n": int(len(y)),
                "n_cohorts": int(len(np.unique(cohort))),
                "loco_median_ari": float(loco["ari"].median()),
                "loco_median_ps_transfer": float(loco["ps_transfer"].median()),
                "loco_ari_null_q95": float(np.quantile(null, 0.95)) if null is not None else None,
                "cluster_sizes": np.bincount(lab).tolist(),
                "cmh_cluster_disease": cmh_cluster_disease(lab, y, cohort) if len(np.unique(y)) > 1 else None,
                "seconds": round(time.time() - t0)})
    loco.assign(dataset=name, version=version, method=method).to_csv(UNITS / f"{tag}_loco.csv", index=False)
    np.save(UNITS / f"{tag}_latent.npy", Z.astype(np.float32) if method != "kmeans" else np.empty(0))
    np.save(UNITS / f"{tag}_labels.npy", lab)
    if null is not None:
        np.save(UNITS / f"{tag}_loco_null.npy", null)
    (UNITS / f"{tag}.json").write_text(json.dumps(res, indent=1, default=float))   # last: marks unit done
    return tag, f"{res['seconds']}s k*={res['k_star']}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("prepare", "run"))
    ap.add_argument("--jobs", type=int, default=18)
    ap.add_argument("--datasets", nargs="*", default=DATASETS)
    a = ap.parse_args()
    if a.step == "prepare":
        return prepare()
    UNITS.mkdir(parents=True, exist_ok=True)
    units = [(d, v, m, s) for d in a.datasets for v in VERSIONS
             for m, seeds in (("ae", AE_SEEDS), ("pca", (2026,)), ("kmeans", (2026,))) for s in seeds]
    print(len(units), "units,", a.jobs, "jobs", flush=True)
    for tag, msg in Parallel(n_jobs=a.jobs, verbose=10, return_as="generator_unordered")(
            delayed(run_unit)(*u) for u in units):
        print(time.strftime("%H:%M:%S"), tag, msg, flush=True)


if __name__ == "__main__":
    main()
