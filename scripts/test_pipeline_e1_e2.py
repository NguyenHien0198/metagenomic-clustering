"""End-to-end smoke test of E1 (H1/H1b/H2) and E2 (H3) on simulated pipeline-test data
(R/05_simulate_pipeline_test.R: 10 pseudo-cohorts, 2 true clusters, disease label).
Reduced settings for speed; NOT real data.
Run: uv run python scripts/test_pipeline_e1_e2.py
"""
import time

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, roc_auc_score

from mgclust.data import ROOT
from mgclust.diagnostic import loco_predict
from mgclust.evaluate import mcc
from mgclust.replication import existence, loco_null, loco_replication

D = ROOT / "data" / "sim_pipeline"
meta = pd.read_csv(D / "metadata.csv").set_index("sample_id")
cohort, y, truth = meta["study_name"].to_numpy(), meta["label"].to_numpy(), meta["truth_cluster"].to_numpy()

for version, fname in [("unadjusted", "abundance.csv.gz"), ("mmuphin", "abundance_mmuphin.csv.gz")]:
    X = pd.read_csv(D / fname).set_index("sample_id").loc[meta.index].to_numpy()
    for kind in ("ae", "pca"):
        t = time.time()
        res, Z, lab = existence(X, cohort, kind, seed=0, ks=range(1, 6), n_repeats=10, n_null=20, null_repeats=5)
        loco = loco_replication(X, cohort, kind, k=res["k_tested"], seed=0, ps_repeats=5)
        null = loco_null(Z, cohort, res["k_tested"], n_null=20)
        print(f"[{version:10s} {kind}] k*={res['k_star']} PS={res['ps_observed']:.2f} (null q95 {res['ps_null_q95']:.2f}) "
              f"ARI(truth)={adjusted_rand_score(truth, lab):.2f} NMI(cluster,cohort)={res['nmi_cluster_cohort']:.2f} | "
              f"LOCO median ARI={loco.ari.median():.2f} (null q95 {np.quantile(null, .95):.2f}) "
              f"PS>=0.8 in {np.mean(loco.ps_target >= 0.8):.0%} cohorts | {time.time() - t:.0f}s", flush=True)

X = pd.read_csv(D / "abundance.csv.gz").set_index("sample_id").loc[meta.index].to_numpy()
t = time.time()
preds = loco_predict(X, y, cohort, k=2, kind="ae", seed=0)
for c, p in preds.items():
    aucs = [roc_auc_score(y[cohort == g], p[cohort == g]) for g in np.unique(cohort)]
    mccs = [mcc(y[cohort == g], p[cohort == g]) for g in np.unique(cohort)]
    print(f"E2 config {c}: median LOCO AUC = {np.median(aucs):.3f}, MCC = {np.median(mccs):.3f}")
print(f"E2 time {time.time() - t:.0f}s")
