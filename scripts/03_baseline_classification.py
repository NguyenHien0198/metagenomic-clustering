"""Noi dung 2 — Mo hinh phan lop doi chung (cau hinh A: dac trung CLR) tren CRC.

Protocols
  within : per cohort, stratified 5-fold CV repeated 10 times
  loco   : leave-one-cohort-out; train on the other cohorts, test on the held-out one.
           Two feature-normalisation variants:
             global     — standardisation learned on the training cohorts (Pipeline)
             cohort_std — after CLR, each cohort is centred/scaled with its own
                          feature means/SDs (label-free, so no label leakage)
Models: LASSO (inner CV for C; leave-cohort-out inner CV under LOCO), random forest.

Outputs
  results/predictions/baseline_{within,loco}.csv   every out-of-sample prediction
  results/tables/baseline_within.csv               per cohort x model: mean/SD over repeats
  results/tables/baseline_loco.csv                 per held-out cohort x model x variant, bootstrap CI
  results/tables/baseline_loco_compare.csv         paired comparisons (LASSO vs RF, cohort_std vs global)
Run: uv run python scripts/03_baseline_classification.py
"""
import time

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from sklearn.base import clone
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegressionCV
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.pipeline import make_pipeline

from mgclust.baselines import LASSO_CS, MODELS, MIN_PREVALENCE
from mgclust.data import ROOT, load
from mgclust.evaluate import bootstrap_auc, bootstrap_delta_auc, metrics
from mgclust.preprocess import CLRTransformer, PrevalenceFilter

SEED = 2026
N_SPLITS, N_REPEATS, N_BOOT = 5, 10, 1000
TABLES, PREDS = ROOT / "results" / "tables", ROOT / "results" / "predictions"
PREDS.mkdir(parents=True, exist_ok=True)

ab, meta = load("crc")
X, y, cohort = ab, meta["label"].to_numpy(), meta["study_name"].to_numpy()
cohorts = sorted(np.unique(cohort))


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


# ---------------------------------------------------------------- within-cohort
rows = []
for c in cohorts:
    idx = np.flatnonzero(cohort == c)
    Xc, yc = X.iloc[idx], y[idx]
    cv = RepeatedStratifiedKFold(n_splits=N_SPLITS, n_repeats=N_REPEATS, random_state=SEED)
    for fold, (tr, te) in enumerate(cv.split(Xc, yc)):
        for name, factory in MODELS.items():
            model = factory(seed=SEED).fit(Xc.iloc[tr], yc[tr])
            p = model.predict_proba(Xc.iloc[te])[:, 1]
            rows += [{"cohort": c, "model": name, "repeat": fold // N_SPLITS, "sample_id": s, "y": t, "p": q}
                     for s, t, q in zip(Xc.index[te], yc[te], p)]
    log(f"within {c} done")
within = pd.DataFrame(rows)
within.to_csv(PREDS / "baseline_within.csv", index=False)

per_rep = (within.groupby(["cohort", "model", "repeat"])
           .apply(lambda d: pd.Series(metrics(d["y"], d["p"])), include_groups=False).reset_index())
within_summary = (per_rep.groupby(["cohort", "model"])
                  .agg(auc_mean=("auc", "mean"), auc_sd=("auc", "std"),
                       auprc_mean=("auprc", "mean"), sens90_mean=("sens_at_spec90", "mean"),
                       brier_mean=("brier", "mean")).round(3).reset_index())
within_summary.to_csv(TABLES / "baseline_within.csv", index=False)


# ---------------------------------------------------------------- leave-one-cohort-out
def cohort_standardise(Z, groups):
    Z = Z.copy()
    for g in np.unique(groups):
        m = groups == g
        mu, sd = Z[m].mean(axis=0), Z[m].std(axis=0)
        Z[m] = (Z[m] - mu) / np.where(sd > 0, sd, 1.0)
    return Z


def loco_fit_predict(name, variant, tr, te):
    inner = [(np.flatnonzero(cohort[tr] != g), np.flatnonzero(cohort[tr] == g)) for g in np.unique(cohort[tr])]
    if variant == "global":
        factory = MODELS[name]
        model = factory(inner_cv=inner, seed=SEED) if name == "lasso" else factory(seed=SEED)
        return model.fit(X.iloc[tr], y[tr]).predict_proba(X.iloc[te])[:, 1]
    # cohort_std: prevalence filter + CLR learned on training cohorts, then per-cohort standardisation
    prep = make_pipeline(PrevalenceFilter(MIN_PREVALENCE), CLRTransformer()).fit(X.iloc[tr])
    Ztr = cohort_standardise(prep.transform(X.iloc[tr]), cohort[tr])
    Zte = cohort_standardise(prep.transform(X.iloc[te]), cohort[te])
    if name == "lasso":
        clf = LogisticRegressionCV(Cs=LASSO_CS, cv=inner, l1_ratios=(1.0,), solver="liblinear", scoring="roc_auc",
                                   max_iter=5000, random_state=SEED, use_legacy_attributes=False)
    else:
        clf = RandomForestClassifier(n_estimators=500, max_features="sqrt", n_jobs=-1, random_state=SEED)
    return clf.fit(Ztr, y[tr]).predict_proba(Zte)[:, 1]


rows = []
for c in cohorts:
    tr, te = np.flatnonzero(cohort != c), np.flatnonzero(cohort == c)
    for name in MODELS:
        for variant in ("global", "cohort_std"):
            p = loco_fit_predict(name, variant, tr, te)
            rows += [{"cohort": c, "model": name, "variant": variant, "sample_id": s, "y": t, "p": q}
                     for s, t, q in zip(X.index[te], y[te], p)]
    log(f"loco {c} done")
loco = pd.DataFrame(rows)
loco.to_csv(PREDS / "baseline_loco.csv", index=False)

summ = []
for (c, name, variant), d in loco.groupby(["cohort", "model", "variant"]):
    auc, lo, hi = bootstrap_auc(d["y"], d["p"], n_boot=N_BOOT, seed=SEED)
    m = metrics(d["y"], d["p"])
    summ.append({"cohort": c, "model": name, "variant": variant, "n": len(d), "auc": auc, "auc_lo": lo, "auc_hi": hi,
                 "auprc": m["auprc"], "sens90": m["sens_at_spec90"]})
loco_summary = pd.DataFrame(summ).round(3)
loco_summary.to_csv(TABLES / "baseline_loco.csv", index=False)

# paired comparisons
comp = []
wide = loco.pivot_table(index=["cohort", "sample_id", "y"], columns=["model", "variant"], values="p").reset_index()
for label, a, b in [("lasso_vs_rf | global", ("lasso", "global"), ("rf", "global")),
                    ("lasso_vs_rf | cohort_std", ("lasso", "cohort_std"), ("rf", "cohort_std")),
                    ("cohort_std_vs_global | lasso", ("lasso", "cohort_std"), ("lasso", "global")),
                    ("cohort_std_vs_global | rf", ("rf", "cohort_std"), ("rf", "global"))]:
    deltas = []
    for c, d in wide.groupby("cohort"):
        delta, lo, hi = bootstrap_delta_auc(d["y"], d[a], d[b], n_boot=N_BOOT, seed=SEED)
        deltas.append(delta)
        comp.append({"comparison": label, "cohort": c, "delta_auc": delta, "lo": lo, "hi": hi, "p_wilcoxon": np.nan})
    stat = wilcoxon(deltas)
    comp.append({"comparison": label, "cohort": "ALL (Wilcoxon over cohorts)",
                 "delta_auc": np.median(deltas), "lo": np.nan, "hi": np.nan,
                 "p_wilcoxon": stat.pvalue})
compare = pd.DataFrame(comp).round(4)
compare.to_csv(TABLES / "baseline_loco_compare.csv", index=False)

pd.set_option("display.width", 200)
print(within_summary.pivot(index="cohort", columns="model", values="auc_mean"))
print(loco_summary.pivot_table(index="cohort", columns=["model", "variant"], values="auc"))
print(compare[compare["cohort"].str.startswith("ALL")])
