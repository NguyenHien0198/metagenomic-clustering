"""E2 on real data — diagnostic value of cluster information (H3), CRC only.

Registered settings (docs/analysis_plan.md v1.2.1 §5–§8): configurations A–D, L1-logistic learner with
C chosen by inner leave-cohort-out CV (primary), random forest (secondary); leave-one-cohort-out over
the 10 CRC cohorts (primary); repeated stratified 5-fold x 10 within each cohort (secondary).

Number of clusters k for C and D (from E1, CRC-all, AE): if H1 is supported (both versions; per seed
k* >= 2 and PS at k* > null q95; decision = majority over the 5 seeds, i.e. the median of the binary
per-seed decisions), k = median k* over seeds (unadjusted). Otherwise k = the BIC-optimal k >= 2 of
each seed (unadjusted) and H3 is reported as exploratory, as registered.

Implementation details not fixed by the plan (decided before running): the AE is trained with the 5
registered seeds; per held-out cohort, AUC(C or D) - AUC(A) is computed per seed and the median over
seeds is the cohort's ΔAUC used in the Wilcoxon test. Bootstrap CIs use the seed-averaged predictions.

Run: uv run python scripts/07_e2_diagnostic.py loco --jobs 10        (primary + RF)
     uv run python scripts/07_e2_diagnostic.py within --jobs 18      (secondary)
     uv run python scripts/07_e2_diagnostic.py summary
"""
import argparse
import json
import time

import numpy as np
import pandas as pd
import torch
from joblib import Parallel, delayed
from scipy.stats import t as t_dist
from scipy.stats import wilcoxon
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold
from statsmodels.stats.multitest import multipletests

from mgclust.data import ROOT
from mgclust.diagnostic import fold_predict
from mgclust.evaluate import bootstrap_delta_auc, bootstrap_delta_mcc, metrics

E1, OUT = ROOT / "results" / "e1" / "units", ROOT / "results" / "e2"
TABLES = ROOT / "results" / "tables"
AE_SEEDS = tuple(2026 + s for s in range(5))
CONFIGS = ("A", "B", "C", "D")
N_SPLITS, N_REPEATS, N_BOOT = 5, 10, 1000


def load_crc():
    meta = pd.read_csv(ROOT / "data" / "e1" / "crc_all_metadata.csv").set_index("sample_id")
    X = pd.read_csv(ROOT / "data" / "e1" / "crc_all_unadjusted.csv.gz").set_index("sample_id").loc[meta.index]
    return X.to_numpy(), meta["label"].to_numpy(), meta["study_name"].to_numpy(), meta.index.to_numpy()


def choose_k_for_e2():
    """Apply the registered H1 rule to the E1 output for CRC-all and return (k per seed, H1 supported)."""
    res = {(v, s): json.loads((E1 / f"crc_all__{v}__ae__{s}.json").read_text())
           for v in ("unadjusted", "mmuphin") for s in AE_SEEDS}
    per_seed = {key: r["k_star"] >= 2 and r["ps_observed"] > r["ps_null_q95"] for key, r in res.items()}
    h1 = all(np.median([per_seed[(v, s)] for s in AE_SEEDS]) >= 0.5 for v in ("unadjusted", "mmuphin"))
    if h1:
        k = int(np.round(np.median([res[("unadjusted", s)]["k_star"] for s in AE_SEEDS])))
        ks = {s: k for s in AE_SEEDS}
    else:
        ks = {s: min((r for r in res[("unadjusted", s)]["ps_table"] if r["k"] >= 2), key=lambda r: r["bic"])["k"]
              for s in AE_SEEDS}
    return ks, h1, {f"{v}_{s}": bool(b) for (v, s), b in per_seed.items()}


def loco_unit(g, seed, k, learner):
    path = OUT / "loco" / f"{learner}__{seed}__{g}.csv"
    if path.exists():
        return path
    torch.set_num_threads(1)
    X, y, cohort, sid = load_crc()
    tr, te = cohort != g, cohort == g
    inner = [(np.flatnonzero(cohort[tr] != h), np.flatnonzero(cohort[tr] == h)) for h in np.unique(cohort[tr])]
    p = fold_predict(X[tr], y[tr], X[te], inner, k, "ae", seed, learner=learner)
    pd.DataFrame({"sample_id": sid[te], "cohort": g, "y": y[te], "seed": seed, "k": k, "learner": learner,
                  **p}).to_csv(path, index=False)
    return path


def within_unit(g, seed, k):
    path = OUT / "within" / f"{seed}__{g}.csv"
    if path.exists():
        return path
    torch.set_num_threads(1)
    X, y, cohort, sid = load_crc()
    idx = np.flatnonzero(cohort == g)
    Xc, yc = X[idx], y[idx]
    rows = []
    cv = RepeatedStratifiedKFold(n_splits=N_SPLITS, n_repeats=N_REPEATS, random_state=2026)
    for fold, (tr, te) in enumerate(cv.split(Xc, yc)):
        p = fold_predict(Xc[tr], yc[tr], Xc[te], 5, k, "ae", seed)
        rows.append(pd.DataFrame({"sample_id": sid[idx[te]], "cohort": g, "y": yc[te], "seed": seed,
                                  "repeat": fold // N_SPLITS, "fold": fold, **p}))
    pd.concat(rows).to_csv(path, index=False)
    return path


def run(step, jobs):
    ks, h1, per_seed = choose_k_for_e2()
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "k_choice.json").write_text(json.dumps({"h1_supported": h1, "k_per_seed": ks, "per_seed_h1": per_seed},
                                                  indent=1))
    print("H1 supported (CRC-all):", h1, "| k per seed:", ks, flush=True)
    cohorts = sorted(np.unique(load_crc()[2]))
    if step == "loco":
        (OUT / "loco").mkdir(exist_ok=True)
        units = [(g, s, ks[s], learner) for learner in ("lasso", "rf") for s in AE_SEEDS for g in cohorts]
        fn = loco_unit
    else:
        (OUT / "within").mkdir(exist_ok=True)
        units = [(g, s, ks[s]) for s in AE_SEEDS for g in cohorts]
        fn = within_unit
    print(len(units), "units", flush=True)
    for path in Parallel(n_jobs=jobs, return_as="generator_unordered")(delayed(fn)(*u) for u in units):
        print(time.strftime("%H:%M:%S"), path.name, flush=True)


def nadeau_bengio(diffs, n_train, n_test):
    """Corrected resampled t-test (Nadeau & Bengio 2003) for k-fold x repeats differences."""
    d = np.asarray(diffs)
    j = len(d)
    var = d.var(ddof=1)
    if var == 0:
        return 0.0, 1.0
    t = d.mean() / np.sqrt((1 / j + n_test / n_train) * var)
    return float(t), float(1 - t_dist.cdf(t, j - 1))   # one-sided: improvement over A


def summary():
    k_info = json.loads((OUT / "k_choice.json").read_text())
    P = pd.concat(pd.read_csv(f) for f in sorted((OUT / "loco").glob("*.csv")))
    rows, tests = [], []
    for learner, L in P.groupby("learner"):
        per_seed = L.groupby(["cohort", "seed"]).apply(
            lambda d: pd.Series({c: roc_auc_score(d.y, d[c]) for c in CONFIGS}), include_groups=False)
        avg = L.groupby(["sample_id", "cohort", "y"])[list(CONFIGS)].mean().reset_index()
        for g, d in avg.groupby("cohort"):
            row = {"learner": learner, "cohort": g, "n": len(d)}
            for c in CONFIGS:
                row.update({f"{c}_{m}": v for m, v in metrics(d.y, d[c]).items()})
                row[f"{c}_auc_median_seeds"] = per_seed.loc[g, c].median()
            for c in ("C", "D"):
                row[f"dAUC_{c}"] = (per_seed.loc[g, c] - per_seed.loc[g, "A"]).median()
                _, lo, hi = bootstrap_delta_auc(d.y, d[c], d.A, n_boot=N_BOOT, seed=2026)
                row[f"dAUC_{c}_lo"], row[f"dAUC_{c}_hi"] = lo, hi
                dm, lo, hi = bootstrap_delta_mcc(d.y, d[c], d.A, n_boot=N_BOOT, seed=2026)
                row[f"dMCC_{c}"], row[f"dMCC_{c}_lo"], row[f"dMCC_{c}_hi"] = dm, lo, hi
            rows.append(row)
        T = pd.DataFrame([r for r in rows if r["learner"] == learner])
        ps = []
        for c in ("C", "D"):
            d = T[f"dAUC_{c}"].to_numpy()
            p = wilcoxon(d, alternative="greater").pvalue if np.any(d != 0) else 1.0
            ps.append(p)
            tests.append({"learner": learner, "config": c, "median_dAUC": np.median(d), "n_improved": int((d > 0).sum()),
                          "wilcoxon_p": p, "median_dMCC": T[f"dMCC_{c}"].median()})
        holm = multipletests(ps, method="holm")[1]
        for t, ph in zip(tests[-2:], holm):
            t["holm_p"] = ph
            t["H3_criterion_met"] = bool(t["median_dAUC"] >= 0.02 and ph < 0.05) if learner == "lasso" else None
    per_cohort, tests = pd.DataFrame(rows), pd.DataFrame(tests)
    tests["h3_status"] = "confirmatory" if k_info["h1_supported"] else "exploratory (H1 not supported)"
    per_cohort.to_csv(TABLES / "e2_loco_per_cohort.csv", index=False)
    tests.to_csv(TABLES / "e2_loco_tests.csv", index=False)
    print(tests.to_string(index=False))
    print(per_cohort.groupby("learner")[[f"{c}_auc" for c in CONFIGS] + [f"{c}_mcc" for c in CONFIGS]].median().round(3))

    W = sorted((OUT / "within").glob("*.csv"))
    if W:
        D = pd.concat(pd.read_csv(f) for f in W)
        out = []
        for g, d in D.groupby("cohort"):
            fold_auc = d.groupby(["seed", "fold"]).apply(
                lambda f: pd.Series({c: roc_auc_score(f.y, f[c]) if f.y.nunique() > 1 else np.nan for c in CONFIGS}),
                include_groups=False).groupby("fold").median()
            n = d.groupby(["seed", "fold"]).size().iloc[0]
            n_tot = len(d) // (N_REPEATS * len(d.seed.unique()))
            r = {"cohort": g, **{f"{c}_auc": fold_auc[c].mean() for c in CONFIGS}}
            for c in ("C", "D"):
                diff = (fold_auc[c] - fold_auc["A"]).dropna()
                r[f"dAUC_{c}"] = diff.mean()
                r[f"nb_t_{c}"], r[f"nb_p_{c}"] = nadeau_bengio(diff, n_tot - n, n)
            out.append(r)
        out = pd.DataFrame(out)
        out.to_csv(TABLES / "e2_within_per_cohort.csv", index=False)
        print(out.round(3).to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("loco", "within", "summary"))
    ap.add_argument("--jobs", type=int, default=10)
    a = ap.parse_args()
    summary() if a.step == "summary" else run(a.step, a.jobs)


if __name__ == "__main__":
    main()
