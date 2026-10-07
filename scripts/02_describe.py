"""Noi dung 1 — Phan tich mo ta du lieu (khong gom cum, khong phan lop).

Outputs (results/tables/):
  describe_cohorts.csv   per-cohort sample size, demographics, sequencing depth, sparsity, richness
  describe_overall.csv   per disease set: species before/after prevalence filter, sparsity
Run: uv run python scripts/02_describe.py
"""
import numpy as np
import pandas as pd

from mgclust.data import ROOT, load
from mgclust.preprocess import PrevalenceFilter

OUT = ROOT / "results" / "tables"
OUT.mkdir(parents=True, exist_ok=True)

cohort_rows, overall_rows = [], []
for ds in ("crc", "ibd"):
    ab, meta = load(ds)
    present = ab > 0
    for study, idx in meta.groupby("study_name").groups.items():
        m = meta.loc[idx]
        cohort_rows.append({
            "disease_set": ds.upper(),
            "study_name": study,
            "country": ",".join(sorted(m["country"].dropna().unique())),
            "n": len(m),
            "n_case": int((m["label"] == 1).sum()),
            "n_control": int((m["label"] == 0).sum()),
            "age_median": m["age"].median(),
            "female_pct": round(100 * (m["gender"] == "female").mean(), 1),
            "bmi_median": m["BMI"].median(),
            "reads_median_M": round(m["number_reads"].median() / 1e6, 1),
            "platform": ",".join(sorted(m["sequencing_platform"].dropna().unique())),
            "richness_median": int(present.loc[idx].sum(axis=1).median()),
            "species_detected": int(present.loc[idx].any(axis=0).sum()),
        })
    for thr in (0.05, 0.10, 0.20):
        kept = PrevalenceFilter(min_prevalence=thr).fit(ab).support_
        sub = ab.loc[:, kept].to_numpy()
        overall_rows.append({
            "disease_set": ds.upper(),
            "n_samples": len(ab),
            "species_total": ab.shape[1],
            "min_prevalence": thr,
            "species_kept": int(kept.sum()),
            "zero_fraction_kept": round(float((sub == 0).mean()), 3),
            "abundance_retained_median_pct": round(float(np.median(sub.sum(axis=1) / ab.sum(axis=1).to_numpy() * 100)), 1),
        })

cohorts = pd.DataFrame(cohort_rows)
overall = pd.DataFrame(overall_rows)
cohorts.to_csv(OUT / "describe_cohorts.csv", index=False)
overall.to_csv(OUT / "describe_overall.csv", index=False)
pd.set_option("display.width", 220)
pd.set_option("display.max_columns", 30)
print(cohorts.to_string(index=False))
print()
print(overall.to_string(index=False))
