"""Table 1 of the manuscript: per-cohort characteristics of the analysis samples, and metadata completeness.

Analysis samples are those in data/e1/{crc_all,ibd_patients}_metadata.csv (after de-duplication and
eligibility); characteristics come from data/processed/{crc,ibd}_metadata.csv (curatedMetagenomicData).
Out: results/tables/table1_cohorts.csv, results/tables/metadata_missingness.csv

Run: uv run python scripts/16_table1.py
"""
import pandas as pd

from mgclust.data import ROOT

T = ROOT / "results" / "tables"
SETS = (("CRC", "crc_all", "crc"), ("IBD patients", "ibd_patients", "ibd"))
FIELDS = {"age": "age", "sex": "gender", "BMI": "BMI", "reads": "number_reads"}


def iqr(x):
    x = x.dropna()
    return f"{x.median():.0f} ({x.quantile(0.25):.0f}–{x.quantile(0.75):.0f})" if len(x) else "—"


def main():
    rows, miss = [], []
    for label, analysis, processed in SETS:
        ids = pd.read_csv(ROOT / "data" / "e1" / f"{analysis}_metadata.csv").sample_id
        m = pd.read_csv(ROOT / "data" / "processed" / f"{processed}_metadata.csv").set_index("sample_id").loc[ids]
        for g, d in [*m.groupby("study_name")] + [("All", m)]:
            rows.append({"set": label, "cohort": g, "country": ",".join(sorted(d.country.dropna().unique())),
                         "n": len(d), "cases": int(d.label.sum()), "controls": int((d.label == 0).sum()),
                         "age_median_iqr": iqr(d.age),
                         "female_pct": round(100 * (d.gender == "female").sum() / d.gender.notna().sum(), 1)
                         if d.gender.notna().any() else None,
                         "bmi_median_iqr": iqr(d.BMI),
                         "reads_median_M": round(d.number_reads.median() / 1e6, 1),
                         "platform": ",".join(sorted(d.sequencing_platform.dropna().unique()))})
            miss.append({"set": label, "cohort": g, "n": len(d),
                         **{f"missing_{k}_pct": round(100 * d[c].isna().mean(), 1) for k, c in FIELDS.items()}})
    pd.DataFrame(rows).to_csv(T / "table1_cohorts.csv", index=False)
    pd.DataFrame(miss).to_csv(T / "metadata_missingness.csv", index=False)
    pd.set_option("display.width", 220)
    print(pd.DataFrame(rows).to_string(index=False))
    print(pd.DataFrame(miss).to_string(index=False))


if __name__ == "__main__":
    main()
