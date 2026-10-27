"""Input for the exploratory MaAsLin2 cluster x disease analysis (docs/analysis_plan.md v1.2.1 §6, E2).

Writes, for CRC-all (unadjusted and MMUPHin-adjusted): CLR features (prevalence >= 10%, multiplicative
zero replacement, as in E1/E2) and metadata with the AE-16 + diagonal-GMM partition of seed 2026 at
k_tested (k = 2), disease (0/1), their product (the interaction term; MaAsLin2 1.x takes no formula) and cohort.

Run: uv run python scripts/11_maaslin2_input.py
"""
import json

import numpy as np
import pandas as pd

from mgclust.data import ROOT
from mgclust.preprocess import CLRTransformer, PrevalenceFilter

DATA, UNITS = ROOT / "data" / "e1", ROOT / "results" / "e1" / "units"
OUT = ROOT / "data" / "maaslin2"
SEED = 2026


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(DATA / "crc_all_metadata.csv").set_index("sample_id")
    for v in ("unadjusted", "mmuphin"):
        ab = pd.read_csv(DATA / f"crc_all_{v}.csv.gz").set_index("sample_id").loc[meta.index]
        pf = PrevalenceFilter(0.10).fit(ab.to_numpy())
        cols = ab.columns[pf.support_]
        clr = CLRTransformer().fit_transform(pf.transform(ab.to_numpy()))
        lab = np.load(UNITS / f"crc_all__{v}__ae__{SEED}_labels.npy")
        k = json.loads((UNITS / f"crc_all__{v}__ae__{SEED}.json").read_text())["k_tested"]
        assert k == 2 and lab.max() == 1
        # cluster coded so that 1 = the cluster enriched for CRC (sign convention only)
        if meta.label[lab == 1].mean() < meta.label[lab == 0].mean():
            lab = 1 - lab
        md = pd.DataFrame({"cluster": lab, "disease": meta.label.to_numpy(),
                           "cluster_x_disease": lab * meta.label.to_numpy(),
                           "cohort": meta.study_name.to_numpy()}, index=meta.index)
        pd.DataFrame(clr, index=meta.index, columns=cols).to_csv(OUT / f"crc_all_{v}_clr.tsv", sep="\t")
        md.to_csv(OUT / f"crc_all_{v}_metadata.tsv", sep="\t")
        print(v, clr.shape, md.groupby(["cluster", "disease"]).size().to_dict())


if __name__ == "__main__":
    main()
