"""E1 decisions (H1, H1b, H2) from the checkpointed units, per docs/analysis_plan.md v1.2.1 §7.

H1  (per dataset): in both versions, AE-16 + GMM has k* >= 2 and PS at k* > null q95; the AE decision is
    the majority over the 5 seeds (median of the per-seed binary decisions).
H1b: H1 for AE and (H1 not supported for PCA-16, or per-cohort LOCO ARI AE > PCA, paired Wilcoxon one-sided).
H2 : H1 and, in both versions, median LOCO ARI > null q95, median transfer PS >= 0.8, cluster-cohort NMI < 0.10
     (each the median over seeds); superiority over PAM-JSD, DMM, k-means by paired Wilcoxon on per-cohort ARI
     (one-sided), Holm over the three baselines.
Per-cohort AE ARI = median over seeds. Seed stability = mean pairwise linear CKA of the latent spaces.
The E0 gate status is attached to every method (only PCA-16 + GMM passed).

Run: uv run python scripts/08_e1_summary.py
"""
import itertools
import json

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests

from mgclust.data import ROOT
from mgclust.replication import cmh_cluster_disease, cramers_v

UNITS, CLASSICAL = ROOT / "results" / "e1" / "units", ROOT / "results" / "e1" / "classical"
TABLES = ROOT / "results" / "tables"
DATASETS = ("crc_all", "crc_patients", "ibd_patients")
VERSIONS = ("unadjusted", "mmuphin")
AE_SEEDS = tuple(2026 + s for s in range(5))
GATE = {"ae": "fail", "pca": "pass", "kmeans": "fail", "pam_jsd": "fail", "dmm": "fail"}


def linear_cka(a, b):
    a, b = a - a.mean(0), b - b.mean(0)
    return float(np.linalg.norm(a.T @ b) ** 2 / (np.linalg.norm(a.T @ a) * np.linalg.norm(b.T @ b)))


def unit(d, v, m, s):
    return json.loads((UNITS / f"{d}__{v}__{m}__{s}.json").read_text())


def per_cohort_ari(d, v, m):
    if m in ("pam_jsd", "dmm"):
        L = pd.read_csv(CLASSICAL / f"{d}__{v}__{m}_loco.csv")
    else:
        seeds = AE_SEEDS if m == "ae" else (2026,)
        L = pd.concat(pd.read_csv(UNITS / f"{d}__{v}__{m}__{s}_loco.csv") for s in seeds)
    return L.groupby("held_out")["ari"].median()


def one_sided(x, y):
    diff = (x - y).dropna()
    return float(wilcoxon(diff, alternative="greater").pvalue) if np.any(diff != 0) else 1.0


def main():
    rows, decisions, comparisons = [], [], []
    for d, v in itertools.product(DATASETS, VERSIONS):
        for m, seeds in (("ae", AE_SEEDS), ("pca", (2026,)), ("kmeans", (2026,))):
            for s in seeds:
                r = unit(d, v, m, s)
                rows.append({"dataset": d, "version": v, "method": m, "seed": s, "gate": GATE[m],
                             "k_star": r["k_star"], "k_tested": r["k_tested"], "ps_observed": r["ps_observed"],
                             "ps_null_q95": r.get("ps_null_q95"), "ps_null_p": r.get("ps_null_p"),
                             "h1_unit": r["k_star"] >= 2 and r["ps_observed"] > (r.get("ps_null_q95") or np.inf),
                             "loco_median_ari": r["loco_median_ari"], "loco_ari_null_q95": r["loco_ari_null_q95"],
                             "loco_median_ps_transfer": r["loco_median_ps_transfer"],
                             "nmi_cluster_cohort": r["nmi_cluster_cohort"],
                             "cramers_v_cluster_cohort": r["cramers_v_cluster_cohort"],
                             "cluster_sizes": ";".join(map(str, r["cluster_sizes"])),
                             "cmh_min_p": min(c["cmh_p"] for c in r["cmh_cluster_disease"])
                             if r["cmh_cluster_disease"] else None})
        meta = pd.read_csv(ROOT / "data" / "e1" / f"{d}_metadata.csv")
        for m in ("pam_jsd", "dmm"):
            c = pd.read_csv(CLASSICAL / f"{d}__{v}__{m}.csv").iloc[0]
            lab = pd.read_csv(CLASSICAL / f"{d}__{v}__{m}_labels.csv").set_index("sample_id").loc[
                meta.sample_id, "cluster"].to_numpy()
            cmh = cmh_cluster_disease(lab, meta.label.to_numpy(), meta.study_name.to_numpy()) \
                if meta.label.nunique() > 1 else None
            rows.append({"dataset": d, "version": v, "method": m, "seed": None, "gate": GATE[m],
                         "k_star": int(c.k_star), "k_tested": int(c.k_tested), "loco_median_ari": c.loco_median_ari,
                         "loco_median_ps_transfer": c.loco_median_ps_transfer,
                         "nmi_cluster_cohort": c.nmi_cluster_cohort,
                         "cramers_v_cluster_cohort": cramers_v(meta.study_name.to_numpy(), lab),
                         "cluster_sizes": c.cluster_sizes,
                         "cmh_min_p": min(r["cmh_p"] for r in cmh) if cmh else None})
    U = pd.DataFrame(rows)
    U.to_csv(TABLES / "e1_units.csv", index=False)

    for d in DATASETS:
        per_version = {}
        for v in VERSIONS:
            A = U[(U.dataset == d) & (U.version == v) & (U.method == "ae")]
            P = U[(U.dataset == d) & (U.version == v) & (U.method == "pca")].iloc[0]
            Z = [np.load(UNITS / f"{d}__{v}__ae__{s}_latent.npy") for s in AE_SEEDS]
            ari = {m: per_cohort_ari(d, v, m) for m in ("ae", "pca", "kmeans", "pam_jsd", "dmm")}
            p_cls = [one_sided(ari["ae"], ari[m]) for m in ("kmeans", "pam_jsd", "dmm")]
            holm = multipletests(p_cls, method="holm")[1]
            for m, p, ph in zip(("kmeans", "pam_jsd", "dmm"), p_cls, holm):
                comparisons.append({"dataset": d, "version": v, "comparison": f"ae>{m}", "p": p, "holm_p": ph,
                                    "median_ari_ae": ari["ae"].median(), "median_ari_other": ari[m].median()})
            p_pca = one_sided(ari["ae"], ari["pca"])
            comparisons.append({"dataset": d, "version": v, "comparison": "ae>pca", "p": p_pca, "holm_p": None,
                                "median_ari_ae": ari["ae"].median(), "median_ari_other": ari["pca"].median()})
            per_version[v] = {
                "ae_h1_seeds": int(A.h1_unit.sum()),
                "ae_h1": bool(np.median(A.h1_unit.astype(float)) >= 0.5),
                "ae_k_star": "/".join(map(str, A.k_star)),
                "pca_h1": bool(P.h1_unit), "pca_k_star": int(P.k_star),
                "h2_ari": bool(np.median(A.loco_median_ari) > np.median(A.loco_ari_null_q95)),
                "h2_ps": bool(np.median(A.loco_median_ps_transfer) >= 0.8),
                "h2_nmi": bool(np.median(A.nmi_cluster_cohort) < 0.10),
                "ae_median_loco_ari": float(np.median(A.loco_median_ari)),
                "ae_median_null_q95": float(np.median(A.loco_ari_null_q95)),
                "ae_median_ps_transfer": float(np.median(A.loco_median_ps_transfer)),
                "ae_median_nmi_cohort": float(np.median(A.nmi_cluster_cohort)),
                "ae_beats_pca_p": p_pca, "ae_beats_classical_all": bool(np.all(holm < 0.05)),
                "cka_mean": float(np.mean([linear_cka(a, b) for a, b in itertools.combinations(Z, 2)]))}
        h1 = all(pv["ae_h1"] for pv in per_version.values())
        h1b = h1 and (not all(pv["pca_h1"] for pv in per_version.values())
                      or all(pv["ae_beats_pca_p"] < 0.05 for pv in per_version.values()))
        h2 = h1 and all(pv["h2_ari"] and pv["h2_ps"] and pv["h2_nmi"] for pv in per_version.values())
        for v, pv in per_version.items():
            decisions.append({"dataset": d, "version": v, **pv, "H1": h1, "H1b": h1b, "H2": h2,
                              "ae_gate": GATE["ae"]})
    D, C = pd.DataFrame(decisions), pd.DataFrame(comparisons)
    D.to_csv(TABLES / "e1_decisions.csv", index=False)
    C.to_csv(TABLES / "e1_method_comparisons.csv", index=False)
    pd.set_option("display.width", 250)
    print(D.round(3).to_string(index=False))
    print(C.round(4).to_string(index=False))
    print(U.drop(columns=["cluster_sizes"]).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
