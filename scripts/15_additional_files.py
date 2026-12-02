"""Additional files for the manuscript (paper/manuscript.md), assembled from saved results only.

AF1  deviations and clarifications (copy of docs/deviations.md; converted to PDF/Word at submission)
AF2  cohorts and data: selection flow, cohort description, near-duplicates, PERMANOVA          (xlsx)
AF3  E0 calibration: per-replicate runs and summaries for all five methods                    (xlsx)
AF4  E1: decisions, per-unit results, classical baselines, comparisons, gap statistic, quality (xlsx)
AF5  Fig. S1: UMAP maps of the AE-16 and PCA-16 latent spaces                                  (pdf)
AF6  E2: LOCO tests and per-cohort results, within-cohort CV, MaAsLin2 interaction            (xlsx)
AF7  exploratory analyses: H1 variants, LOCO of the per-cohort-standardised split, ANCOM-BC2, VAE + silhouette (xlsx)
Each workbook starts with a README sheet describing its sheets.

Run: uv run python scripts/15_additional_files.py
"""
import shutil

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

from mgclust.data import ROOT  # noqa: E402

T, FIG, OUT = ROOT / "results" / "tables", ROOT / "results" / "figures", ROOT / "paper" / "additional_files"
DATASETS = ("crc_all", "crc_patients", "ibd_patients")
VERSIONS = ("unadjusted", "mmuphin")

WORKBOOKS = {
    "AF2_cohorts_and_data": [
        ("selection_flow", "selection_flow.csv", "Samples and subjects per study at each inclusion step (R/01_build_dataset.R)"),
        ("cohorts", "describe_cohorts.csv", "Per-cohort description: n, cases/controls, age, sex, BMI, sequencing depth, richness"),
        ("eligibility", "cohort_summary.csv", "Analysis cohorts and eligibility for diagnosis (≥ 20 cases and controls) and patient clustering"),
        ("near_dup_crc", "crc_near_duplicates.csv", "CRC sample pairs with Pearson r > 0.99 on log10 abundance (removed)"),
        ("near_dup_ibd", "ibd_near_duplicates.csv", "IBD sample pairs with Pearson r > 0.99 on log10 abundance (removed)"),
        ("permanova", "permanova.csv", "PERMANOVA (Aitchison, marginal) R² of cohort and disease"),
    ],
    "AF3_E0_calibration": [
        ("summary_by_method", "fig2_e0_rates.csv", "False-positive rates (no structure, gradient) and k = 2 detection by method and n (Fig. 2)"),
        ("ae_pca_kmeans_n650", "e0_calibration_runs_registered_n650.csv", "AE-16, PCA-16, k-means per replicate, n = 650: k*, PS by k, ARI"),
        ("ae_pca_kmeans_n1300", "e0_calibration_runs_registered_n1300.csv", "AE-16, PCA-16, k-means per replicate, n = 1,300"),
        ("summary_n650", "e0_calibration_summary_registered_n650.csv", "AE-16, PCA-16, k-means per scenario, n = 650"),
        ("summary_n1300", "e0_calibration_summary_registered_n1300.csv", "AE-16, PCA-16, k-means per scenario, n = 1,300"),
        ("pam_dmm_n650", "e0_classical_runs_registered_n650.csv", "PAM–JSD and DMM per replicate, n = 650"),
        ("pam_dmm_n1300", "e0_classical_runs_registered_n1300.csv", "PAM–JSD and DMM per replicate, n = 1,300 (DMM PS at k* dropped, Additional file 1 A1)"),
    ],
    "AF4_E1_existence_replication": [
        ("decisions", "e1_decisions.csv", "H1, H1b, H2 per dataset and version, with the statistics entering each rule"),
        ("units", "e1_units.csv", "Per unit (dataset × version × method × seed): k*, PS vs null, LOCO ARI vs null, transfer PS, NMI, CMH"),
        ("classical", "e1_classical_summary.csv", "PAM–JSD and DMM: k*, Laplace/PS by k, LOCO, NMI"),
        ("comparisons", "e1_method_comparisons.csv", "Paired Wilcoxon tests of per-cohort LOCO ARI: AE vs PCA and vs classical baselines (Holm)"),
        ("gap_statistic", "e1_gap_statistic.csv", "k chosen by the gap statistic (1-SE rule)"),
        ("gap_curves", "e1_gap_curves.csv", "Gap statistic and SE by k"),
        ("embedding_quality", "e1_embedding_quality.csv", "Trustworthiness, continuity, kNN preservation of embeddings at k = 5, 10, 20"),
    ],
    "AF6_E2_diagnosis": [
        ("loco_tests", "e2_loco_tests.csv", "H3 tests: median ΔAUC, cohorts improved, Wilcoxon and Holm p, median ΔMCC"),
        ("loco_per_cohort", "e2_loco_per_cohort.csv", "Per held-out cohort and learner: AUC, AUPRC, MCC, sensitivity, specificity, Brier for A–D; ΔAUC/ΔMCC with 95% CI"),
        ("within_cohort", "e2_within_per_cohort.csv", "Within-cohort repeated 5-fold CV (L1-logistic): AUC A–D and Nadeau–Bengio tests"),
        ("reference_loco", "baseline_loco.csv", "Configuration A before registration (LOCO; plan §10)"),
        ("maaslin2_interaction", "maaslin2_interaction_summary.csv", "MaAsLin2 cluster × disease interaction per species (exploratory)"),
        ("maaslin2_all", "maaslin2_all_results.csv", "MaAsLin2 all terms (cluster, disease, interaction) per species and version"),
    ],
    "AF7_exploratory": [
        ("h1_summary", "exploratory_h1_summary.csv", "H1 under four variants: full-covariance GMM, latent 8, no low-depth cohorts, per-cohort standardisation"),
        ("h1_units", "exploratory_h1_units.csv", "Per unit of the H1 variants"),
        ("loco_cohort_std", "exploratory_loco_cohort_std.csv", "LOCO replication of the per-cohort-standardised CRC-all AE split"),
        ("ancombc2_drivers", "ancombc2_enterotype_drivers.csv", "Enterotype drivers and Faecalibacterium: LFC between AE halves; ARI with PAM–JSD"),
        ("ancombc2_crc_all", "ancombc2_crc_all.csv", "ANCOM-BC2 all genera, CRC-all (cluster + disease, random intercept cohort)"),
        ("ancombc2_ibd", "ancombc2_ibd_patients.csv", "ANCOM-BC2 all genera, IBD-patients"),
        ("vae2_summary", "vae_silhouette_summary_l2r.csv", "VAE (2-d latent, CLR + robust scaling) + K-means, K by silhouette (2-20, min cluster 5%): summary per simulated scenario (n = 650)"),
        ("vae2_sim", "vae_silhouette_sim_l2r.csv", "VAE 2-d + silhouette: per simulated dataset, with Gaussian-null quantiles"),
        ("vae2_real", "vae_silhouette_real_l2r.csv", "VAE 2-d + silhouette: per real dataset and seed (unadjusted), with Gaussian-null quantiles"),
        ("vae16_summary", "vae_silhouette_summary.csv", "Sensitivity: VAE 16-d latent (CLR + z-scores) + silhouette, summary per simulated scenario"),
        ("vae16_sim", "vae_silhouette_sim.csv", "Sensitivity: VAE 16-d + silhouette, per simulated dataset"),
        ("vae16_real", "vae_silhouette_real.csv", "Sensitivity: VAE 16-d + silhouette, per real dataset and seed"),
    ],
}


def workbook(name, sheets):
    with pd.ExcelWriter(OUT / f"{name}.xlsx", engine="openpyxl") as xw:
        pd.DataFrame([(s, d, f"results/tables/{f}") for s, f, d in sheets],
                     columns=["sheet", "content", "source"]).to_excel(xw, sheet_name="README", index=False)
        for sheet, f, _ in sheets:
            pd.read_csv(T / f).to_excel(xw, sheet_name=sheet, index=False)


def umap_pdf():
    with PdfPages(OUT / "AF5_FigS1_UMAP_maps.pdf") as pdf:
        for rep in ("ae", "pca"):
            for d in DATASETS:
                for v in VERSIONS:
                    img = plt.imread(FIG / f"e1_umap_{rep}_{d}_{v}.png")
                    fig, ax = plt.subplots(figsize=(8.27, 11.69 * img.shape[0] / img.shape[1] + 0.6))
                    ax.imshow(img), ax.axis("off")
                    ax.set_title(f"Fig. S1 — {'AE-16' if rep == 'ae' else 'PCA-16'}, {d}, {v}", fontsize=9, loc="left")
                    pdf.savefig(fig, bbox_inches="tight", dpi=200)
                    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    shutil.copy(ROOT / "docs" / "deviations.md", OUT / "AF1_deviations.md")
    for name, sheets in WORKBOOKS.items():
        workbook(name, sheets)
    umap_pdf()
    for p in sorted(OUT.iterdir()):
        print(f"{p.name:45s} {p.stat().st_size / 1e6:6.2f} MB")


if __name__ == "__main__":
    main()
