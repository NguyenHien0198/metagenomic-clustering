"""Main-text figures for the manuscript (paper/manuscript.md), from saved results only.

Fig 1  study design (schematic)
Fig 2  E0 calibration: false-positive rates (no structure, gradient) and k = 2 detection, by method and n
Fig 3  E1 existence: prediction strength by k (AE seeds, PCA) with the 0.8 threshold and the Gaussian-null q95
Fig 4  E1 replication (LOCO ARI vs null q95; transfer PS) and E2 per-cohort delta AUC (L1-logistic)
Fig 5  ANCOM-BC2 log fold changes between the AE k = 2 halves (CRC-all, IBD-patients)
(The UMAP maps are made by scripts/10_visualise.py.)

Run: uv run python scripts/14_paper_figures.py
"""
import json

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

from mgclust.data import ROOT  # noqa: E402

TABLES, FIG, UNITS = ROOT / "results" / "tables", ROOT / "paper" / "figures", ROOT / "results" / "e1" / "units"
DATASETS = ("crc_all", "crc_patients", "ibd_patients")
VERSIONS = ("unadjusted", "mmuphin")
AE_SEEDS = tuple(2026 + s for s in range(5))
LABELS = {"crc_all": "CRC-all", "crc_patients": "CRC-patients", "ibd_patients": "IBD-patients",
          "unadjusted": "unadjusted", "mmuphin": "MMUPHin"}

# Reference palette (dataviz skill, references/palette.md), as in scripts/10_visualise.py
SLOT = ("#2a78d6", "#1baf7a", "#eb6834")
CONTEXT, INK, INK2, GRID = "#d4d3cf", "#0b0b0b", "#52514e", "#e6e5e1"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK, "axes.titlesize": 8, "axes.titlecolor": INK,
                     "axes.titlelocation": "left", "axes.titleweight": "bold", "figure.facecolor": "white",
                     "savefig.dpi": 300, "legend.frameon": False})


def clean(ax, grid_axis="x"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis=grid_axis, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)


def save(fig, name):
    FIG.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"{name}.{ext}", bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- Fig 1
def fig1():
    fig, ax = plt.subplots(figsize=(7.2, 3.3))
    ax.set_xlim(0, 100), ax.set_ylim(0, 50), ax.axis("off")
    boxes = [
        (1, "E0  Calibration", [
            "simulated (SparseDOSSA2, template", "from 654 CRC controls)",
            "no structure | gradient |", "k = 2, 3, 4 planted clusters",
            "n = 650 and 1,300; 50 replicates", "",
            "Gate: false-positive rate ≤ 0.10", "at both n"]),
        (34.5, "E1  Existence, replication", [
            "AE-16 (5 seeds), PCA-16 + GMM;", "PAM–JSD, DMM, k-means",
            "unadjusted and MMUPHin", "",
            "H1: k* ≥ 2 (PS ≥ 0.8) and", "       PS > Gaussian-null q95",
            "H2: LOCO ARI > null q95,", "       transfer PS ≥ 0.8,", "       NMI(cluster, cohort) < 0.10"]),
        (68, "E2  Diagnostic value", [
            "CRC, leave-one-cohort-out",
            "A  CLR features (reference)", "B  AE latent only",
            "C  CLR + cluster posteriors", "D  cluster-stratified experts", "",
            "H3: median ΔAUC (C or D − A)", "       ≥ 0.02, Holm p < 0.05"]),
    ]
    for x, title, body in boxes:
        ax.add_patch(FancyBboxPatch((x, 9), 31, 32, boxstyle="round,pad=0,rounding_size=1.5",
                                    fc="white", ec=CONTEXT, lw=1))
        ax.text(x + 1.8, 38.5, title, weight="bold", va="top", fontsize=7.5)
        ax.text(x + 1.8, 33.5, "\n".join(body), va="top", fontsize=6.3, color=INK2, linespacing=1.4)
    for x in (32.2, 65.7):
        ax.annotate("", xy=(x + 2.2, 25), xytext=(x, 25), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=0.8))
    ax.text(1, 47.5, "Data: curatedMetagenomicData 3.20, MetaPhlAn 3 — CRC 10 cohorts (1,314; 660 cases), "
            "IBD 5 cohorts (640 patients)", fontsize=7, color=INK, va="top")
    ax.text(1, 6.5, "Pre-registered 14 Oct 2026 (osf.io/vr5bp) before any clustering of the study data.\n"
            "Prevalence ≥ 10%, zero replacement, CLR, fitted on training data.",
            fontsize=6.5, color=INK2, va="top")
    save(fig, "fig1_design")


# ---------------------------------------------------------------- Fig 2
METHODS = [("pca16_diag", "PCA-16 + GMM"), ("ae16_diag", "AE-16 + GMM"), ("pam_jsd", "PAM–JSD"),
           ("clr_kmeans", "k-means (CLR)"), ("dmm", "DMM (Laplace)")]


def e0_rates():
    rows = []
    for n in (650, 1300):
        S = pd.read_csv(TABLES / f"e0_calibration_summary_registered_n{n}.csv")
        R = pd.read_csv(TABLES / f"e0_classical_runs_registered_n{n}.csv")
        R["gt1"], R["correct"] = R.k_star > 1, R.k_star == R.true_k.fillna(1)
        C = R.groupby(["scenario", "method"]).agg(rate_kstar_gt1=("gt1", "mean"),
                                                  rate_kstar_correct=("correct", "mean")).reset_index()
        for frame in (S, C):
            for m, g in frame.groupby("method"):
                g = g.set_index("scenario")
                k2 = g.loc[[s for s in g.index if s.startswith("clusters_k2")], "rate_kstar_correct"].mean()
                rows.append({"method": m, "n": n, "fpr_plain": g.loc["null_plain", "rate_kstar_gt1"],
                             "fpr_gradient": g.loc["null_gradient", "rate_kstar_gt1"], "detect_k2": k2})
    return pd.DataFrame(rows)


def fig2():
    E = e0_rates()
    E.to_csv(TABLES / "fig2_e0_rates.csv", index=False)
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.3), sharey=True)
    panels = [("fpr_plain", "a  False positives, no structure"), ("fpr_gradient", "b  False positives, gradient"),
              ("detect_k2", "c  Detection, planted k = 2")]
    y = np.arange(len(METHODS))[::-1]
    for ax, (col, title) in zip(axes, panels):
        clean(ax)
        if col != "detect_k2":
            ax.axvspan(0.10, 1.05, color=GRID, alpha=0.5, lw=0)
            ax.axvline(0.10, color=INK2, lw=0.8, ls=(0, (3, 2)))
        for yi, (m, _) in zip(y, METHODS):
            r = E[E.method == m].set_index("n")[col]
            ax.plot([r[650], r[1300]], [yi, yi], color=CONTEXT, lw=1.5, zorder=1)
            ax.scatter(r[650], yi, s=26, color=SLOT[0], zorder=2, edgecolor="white", lw=0.8)
            ax.scatter(r[1300], yi, s=26, color=SLOT[2], zorder=2, edgecolor="white", lw=0.8)
        ax.set_xlim(-0.05, 1.05), ax.set_title(title, fontsize=7.5)
        ax.set_xlabel("rate over 50 replicates")
    axes[0].set_yticks(y, [lbl for _, lbl in METHODS])
    for ax in axes[:2]:
        ax.text(0.12, len(METHODS) - 0.75, "gate 0.10", fontsize=6.5, color=INK2, va="bottom")
        ax.set_ylim(-0.5, len(METHODS) - 0.3)
    handles = [Line2D([], [], marker="o", ls="", color=SLOT[0], label="n = 650"),
               Line2D([], [], marker="o", ls="", color=SLOT[2], label="n = 1,300")]
    axes[2].legend(handles=handles, loc="lower right", fontsize=7)
    save(fig, "fig2_e0_calibration")


# ---------------------------------------------------------------- Fig 3
def unit(d, v, m, s):
    return json.loads((UNITS / f"{d}__{v}__{m}__{s}.json").read_text())


def fig3():
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 3.8), sharex=True, sharey=True)
    for i, v in enumerate(VERSIONS):
        for j, d in enumerate(DATASETS):
            ax = axes[i, j]
            clean(ax, "y")
            ax.axhline(0.8, color=INK2, lw=0.8, ls=(0, (3, 2)))
            for s in AE_SEEDS:
                u = unit(d, v, "ae", s)
                t = pd.DataFrame(u["ps_table"])
                ax.plot(t.k[1:], t.ps_mean[1:], color=SLOT[0], lw=1, alpha=0.55)
                ax.scatter(u["k_tested"], u["ps_null_q95"], marker="_", s=60, color=SLOT[0], lw=1.5, zorder=3)
            u = unit(d, v, "pca", 2026)
            t = pd.DataFrame(u["ps_table"])
            ax.plot(t.k[1:], t.ps_mean[1:], color=SLOT[2], lw=1.5)
            ax.scatter(u["k_tested"], u["ps_null_q95"], marker="_", s=60, color=SLOT[2], lw=1.5, zorder=3)
            ax.set_title(f"{LABELS[d]}, {LABELS[v]}", fontweight="normal")
            ax.set_ylim(0.2, 1.0), ax.set_xticks(range(2, 9))
            if i == 1:
                ax.set_xlabel("k")
            if j == 0:
                ax.set_ylabel("prediction strength")
    axes[0, 0].text(8, 0.815, "threshold 0.8", ha="right", fontsize=6.5, color=INK2)
    handles = [Line2D([], [], color=SLOT[0], lw=1, label="AE-16 + GMM (5 seeds)"),
               Line2D([], [], color=SLOT[2], lw=1.5, label="PCA-16 + GMM"),
               Line2D([], [], color=INK2, marker="_", ls="", ms=9, mew=1.5, label="Gaussian-null q95 at k tested")]
    fig.legend(handles=handles, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.04), fontsize=7)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    save(fig, "fig3_prediction_strength")


# ---------------------------------------------------------------- Fig 4
def fig4():
    U = pd.read_csv(TABLES / "e1_units.csv")
    U = U[U.method == "ae"]
    E2 = pd.read_csv(TABLES / "e2_loco_per_cohort.csv")
    E2 = E2[E2.learner == "lasso"].set_index("cohort")
    fig = plt.figure(figsize=(7.2, 3.4))
    gs = fig.add_gridspec(1, 3, width_ratios=(1, 1, 1.25), wspace=0.12)
    ax_a, ax_b, ax_c = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[2])
    combos = [(d, v) for d in DATASETS for v in VERSIONS]
    y = np.arange(len(combos))[::-1]
    for ax in (ax_a, ax_b):
        clean(ax)
    for yi, (d, v) in zip(y, combos):
        g = U[(U.dataset == d) & (U.version == v)]
        ax_a.scatter(g.loco_median_ari, np.full(len(g), yi), s=16, color=SLOT[0], alpha=0.8, lw=0, zorder=2)
        ax_a.scatter(g.loco_ari_null_q95.median(), yi, marker="|", s=120, color=INK, lw=1.5, zorder=3)
        ax_b.scatter(g.loco_median_ps_transfer, np.full(len(g), yi), s=16, color=SLOT[0], alpha=0.8, lw=0)
    ax_b.axvline(0.8, color=INK2, lw=0.8, ls=(0, (3, 2)))
    ax_a.set_yticks(y, [f"{LABELS[d]}, {LABELS[v]}" for d, v in combos])
    ax_b.set_yticks(y, [""] * len(y))
    ax_a.set_xlim(0, 1), ax_b.set_xlim(0.4, 1)
    ax_a.set_xticks([0, 0.5, 1]), ax_b.set_xticks([0.6, 0.8, 1.0])
    ax_a.set_xlabel("median LOCO ARI"), ax_b.set_xlabel("median transfer PS")
    ax_a.set_title("a  Replication vs null"), ax_b.set_title("b  Transfer PS")
    ax_a.legend(handles=[Line2D([], [], marker="o", ls="", color=SLOT[0], ms=4, label="AE seed"),
                         Line2D([], [], marker="|", ls="", color=INK, ms=8, mew=1.5, label="null q95")],
                loc="upper left", bbox_to_anchor=(0, -0.13), ncol=2, fontsize=6.5)
    ax_b.text(0.79, y[0] + 0.25, "0.8", ha="right", fontsize=6.5, color=INK2)
    # c: per-cohort delta AUC (L1-logistic), seed-averaged predictions with 95% bootstrap CI
    clean(ax_c)
    order = E2.sort_values("n").index
    yc = np.arange(len(order))
    for off, cfg, col in ((0.17, "C", SLOT[1]), (-0.17, "D", SLOT[2])):
        r = E2.loc[order]
        ax_c.errorbar(r[f"dAUC_{cfg}"], yc + off, xerr=[r[f"dAUC_{cfg}"] - r[f"dAUC_{cfg}_lo"],
                                                         r[f"dAUC_{cfg}_hi"] - r[f"dAUC_{cfg}"]],
                      fmt="o", ms=3.5, color=col, ecolor=col, elinewidth=1, capsize=0, label=f"{cfg} − A")
    ax_c.axvline(0, color=INK2, lw=0.8)
    ax_c.axvline(0.02, color=INK2, lw=0.8, ls=(0, (3, 2)))
    ax_c.yaxis.tick_right()
    ax_c.set_yticks(yc, [f"{c} ({E2.loc[c, 'n']})" for c in order])
    ax_c.set_xlabel("ΔAUC vs A (95% CI)")
    ax_c.set_title("c  Diagnostic value, LOCO")
    ax_c.text(0.023, yc[0] - 0.75, "0.02", fontsize=6.5, color=INK2)
    ax_c.legend(loc="upper right", fontsize=6.5, handletextpad=0.2)
    save(fig, "fig4_replication_diagnosis")


# ---------------------------------------------------------------- Fig 5
DRIVERS = ("Bacteroides", "Prevotella", "Ruminococcus", "Faecalibacterium")


def fig5():
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6))
    for ax, d in zip(axes, ("crc_all", "ibd_patients")):
        R = pd.read_csv(TABLES / f"ancombc2_{d}.csv")
        R = R[R.diff_cluster1 | R.taxon.isin(DRIVERS)].sort_values("lfc_cluster1")
        y = np.arange(len(R))
        clean(ax)
        ax.axvline(0, color=INK2, lw=0.8)
        for yi, (_, r) in zip(y, R.iterrows()):
            drv = r.taxon in DRIVERS
            col = SLOT[0] if drv else INK2
            ax.plot([r.lfc_cluster1 - 1.96 * r.se_cluster1, r.lfc_cluster1 + 1.96 * r.se_cluster1], [yi, yi],
                    color=CONTEXT, lw=1.5, zorder=1)
            ax.scatter(r.lfc_cluster1, yi, s=22, zorder=2, color=col if r.diff_cluster1 else "white",
                       edgecolor=col, lw=1)
        ax.set_yticks(y, R.taxon)
        for t, name in zip(ax.get_yticklabels(), R.taxon):
            if name in DRIVERS:
                t.set_color(SLOT[0]), t.set_fontweight("bold")
        ax.set_title(f"{'a' if d == 'crc_all' else 'b'}  {LABELS[d]}")
        ax.set_xlabel("log fold change, cluster 1 vs 0 (95% CI)")
    axes[1].legend(handles=[Line2D([], [], marker="o", ls="", color=INK2, label="Holm q < 0.05"),
                            Line2D([], [], marker="o", ls="", mfc="white", mec=INK2, label="not significant"),
                            Line2D([], [], marker="o", ls="", color=SLOT[0], label="enterotype driver /\nFaecalibacterium")],
                   loc="lower right", fontsize=6.5)
    fig.tight_layout(w_pad=2)
    save(fig, "fig5_ancombc2")


def main():
    fig1(), fig2(), fig3(), fig4(), fig5()
    print("figures written to", FIG)


if __name__ == "__main__":
    main()
