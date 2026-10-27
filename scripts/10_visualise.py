"""Visualisation and embedding quality for E1 (descriptive; docs/analysis_plan.md v1.2.1 §6).

Maps: UMAP (n_neighbors 15, min_dist 0.1) of the AE-16 latent space (seed 2026) and of PCA-16; colour =
GMM cluster at k_tested (diagonal, 10 initialisations, as in E1), opacity = maximum posterior; companion
maps by disease (CRC-all) and by cohort (small multiples, one highlighted cohort per panel).

Embedding quality: trustworthiness, continuity and kNN preservation at k = 5, 10, 20 for AE-16 (5 seeds),
PCA-16, PCoA (Aitchison, 2-D), t-SNE on CLR (2-D), UMAP on CLR (2-D) and UMAP of the AE latent (2-D),
with the standardised CLR space (the AE input) and the AE latent space (seed 2026) as references.

Run: uv run python scripts/10_visualise.py
"""
import itertools

import matplotlib
import numpy as np
import pandas as pd
import umap

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from sklearn.decomposition import PCA  # noqa: E402
from sklearn.manifold import TSNE, trustworthiness  # noqa: E402
from sklearn.neighbors import NearestNeighbors  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402

from mgclust.clustering import gmm  # noqa: E402
from mgclust.data import ROOT  # noqa: E402
from mgclust.preprocess import CLRTransformer, PrevalenceFilter  # noqa: E402
from mgclust.replication import COVARIANCE  # noqa: E402

UNITS, DATA = ROOT / "results" / "e1" / "units", ROOT / "data" / "e1"
FIG, TABLES = ROOT / "results" / "figures", ROOT / "results" / "tables"
DATASETS = ("crc_all", "crc_patients", "ibd_patients")
VERSIONS = ("unadjusted", "mmuphin")
AE_SEEDS = tuple(2026 + s for s in range(5))
SEED, KNN = 2026, (5, 10, 20)
LABELS = {"crc_all": "CRC, all samples", "crc_patients": "CRC, patients", "ibd_patients": "IBD, patients",
          "unadjusted": "unadjusted", "mmuphin": "MMUPHin-adjusted"}

# Reference palette (dataviz skill, references/palette.md): first three categorical slots, validated
# all-pairs for scatter; neutral grey for context points; text inks for labels.
SLOT = ("#2a78d6", "#1baf7a", "#eb6834")
CONTEXT, INK, INK2, GRID = "#d4d3cf", "#0b0b0b", "#52514e", "#e6e5e1"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK, "axes.titlesize": 8, "axes.titlecolor": INK,
                     "figure.facecolor": "white", "savefig.dpi": 300})


def read(d, v):
    meta = pd.read_csv(DATA / f"{d}_metadata.csv").set_index("sample_id")
    X = pd.read_csv(DATA / f"{d}_{v}.csv.gz").set_index("sample_id").loc[meta.index].to_numpy()
    clr = CLRTransformer().fit_transform(PrevalenceFilter(0.10).fit_transform(X))
    return clr, meta


def knn_preservation(A, B, k):
    na = NearestNeighbors(n_neighbors=k + 1).fit(A).kneighbors(A, return_distance=False)[:, 1:]
    nb = NearestNeighbors(n_neighbors=k + 1).fit(B).kneighbors(B, return_distance=False)[:, 1:]
    return float(np.mean([len(set(a) & set(b)) / k for a, b in zip(na, nb)]))


def quality(ref, emb, k):
    return {"trustworthiness": trustworthiness(ref, emb, n_neighbors=k),
            "continuity": trustworthiness(emb, ref, n_neighbors=k),
            "knn_preservation": knn_preservation(ref, emb, k)}


def scatter(ax, E, colour, alpha=None, size=4):
    ax.scatter(E[:, 0], E[:, 1], c=colour, s=size, linewidths=0, alpha=alpha, rasterized=True)
    ax.set_xticks([]), ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def map_figure(d, v, rep, E, Z, meta):
    """One row per map type: cluster (opacity = max posterior), disease, cohorts as small multiples."""
    k = int(np.load(UNITS / f"{d}__{v}__{rep}__{SEED}_labels.npy").max() + 1)
    mix = gmm(k, SEED, 10, COVARIANCE).fit(Z)
    lab, conf = mix.predict(Z), mix.predict_proba(Z).max(1)
    cohorts = sorted(meta.study_name.unique())
    has_disease = meta.label.nunique() > 1
    ncol = 5
    nrow = 1 + int(np.ceil(len(cohorts) / ncol))
    fig = plt.figure(figsize=(7.2, 1.6 * nrow + 1.2))
    gs = fig.add_gridspec(nrow, ncol, hspace=0.45, wspace=0.08, height_ratios=[1.7] + [1] * (nrow - 1))
    ax = fig.add_subplot(gs[0, 0:2])
    rgba = np.array([matplotlib.colors.to_rgba(SLOT[c]) for c in lab])
    rgba[:, 3] = np.clip(conf, 0.15, 1)
    scatter(ax, E, rgba)
    ax.set_title(f"GMM clusters (k = {k})\nopacity = maximum posterior", loc="left")
    ax.legend(handles=[plt.Line2D([], [], ls="", marker="o", ms=4, color=SLOT[c],
                                  label=f"cluster {c + 1} (n = {(lab == c).sum()})") for c in range(k)],
              frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0), handletextpad=0.2, fontsize=7)
    if has_disease:
        ax = fig.add_subplot(gs[0, 3:5])
        y = meta.label.to_numpy()
        order = np.argsort(y)                                   # draw CRC on top of controls
        scatter(ax, E[order], np.where(y[order] == 1, SLOT[2], CONTEXT))
        ax.set_title("Disease status\n ", loc="left")
        ax.legend(handles=[plt.Line2D([], [], ls="", marker="o", ms=4, color=c, label=t)
                           for c, t in ((CONTEXT, f"control (n = {(y == 0).sum()})"),
                                        (SLOT[2], f"CRC (n = {(y == 1).sum()})"))],
                  frameon=False, loc="upper left", bbox_to_anchor=(0, 0), handletextpad=0.2, fontsize=7, ncol=2)
    for i, g in enumerate(cohorts):
        ax = fig.add_subplot(gs[1 + i // ncol, i % ncol])
        m = (meta.study_name == g).to_numpy()
        scatter(ax, E[~m], CONTEXT, size=2)
        scatter(ax, E[m], SLOT[0], size=3)
        ax.set_title(f"{g}\nn = {m.sum()}", loc="left", fontsize=7)
    fig.suptitle(f"UMAP of the {'AE-16 latent space' if rep == 'ae' else 'PCA-16 space'} — "
                 f"{LABELS[d]}, {LABELS[v]}", x=0.125, ha="left", fontsize=9)
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"e1_umap_{rep}_{d}_{v}.{ext}", bbox_inches="tight")
    plt.close(fig)


def quality_figure(Q):
    """Dot plot: methods x metric, k = 10, CLR reference, one row of panels per dataset (unadjusted)."""
    q = Q[(Q.reference == "clr") & (Q.k == 10) & (Q.version == "unadjusted")]
    q = q.groupby(["dataset", "embedding"])[["trustworthiness", "continuity", "knn_preservation"]].mean()
    order = ["AE-16", "PCA-16", "PCoA (Aitchison, 2-D)", "t-SNE on CLR (2-D)", "UMAP on CLR (2-D)",
             "UMAP of AE latent (2-D)"]
    metrics = ("trustworthiness", "continuity", "knn_preservation")
    fig, axes = plt.subplots(len(DATASETS), 3, figsize=(7.2, 1.3 * len(DATASETS) + 0.4), sharey=True)
    for (i, d), (j, m) in itertools.product(enumerate(DATASETS), enumerate(metrics)):
        ax = axes[i, j]
        vals = q.loc[d].reindex(order)[m]
        ys = np.arange(len(order))[::-1]                      # first method at the top
        ax.hlines(ys, 0 if m == "knn_preservation" else 0.5, vals, color=GRID, lw=1)
        ax.plot(vals, ys, "o", ms=4, color=SLOT[0])
        for yy, val in zip(ys, vals):
            ax.text(val, yy, f" {val:.2f}", va="center", fontsize=6, color=INK2)
        ax.set_xlim(0 if m == "knn_preservation" else 0.5, 1.08)
        ax.set_yticks(ys, order) if j == 0 else ax.tick_params(labelleft=False)
        ax.tick_params(length=0)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        if i == 0:
            ax.set_title({"knn_preservation": "kNN preservation"}.get(m, m.capitalize()) + " (k = 10)", loc="left")
        if j == 2:
            ax.text(1.08, 0.5, LABELS[d], transform=ax.transAxes, rotation=270, va="center", color=INK2)
    fig.suptitle("Neighbourhood preservation relative to the standardised CLR space (unadjusted)",
                 x=0.02, ha="left", fontsize=9)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"e1_embedding_quality.{ext}", bbox_inches="tight")
    plt.close(fig)


def main():
    FIG.mkdir(parents=True, exist_ok=True)
    rows = []
    for d, v in itertools.product(DATASETS, VERSIONS):
        clr, meta = read(d, v)
        ref = {"clr": StandardScaler().fit_transform(clr),
               "ae_latent": np.load(UNITS / f"{d}__{v}__ae__{SEED}_latent.npy").astype(float)}
        emb = {f"AE-16|{s}": np.load(UNITS / f"{d}__{v}__ae__{s}_latent.npy").astype(float) for s in AE_SEEDS}
        emb["PCA-16|"] = np.load(UNITS / f"{d}__{v}__pca__{SEED}_latent.npy").astype(float)
        emb["PCoA (Aitchison, 2-D)|"] = PCA(2, random_state=SEED).fit_transform(clr)
        emb["t-SNE on CLR (2-D)|"] = TSNE(2, perplexity=30, init="pca", random_state=SEED).fit_transform(ref["clr"])
        um = dict(n_neighbors=15, min_dist=0.1, random_state=SEED)
        emb["UMAP on CLR (2-D)|"] = umap.UMAP(**um).fit_transform(ref["clr"])
        emb["UMAP of AE latent (2-D)|"] = umap.UMAP(**um).fit_transform(ref["ae_latent"])
        umap_pca = umap.UMAP(**um).fit_transform(emb["PCA-16|"])
        for (name, E), (rname, R), k in itertools.product(emb.items(), ref.items(), KNN):
            if rname == "ae_latent" and name.startswith("AE-16"):
                continue                                  # the reference itself / another seed's latent
            label, seed = name.split("|")
            rows.append({"dataset": d, "version": v, "embedding": label, "seed": seed or None,
                         "reference": rname, "k": k, **quality(R, E, k)})
        map_figure(d, v, "ae", emb["UMAP of AE latent (2-D)|"], ref["ae_latent"], meta)
        map_figure(d, v, "pca", umap_pca, emb["PCA-16|"], meta)
        print(d, v, "done", flush=True)
    Q = pd.DataFrame(rows)
    Q.to_csv(TABLES / "e1_embedding_quality.csv", index=False)
    quality_figure(Q)
    s = Q[(Q.k == 10)].groupby(["dataset", "version", "reference", "embedding"])[
        ["trustworthiness", "continuity", "knn_preservation"]].mean().round(3)
    print(s.to_string())


if __name__ == "__main__":
    main()
