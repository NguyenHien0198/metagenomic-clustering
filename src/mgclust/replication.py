"""E1 — existence (H1), added value of depth (H1b) and cross-cohort reproducibility (H2).

Representations are fitted on training cohorts only; GMMs use the configuration
fixed in the analysis plan (diagonal covariance).
"""
import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.contingency_tables import StratifiedTable

from mgclust.autoencoder import AutoencoderEmbedding
from mgclust.clustering import choose_k, gaussian_null, gmm, prediction_strength
from mgclust.preprocess import CLRTransformer, PrevalenceFilter

LATENT_DIM = 16
COVARIANCE = "diag"


def representation(kind, seed=0, latent_dim=LATENT_DIM):
    """'ae' (proposed) or 'pca' (matched linear comparator), after prevalence filter + CLR."""
    steps = [PrevalenceFilter(0.10), CLRTransformer()]
    if kind == "ae":
        steps.append(AutoencoderEmbedding(latent_dim=latent_dim, seed=seed))
    elif kind == "pca":
        steps += [StandardScaler(), PCA(n_components=latent_dim, random_state=seed)]
    else:
        raise ValueError(kind)
    return make_pipeline(*steps)


def cramers_v(a, b):
    tab = pd.crosstab(a, b).to_numpy()
    if min(tab.shape) < 2:
        return 0.0
    chi2 = chi2_contingency(tab, correction=False)[0]
    return float(np.sqrt(chi2 / (tab.sum() * (min(tab.shape) - 1))))


def cmh_cluster_disease(cluster, disease, cohort):
    """Cochran–Mantel–Haenszel test of cluster x disease stratified by cohort (2 x 2 per cluster vs rest)."""
    out = []
    for c in np.unique(cluster):
        tables = []
        for g in np.unique(cohort):
            m = cohort == g
            t = pd.crosstab(cluster[m] == c, disease[m]).reindex(index=[True, False], columns=[1, 0], fill_value=0)
            if t.to_numpy().sum() > 0 and (t.sum(axis=1) > 0).all() and (t.sum(axis=0) > 0).all():
                tables.append(t.to_numpy().astype(float))
        if tables:
            st = StratifiedTable(tables)
            r = st.test_null_odds()
            out.append({"cluster": int(c), "pooled_or": st.oddsratio_pooled, "cmh_p": r.pvalue})
    return out


def existence(X, cohort, kind, seed=0, ks=range(1, 9), n_repeats=50, n_null=100, null_repeats=20, n_init=10):
    """H1 / H1b on one dataset: k* by prediction strength, PS at k* vs Gaussian null, confounding diagnostics."""
    Z = representation(kind, seed).fit_transform(X)
    k_star, table = choose_k(Z, ks, "gmm", n_repeats, seed, n_init=n_init, covariance_type=COVARIANCE)
    res = {"kind": kind, "seed": seed, "k_star": k_star, "ps_table": table}
    k_test = k_star if k_star > 1 else max(table[1:], key=lambda r: r["ps_mean"])["k"]
    observed = next(r["ps_mean"] for r in table if r["k"] == k_test)
    null = [prediction_strength(gaussian_null(Z, seed=seed + 1000 + i), k_test, "gmm", null_repeats, seed + i,
                                n_init=n_init, covariance_type=COVARIANCE)[0] for i in range(n_null)]
    res.update({"k_tested": k_test, "ps_observed": observed, "ps_null_q95": float(np.quantile(null, 0.95)),
                "ps_null_p": float((1 + np.sum(np.array(null) >= observed)) / (1 + n_null))})
    lab = gmm(k_test, seed, n_init, COVARIANCE).fit(Z).predict(Z)
    res.update({"nmi_cluster_cohort": normalized_mutual_info_score(cohort, lab),
                "cramers_v_cluster_cohort": cramers_v(cohort, lab)})
    return res, Z, lab


def loco_latent_ari(Z, cohort, k, seed=0, n_init=10):
    """Transfer-vs-de-novo ARI per held-out cohort in a fixed latent space (used for the Gaussian null)."""
    out = []
    for g in np.unique(cohort):
        src, tgt = cohort != g, cohort == g
        transferred = gmm(k, seed, n_init, COVARIANCE).fit(Z[src]).predict(Z[tgt])
        de_novo = gmm(k, seed + 1, n_init, COVARIANCE).fit(Z[tgt]).predict(Z[tgt])
        out.append(adjusted_rand_score(transferred, de_novo))
    return np.array(out)


def transfer_prediction_strength(de_novo, transferred):
    """Prediction strength with the source-cohort model as the 'training' clustering and the
    held-out cohort's own clustering as the 'test' clustering (Tibshirani & Walther 2005, with the
    random half-split replaced by the cohort split). More stable than splitting a small cohort in two:
    within-cohort PS on ~130-sample cohorts reached 0.8 in only 10-20% of cohorts on simulated data
    with real, well-separated clusters (scripts/test_pipeline_e1_e2.py)."""
    strengths = []
    for c in np.unique(de_novo):
        idx = np.flatnonzero(de_novo == c)
        m = idx.size
        if m < 2:
            continue
        counts = np.bincount(transferred[idx])
        strengths.append((counts * (counts - 1)).sum() / (m * (m - 1)))
    return float(min(strengths)) if strengths else 0.0


def loco_replication(X, cohort, kind, k, seed=0, ps_repeats=50, n_init=10):
    """H2: for each held-out cohort, fit representation + GMM on the other cohorts, transfer labels, and
    compare with clustering the held-out cohort alone (same k, same representation)."""
    rows = []
    for g in np.unique(cohort):
        src, tgt = cohort != g, cohort == g
        rep = representation(kind, seed).fit(X[src])
        Zs, Zt = rep.transform(X[src]), rep.transform(X[tgt])
        transferred = gmm(k, seed, n_init, COVARIANCE).fit(Zs).predict(Zt)
        de_novo = gmm(k, seed + 1, n_init, COVARIANCE).fit(Zt).predict(Zt)
        rows.append({"kind": kind, "seed": seed, "held_out": g, "n": int(tgt.sum()), "k": k,
                     "ari": adjusted_rand_score(transferred, de_novo),
                     "nmi": normalized_mutual_info_score(transferred, de_novo),
                     "ps_transfer": transfer_prediction_strength(de_novo, transferred),
                     "ps_target": prediction_strength(Zt, k, "gmm", ps_repeats, seed, n_init, COVARIANCE)[0]})
    return pd.DataFrame(rows)


def loco_null(Z, cohort, k, n_null=100, seed=0, n_init=10):
    """Null distribution of the median LOCO ARI on Gaussian data matching the latent mean/covariance."""
    return np.array([np.median(loco_latent_ari(gaussian_null(Z, seed=seed + i), cohort, k, seed + i, n_init))
                     for i in range(n_null)])
