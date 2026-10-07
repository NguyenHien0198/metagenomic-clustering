"""Soft clustering in a latent space and tests for whether clusters exist.

prediction_strength follows Tibshirani & Walther (2005): split the data in two
halves, cluster each, and ask how often pairs that the test half puts together
are also put together by the clustering learned on the training half. The
number of clusters is the largest k with mean prediction strength >= 0.8
(k = 1 if none qualifies), so "no discrete structure" is an admissible answer.
"""
import numpy as np
from sklearn.cluster import KMeans
from sklearn.mixture import GaussianMixture

PS_THRESHOLD = 0.8


def gmm(k, seed=0, n_init=10, covariance_type="full"):
    return GaussianMixture(n_components=k, covariance_type=covariance_type, reg_covar=1e-4, n_init=n_init,
                           random_state=seed)


def kmeans(k, seed=0, n_init=10):
    return KMeans(n_clusters=k, n_init=n_init, random_state=seed)


def _ps_once(model_factory, Z, k, rng):
    n = len(Z)
    perm = rng.permutation(n)
    a, b = perm[: n // 2], perm[n // 2:]
    seed = int(rng.integers(1 << 31))
    train_model = model_factory(k, seed).fit(Z[a])
    test_labels = model_factory(k, seed + 1).fit(Z[b]).predict(Z[b])
    pred = train_model.predict(Z[b])
    strengths = []
    for c in np.unique(test_labels):
        idx = np.flatnonzero(test_labels == c)
        m = idx.size
        if m < 2:
            continue
        counts = np.bincount(pred[idx])
        same_pairs = (counts * (counts - 1)).sum() / 2
        strengths.append(same_pairs / (m * (m - 1) / 2))
    return min(strengths) if strengths else 0.0


def prediction_strength(Z, k, method="gmm", n_repeats=50, seed=0, n_init=10, covariance_type="full"):
    """Mean and SD of prediction strength over random half splits (PS = 1 for k = 1).

    n_init matters: with 3 initialisations k-means on CLR under-estimated PS of
    well-separated simulated clusters (0.56 vs 0.79 with 30), see E0 development notes.
    """
    if k == 1:
        return 1.0, 0.0
    factory = {"gmm": lambda kk, s: gmm(kk, s, n_init, covariance_type),
               "kmeans": lambda kk, s: kmeans(kk, s, n_init)}[method]
    rng = np.random.default_rng(seed)
    ps = [_ps_once(factory, np.asarray(Z), k, rng) for _ in range(n_repeats)]
    return float(np.mean(ps)), float(np.std(ps))


def choose_k(Z, ks=range(1, 9), method="gmm", n_repeats=50, seed=0, threshold=PS_THRESHOLD, n_init=10,
             covariance_type="full"):
    """Return k* and a table of (k, PS mean, PS sd, BIC) — BIC only for the GMM."""
    rows = []
    for k in ks:
        mean, sd = prediction_strength(Z, k, method, n_repeats, seed, n_init, covariance_type)
        bic = gmm(k, seed, n_init, covariance_type).fit(Z).bic(Z) if method == "gmm" else np.nan
        rows.append({"k": k, "ps_mean": mean, "ps_sd": sd, "bic": bic})
    ok = [r["k"] for r in rows if r["ps_mean"] >= threshold]
    return max(ok) if ok else 1, rows


def gaussian_null(Z, n=None, seed=0):
    """Single Gaussian with the mean and covariance of Z: data with no clusters (SigClust principle)."""
    Z = np.asarray(Z)
    rng = np.random.default_rng(seed)
    return rng.multivariate_normal(Z.mean(axis=0), np.cov(Z, rowvar=False), size=n or len(Z))
