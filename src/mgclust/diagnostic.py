"""E2 — diagnostic value of cluster information (H3), leave-one-cohort-out.

Configurations (same L1-logistic learner, C chosen by inner leave-cohort-out CV):
  A  CLR features (reference; also in scripts/03_baseline_classification.py)
  B  latent representation only (descriptive: how much diagnostic signal the
     unsupervised latent space retains)
  C  CLR features + GMM posterior membership probabilities
  D  cluster-stratified mixture of experts on CLR features: one classifier per
     cluster, trained with the cluster posterior as sample weight; prediction =
     posterior-weighted average

C and D keep the features of A and only add cluster information, so H3 tests the
value of the clusters rather than the information loss of the latent space. On
simulated pipeline-test data a latent-only model (B) reached LOCO AUC 0.53 while
CLR features (A) reached 0.76: the unsupervised latent space keeps the dominant
variation (clusters, cohort) and discards the weaker disease signal.
"""
import numpy as np
from sklearn.linear_model import LogisticRegressionCV
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from mgclust.baselines import LASSO_CS, MIN_PREVALENCE
from mgclust.clustering import gmm
from mgclust.preprocess import CLRTransformer, PrevalenceFilter
from mgclust.replication import COVARIANCE, representation


def _lasso(inner, seed):
    return LogisticRegressionCV(Cs=LASSO_CS, cv=inner, l1_ratios=(1.0,), solver="liblinear", scoring="roc_auc",
                                max_iter=5000, random_state=seed, use_legacy_attributes=False)


def loco_predict(X, y, cohort, k, kind="ae", seed=0, n_init=10):
    """Return {config: out-of-cohort predicted probabilities} for configurations A–D."""
    X, y, cohort = np.asarray(X), np.asarray(y), np.asarray(cohort)
    preds = {c: np.full(len(y), np.nan) for c in ("A", "B", "C", "D")}
    for g in np.unique(cohort):
        tr, te = cohort != g, cohort == g
        inner = [(np.flatnonzero(cohort[tr] != h), np.flatnonzero(cohort[tr] == h)) for h in np.unique(cohort[tr])]

        clr = make_pipeline(PrevalenceFilter(MIN_PREVALENCE), CLRTransformer(), StandardScaler()).fit(X[tr])
        Ftr, Fte = clr.transform(X[tr]), clr.transform(X[te])
        rep = representation(kind, seed).fit(X[tr])
        Ztr, Zte = rep.transform(X[tr]), rep.transform(X[te])
        zs = StandardScaler().fit(Ztr)
        mix = gmm(k, seed, n_init, COVARIANCE).fit(Ztr)
        Ptr, Pte = mix.predict_proba(Ztr), mix.predict_proba(Zte)

        preds["A"][te] = _lasso(inner, seed).fit(Ftr, y[tr]).predict_proba(Fte)[:, 1]
        preds["B"][te] = _lasso(inner, seed).fit(zs.transform(Ztr), y[tr]).predict_proba(zs.transform(Zte))[:, 1]
        preds["C"][te] = _lasso(inner, seed).fit(np.hstack([Ftr, Ptr]), y[tr]).predict_proba(np.hstack([Fte, Pte]))[:, 1]
        mixture_pred = np.zeros(te.sum())
        for c in range(k):
            expert = _lasso(inner, seed).fit(Ftr, y[tr], sample_weight=Ptr[:, c] + 1e-6)
            mixture_pred += Pte[:, c] * expert.predict_proba(Fte)[:, 1]
        preds["D"][te] = mixture_pred
    return preds
