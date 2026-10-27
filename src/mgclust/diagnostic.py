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
from sklearn.ensemble import RandomForestClassifier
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


def _rf(inner, seed):
    """Secondary learner (random forest, 500 trees, as in scripts/03_baseline_classification.py)."""
    return RandomForestClassifier(n_estimators=500, max_features="sqrt", n_jobs=1, random_state=seed)


LEARNERS = {"lasso": _lasso, "rf": _rf}


def fold_predict(Xtr, ytr, Xte, inner, k, kind="ae", seed=0, n_init=10, learner="lasso"):
    """Fit configurations A–D on one training set and return {config: predicted probabilities on Xte}.

    Every step (prevalence filter, CLR, scaling, representation, GMM, classifier) is fitted on the
    training set only; `inner` is the inner CV for the L1 penalty (list of splits or an int).
    """
    make = LEARNERS[learner]
    clr = make_pipeline(PrevalenceFilter(MIN_PREVALENCE), CLRTransformer(), StandardScaler()).fit(Xtr)
    Ftr, Fte = clr.transform(Xtr), clr.transform(Xte)
    rep = representation(kind, seed).fit(Xtr)
    Ztr, Zte = rep.transform(Xtr), rep.transform(Xte)
    zs = StandardScaler().fit(Ztr)
    mix = gmm(k, seed, n_init, COVARIANCE).fit(Ztr)
    Ptr, Pte = mix.predict_proba(Ztr), mix.predict_proba(Zte)

    out = {"A": make(inner, seed).fit(Ftr, ytr).predict_proba(Fte)[:, 1],
           "B": make(inner, seed).fit(zs.transform(Ztr), ytr).predict_proba(zs.transform(Zte))[:, 1],
           "C": make(inner, seed).fit(np.hstack([Ftr, Ptr]), ytr).predict_proba(np.hstack([Fte, Pte]))[:, 1]}
    mixture_pred = np.zeros(len(Xte))
    for c in range(k):
        expert = make(inner, seed).fit(Ftr, ytr, sample_weight=Ptr[:, c] + 1e-6)
        mixture_pred += Pte[:, c] * expert.predict_proba(Fte)[:, 1]
    out["D"] = mixture_pred
    return out


def loco_predict(X, y, cohort, k, kind="ae", seed=0, n_init=10, learner="lasso"):
    """Return {config: out-of-cohort predicted probabilities} for configurations A–D."""
    X, y, cohort = np.asarray(X), np.asarray(y), np.asarray(cohort)
    preds = {c: np.full(len(y), np.nan) for c in ("A", "B", "C", "D")}
    for g in np.unique(cohort):
        tr, te = cohort != g, cohort == g
        inner = [(np.flatnonzero(cohort[tr] != h), np.flatnonzero(cohort[tr] == h)) for h in np.unique(cohort[tr])]
        for c, p in fold_predict(X[tr], y[tr], X[te], inner, k, kind, seed, n_init, learner).items():
            preds[c][te] = p
    return preds
