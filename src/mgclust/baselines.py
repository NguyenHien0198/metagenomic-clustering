"""Baseline diagnostic classifiers (Noi dung 2, configuration A: CLR features).

Both models sit in a Pipeline after PrevalenceFilter + CLRTransformer so every
parameter is learned on the training fold only.
"""
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegressionCV
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from mgclust.preprocess import CLRTransformer, PrevalenceFilter

MIN_PREVALENCE = 0.10
LASSO_CS = np.logspace(-3, 1, 20)


def preprocessing():
    return [("prevalence", PrevalenceFilter(MIN_PREVALENCE)), ("clr", CLRTransformer())]


def lasso(inner_cv=5, seed=0):
    """L1 logistic regression on standardised CLR features; C chosen by inner CV (AUC).

    Mirrors the SIAMCAT default (LASSO on standardised log-abundances) but on CLR.
    `inner_cv` may be an int or a list of (train, test) splits, e.g. leave-cohort-out.
    """
    clf = LogisticRegressionCV(Cs=LASSO_CS, cv=inner_cv, l1_ratios=(1.0,), solver="liblinear",
                               scoring="roc_auc", max_iter=5000, random_state=seed,
                               use_legacy_attributes=False)
    return Pipeline(preprocessing() + [("scale", StandardScaler()), ("clf", clf)])


def random_forest(seed=0, n_jobs=-1):
    """Random forest as in MetAML/SIAMCAT benchmarks (500 trees, sqrt features)."""
    clf = RandomForestClassifier(n_estimators=500, max_features="sqrt", min_samples_leaf=1,
                                 n_jobs=n_jobs, random_state=seed)
    return Pipeline(preprocessing() + [("clf", clf)])


MODELS = {"lasso": lasso, "rf": random_forest}
