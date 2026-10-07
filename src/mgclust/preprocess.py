"""Compositional preprocessing as scikit-learn transformers.

Every parameter (which species survive the prevalence filter, the pseudo-count)
is estimated in fit() on the training fold only, so the steps can sit inside a
Pipeline without leaking information from test samples.
"""
import numpy as np
from sklearn.base import BaseEstimator, TransformerMixin


class PrevalenceFilter(BaseEstimator, TransformerMixin):
    """Keep features present (> detection) in at least `min_prevalence` of training samples."""

    def __init__(self, min_prevalence=0.10, detection=0.0):
        self.min_prevalence = min_prevalence
        self.detection = detection

    def fit(self, X, y=None):
        X = np.asarray(X, dtype=float)
        self.prevalence_ = (X > self.detection).mean(axis=0)
        self.support_ = self.prevalence_ >= self.min_prevalence
        return self

    def transform(self, X):
        return np.asarray(X, dtype=float)[:, self.support_]


class CLRTransformer(BaseEstimator, TransformerMixin):
    """Close each sample to proportions, replace zeros, then centred log-ratio.

    zero_replacement='half_min' adds half of the smallest non-zero proportion seen
    in training (a common pseudo-count choice); 'multiplicative' uses the
    multiplicative replacement of Martin-Fernandez et al. (2003) with that delta.
    """

    def __init__(self, zero_replacement="multiplicative"):
        self.zero_replacement = zero_replacement

    def fit(self, X, y=None):
        P = self._close(np.asarray(X, dtype=float))
        self.delta_ = 0.5 * P[P > 0].min()
        return self

    def transform(self, X):
        P = self._close(np.asarray(X, dtype=float))
        if self.zero_replacement == "half_min":
            P = self._close(P + self.delta_)
        elif self.zero_replacement == "multiplicative":
            zeros = P == 0
            n_zero = zeros.sum(axis=1, keepdims=True)
            P = np.where(zeros, self.delta_, P * (1 - n_zero * self.delta_))
        else:
            raise ValueError(f"unknown zero_replacement: {self.zero_replacement}")
        L = np.log(P)
        return L - L.mean(axis=1, keepdims=True)

    @staticmethod
    def _close(X):
        s = X.sum(axis=1, keepdims=True)
        s[s == 0] = 1.0
        return X / s
