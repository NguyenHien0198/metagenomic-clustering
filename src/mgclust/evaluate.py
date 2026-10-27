"""Classification metrics and bootstrap confidence intervals."""
import numpy as np
from sklearn.metrics import (average_precision_score, brier_score_loss, matthews_corrcoef, roc_auc_score,
                             roc_curve)

THRESHOLD = 0.5   # MCC threshold on the predicted probability: fixed, never tuned on the held-out cohort


def sens_at_spec(y, p, spec=0.90):
    """Sensitivity at the threshold giving at least `spec` specificity."""
    fpr, tpr, _ = roc_curve(y, p)
    ok = fpr <= 1 - spec
    return float(tpr[ok].max()) if ok.any() else 0.0


def mcc(y, p, threshold=THRESHOLD):
    return matthews_corrcoef(np.asarray(y), (np.asarray(p) >= threshold).astype(int))


def metrics(y, p):
    y, p = np.asarray(y), np.asarray(p)
    return {
        "auc": roc_auc_score(y, p),
        "auprc": average_precision_score(y, p),
        "mcc": mcc(y, p),
        "sensitivity": float(((p >= THRESHOLD) & (y == 1)).sum() / max((y == 1).sum(), 1)),
        "specificity": float(((p < THRESHOLD) & (y == 0)).sum() / max((y == 0).sum(), 1)),
        "sens_at_spec90": sens_at_spec(y, p),
        "brier": brier_score_loss(y, p),
    }


def _stratified_resample(y, rng):
    idx_pos, idx_neg = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    return np.concatenate([rng.choice(idx_pos, idx_pos.size), rng.choice(idx_neg, idx_neg.size)])


def bootstrap_auc(y, p, n_boot=1000, seed=0, alpha=0.05):
    """Point AUC and percentile CI, resampling cases and controls separately."""
    y, p = np.asarray(y), np.asarray(p)
    rng = np.random.default_rng(seed)
    boots = [roc_auc_score(y[i], p[i]) for i in (_stratified_resample(y, rng) for _ in range(n_boot))]
    lo, hi = np.quantile(boots, [alpha / 2, 1 - alpha / 2])
    return roc_auc_score(y, p), lo, hi


def bootstrap_delta(y, p1, p2, metric=roc_auc_score, n_boot=1000, seed=0, alpha=0.05):
    """Paired bootstrap of metric(p1) - metric(p2) on the same samples."""
    y, p1, p2 = map(np.asarray, (y, p1, p2))
    rng = np.random.default_rng(seed)
    d = []
    for _ in range(n_boot):
        i = _stratified_resample(y, rng)
        d.append(metric(y[i], p1[i]) - metric(y[i], p2[i]))
    lo, hi = np.quantile(d, [alpha / 2, 1 - alpha / 2])
    return metric(y, p1) - metric(y, p2), lo, hi


def bootstrap_delta_auc(y, p1, p2, n_boot=1000, seed=0, alpha=0.05):
    return bootstrap_delta(y, p1, p2, roc_auc_score, n_boot, seed, alpha)


def bootstrap_delta_mcc(y, p1, p2, n_boot=1000, seed=0, alpha=0.05):
    return bootstrap_delta(y, p1, p2, mcc, n_boot, seed, alpha)
