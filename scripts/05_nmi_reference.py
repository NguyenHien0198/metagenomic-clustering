"""Reference values for the cluster-cohort NMI threshold (plan §7, H2(iii)). No real data.
Two clusters, ten cohorts of 130; the share of cluster 2 varies linearly across cohorts.
Run: uv run python scripts/05_nmi_reference.py
"""
import numpy as np
from sklearn.metrics import normalized_mutual_info_score as nmi
rng = np.random.default_rng(0); sizes = [130]*10
def sim(spread, k=2):
    coh, lab = [], []
    for j, n in enumerate(sizes):
        p = 0.5 + spread * (j / 9 - 0.5)        # cluster-2 share ranges 0.5-spread/2 .. 0.5+spread/2
        coh += [j]*n; lab += list(rng.random(n) < p)
    return nmi(coh, lab)
for s in (0, 0.2, 0.4, 0.6, 0.8, 1.0):
    v = [sim(s) for _ in range(200)]
    print(f"cluster share across cohorts {0.5-s/2:.1f}-{0.5+s/2:.1f}: NMI median {np.median(v):.3f}")
# full confounding: cluster = cohort group
coh = np.repeat(range(10), 130); print("cluster = cohorts 1-5 vs 6-10:", round(nmi(coh, coh >= 5), 3))
