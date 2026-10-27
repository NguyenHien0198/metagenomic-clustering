# E1 on real data — existence (H1), added value of depth (H1b), reproducibility (H2)

Run 27 Oct 2026, 11:24–17:46 (`scripts/run_e1.sh`). The Python part (AE, PCA, k-means) took 1.5 h; the R part (PAM–JSD, DMM) took 6.4 h, almost all of it DMM.

All 42 Python units completed: 3 datasets × 2 versions × (5 AE seeds + PCA + k-means). All 12 classical jobs completed.

Decisions follow `docs/analysis_plan.md` v1.2.1 §7 and are computed with `scripts/08_e1_summary.py`. The outputs are:
- `results/tables/e1_decisions.csv`
- `results/tables/e1_method_comparisons.csv`
- `results/tables/e1_units.csv`
- `results/tables/e1_classical_summary.csv`

E0 gate (`docs/e0_development_notes.md` §8): only PCA-16 + GMM passed. For AE-16, k-means, PAM–JSD and DMM, the conclusions below are reported but are **not interpretable** as registered.

## 1. Decisions

| Dataset | H1 | H1b | H2 | AE seeds with H1 met (unadj. / MMUPHin) | AE k* per seed (unadj. / MMUPHin) | PCA k* |
|---|---|---|---|---|---|---|
| CRC-all | no | no | no | 1/5 / 1/5 | 2,1,2,1,2 / 1,1,1,2,2 | 1 / 1 |
| CRC-patients | no | no | no | 1/5 / 0/5 | 1,1,1,1,2 / 1,1,1,1,2 | 1 / 1 |
| IBD-patients | no | no | no | 0/5 / 0/5 | 1,1,1,1,1 / 1,2,1,1,1 | 1 / 1 |

How to read the table:
- **H1 is not supported in any dataset.** When an AE seed reaches k* = 2, its prediction strength (PS) sits barely above the 0.8 threshold (0.81–0.87). That PS lies inside the Gaussian null in most seeds: the null q95 is 0.80–0.85. Only 2 of the 30 AE units have both k* = 2 and p ≤ 0.05. Two further units have p = 0.01 at the best-PS k, but there k* = 1 because PS < 0.8.
- **PCA-16 + GMM, the only method that passed the gate, gives k* = 1 in all six dataset × version combinations.** It is the interpretable result: no discrete structure of the kind PCA + GMM can detect. In E0 this means strongly separated k = 2 would have been detected about 23–31% of the time, so the absence of clusters is not strong evidence against weak structure.
- **IBD-patients, PCA at k = 2:** PS 0.70 against a null q95 of 0.63 (p = 0.01 unadjusted; 0.04 adjusted). This is more structure than the null at k = 2, but it stays below the 0.8 threshold, so k* = 1. It is exploratory and not a registered decision.

## 2. Replication and confounding (AE, median over seeds)

| Dataset, version | Median LOCO ARI | Null q95 | Transfer PS | NMI cluster–cohort | Linear CKA across seeds |
|---|---|---|---|---|---|
| CRC-all, unadj. | 0.30 | 0.56 | 0.56 | 0.042 | 0.88 |
| CRC-all, MMUPHin | 0.23 | 0.63 | 0.56 | 0.030 | 0.88 |
| CRC-patients, unadj. | 0.32 | 0.49 | 0.62 | 0.055 | 0.88 |
| CRC-patients, MMUPHin | 0.37 | 0.56 | 0.57 | 0.047 | 0.88 |
| IBD-patients, unadj. | 0.48 | 0.68 | 0.60 | 0.048 | 0.88 |
| IBD-patients, MMUPHin | 0.61 | 0.77 | 0.74 | 0.032 | 0.87 |

How to read the table:
- **LOCO ARI is below the null q95 everywhere.** A Gaussian with the same mean and covariance reproduces the same agreement between transferred and de novo partitions, so the "replication" reflects the shape of the continuous distribution, not discrete clusters.
- **Transfer PS is below 0.8 everywhere.** The same holds for every classical method: 0.50–0.68 for PAM, 0–0.19 for DMM, 0.52–0.76 for k-means.
- **Cluster–cohort NMI is below 0.10** for the AE, PCA, k-means and PAM partitions. The exception is PAM–JSD on IBD-patients unadjusted (0.23).
- **DMM:** NMI with cohort is 0.14–0.27. Its Laplace criterion picks k = 6–8 in every dataset, as it did on every null dataset in E0.
- **Cluster vs disease (CRC-all):** the k = 2 AE partitions are associated with CRC status within cohorts (CMH p < 0.005 in all 10 units; e.g. pooled OR 0.52 / 1.93 for seed 2026, unadjusted). Since the clusters are not distinct, this association reflects the position of samples along the main continuous axis of variation.

## 3. Method comparisons (per-cohort LOCO ARI, paired Wilcoxon, one-sided)

- **AE > PCA:** p < 0.05 in 5 of 6 dataset × version combinations; IBD unadjusted gives p = 0.06.
  - This does not establish H1b, because H1 does not hold.
  - It is also expected: PCA's k = 2 split is unstable (median ARI 0.00–0.16) because there is no k = 2 structure along the leading components.
  - The AE's k = 2 split is more stable but no more stable than its own Gaussian null.
- **AE > classical baselines (Holm over 3):** not significant in any combination.
  - k-means on CLR has a higher median LOCO ARI than the AE in five of six combinations (0.41–0.72 vs 0.21–0.38).
  - In E0, k-means found k = 2 on 76–100% of null datasets, so its replication only shows that it splits a continuous distribution the same way each time.

## 4. Consequences for E2

- H1 is not supported for CRC. Therefore, as registered (§7), configurations C and D use the BIC-optimal k ≥ 2 of each AE seed, and H3 is reported as **exploratory**.
- BIC decreases monotonically up to the largest k in the grid, so k = 8 is chosen for all five seeds (`results/e2/k_choice.json`).
- This k reflects the BIC behaviour of a GMM on continuous data (more components always fit a non-Gaussian density better). It does not indicate eight clusters.

## 5. Implementation notes

- The per-seed AE decisions use the majority (median of binary decisions) over seeds, as registered.
- LOCO ARI, transfer PS and NMI are taken as medians over seeds. The registration says "decisions use the median over seeds" and does not say at which level; the conclusions do not change at any level, because every seed fails H2(i) and H2(ii).
- For H1b(ii) and the comparisons with classical methods, the AE per-cohort ARI is the median over the 5 seeds.
- H1b(ii) is required in both versions, consistent with the other rules.

## 6. Gap statistic (secondary k criterion)

Computed with `scripts/09_gap_statistic.py`; outputs are `results/tables/e1_gap_statistic.csv` and `e1_gap_curves.csv`. The method is Tibshirani et al. (2001): the reference is a uniform distribution over the box aligned with the principal components, with B = 50, and k is chosen by the 1-SE rule over k = 1..8.

| Dataset, version | AE-16 (5 seeds) | PCA-16 | k-means on CLR |
|---|---|---|---|
| CRC-all, unadjusted | 1/4/1/1/1 | 1 | 8 |
| CRC-all, MMUPHin | 1/2/2/4/2 | 1 | 8 |
| CRC-patients, unadjusted | 2/2/3/2/2 | 1 | 2 |
| CRC-patients, MMUPHin | 2/3/2/2/1 | 1 | 2 |
| IBD-patients, unadjusted | 1/2/2/3/2 | 2 | 6 |
| IBD-patients, MMUPHin | 2/2/2/1/2 | 1 | 4 |

The gap curves are almost flat over k. For example, AE seed 2026 on CRC-all unadjusted ranges from 1.27 to 1.32, and the reference SD is about 0.01, so the 1-SE rule picks up small fluctuations. As a result, k_gap varies across seeds and between neighbouring k without any pattern.

For k-means on CLR, the gap rises monotonically with k. This is the usual behaviour on a continuous, high-dimensional distribution, not evidence of 4–8 clusters.

PCA-16 gives k_gap = 1 in 5 of 6 combinations, consistent with its prediction-strength result.

The gap statistic therefore does not change any conclusion in §1.

## 7. Visualisation and embedding quality (descriptive)

Computed with `scripts/10_visualise.py`. Outputs:
- figures `results/figures/e1_umap_{ae,pca}_<dataset>_<version>.{png,pdf}` and `e1_embedding_quality.{png,pdf}`;
- table `results/tables/e1_embedding_quality.csv`.

**UMAP maps.** UMAP of the AE latent space (seed 2026) shows one continuous cloud. The two GMM clusters are two halves of that cloud with a broad zone of low posterior between them, and CRC and control samples are intermixed throughout.

By cohort, most cohorts spread across the whole map. The exceptions are small cohorts that occupy their own edge of the map, such as GuptaA_2019 (India) and HanniganGD_2017. YachidaS_2019 (Japan, n = 509) takes up most of one side.

**Neighbourhood preservation.** Reference: the standardised CLR space; unadjusted data; k = 10.

| Embedding | Trustworthiness | Continuity | kNN preservation |
|---|---|---|---|
| AE-16 | 0.94–0.95 | 0.94–0.96 | 0.29–0.33 |
| PCA-16 | 0.96 | 0.97–0.98 | 0.34–0.40 |
| PCoA (Aitchison, 2-D) | 0.75–0.76 | 0.85–0.86 | 0.06–0.10 |
| t-SNE on CLR (2-D) | 0.85–0.88 | 0.85–0.88 | 0.25–0.29 |
| UMAP on CLR (2-D) | 0.83 | 0.87–0.89 | 0.17–0.23 |
| UMAP of AE latent (2-D) | 0.86–0.87 | 0.83–0.84 | 0.17–0.21 |

PCA-16 preserves CLR neighbourhoods slightly better than AE-16 on all three metrics and in all three datasets. This agrees with the E0 finding that the AE reconstructs less well than PCA.

With the AE latent space as the reference, PCA-16 still reproduces about half of its 10 nearest neighbours (kNN preservation 0.45–0.52). The two 16-dimensional spaces therefore carry largely the same neighbourhood structure.
