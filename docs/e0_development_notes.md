# E0 development notes (simulated data only)

All work below used SparseDOSSA2's built-in HMP "Stool" template. **No real study data were clustered.**
These notes document design decisions taken before registration, so they can be cited in the OSF entry
(§9 disclosure) and in the paper's methods.

## 1. Planting clusters in SparseDOSSA2 (07 Oct 2026)

- With `spike_metadata = "abundance"` and `perc_feature_spiked_metadata`, SparseDOSSA2 picks spiked
  species at random. Most picks were rare (mean prevalence ≈ 0.22), so the difference between planted
  clusters was negligible (median |Δlog10| 0.03–0.13 for effect sizes 1–10) and no method recovered them
  even with the true k (ARI ≈ 0). `scripts/debug_spike.R`.
- Fix: spike only species among the 60 most prevalent in the template (prevalence 0.54–0.99), with a
  random sign per species. Enterotypes in real data are driven by dominant genera, so this is also the
  more realistic scenario.
- Even then, 10 spiked species out of ~170 retained after filtering were drowned by the variance of the
  others (k-means with true k: ARI ≈ 0). A grid over (number of spiked species × effect size)
  (`scripts/debug_grid.R`) gave, for k = 3 and n = 600, ARI with the true k:

  | spiked / effect | 2 | 4 | 8 |
  |---|---|---|---|
  | 10 | 0.00 / 0.01 | 0.00 / 0.00 | 0.01 / 0.18 |
  | 20 | 0.00 / 0.00 | 0.00 / 0.01 | 0.22 / 0.39 |
  | 40 | 0.00 / 0.00 | 0.65 / 0.45 | 0.92 / 0.94 |

  (k-means on CLR / GMM on PCA-16.) Separation levels were set to s1 = (20, 8), s2 = (40, 4),
  s3 = (40, 8), i.e. from hard to clearly recoverable. The continuous-gradient null uses (40, 4), the
  same strength as s2, so that "strong but continuous" variation is tested against "clustered".

## 2. Prediction strength needs enough initialisations

On the strongly separated k = 3 and k = 4 scenarios, prediction strength at the true k was:

| method | n_init = 3 | 10 | 30 |
|---|---|---|---|
| k-means on CLR (k = 3) | 0.56 | 0.69 | 0.79 |
| k-means on CLR (k = 4) | 0.66 | 0.82 | 0.81 |
| PCA-16 + GMM (k = 3) | 0.82 | 0.86 | 0.86 |
| AE-16 + GMM (k = 3) | 0.65 | 0.66 | 0.69 |

Too few initialisations make the half-sample clusterings unstable and bias k* towards 1 (false
"no clusters"). Default raised to n_init = 10 in `src/mgclust/clustering.py`.

## 3. Autoencoder latent space and GMM covariance

With AE-16 + full-covariance GMM, prediction strength plateaued around 0.7 on clearly separated
clusters, below PCA-16 + GMM (0.86), although ARI with the true k was ≈ 0.9 for both. Single-replicate
probes of variants (latent 8 vs 16; standardised latent; diagonal covariance) gave inconsistent
results, so the choice is made on a pre-specified grid with 10 replicates per scenario
(`scripts/04_e0_calibration.py`, `results/tables/e0_calibration_summary.csv`):

- configurations: AE latent ∈ {8, 16} × GMM covariance ∈ {full, diag}; PCA ∈ {8, 16} + full GMM;
  k-means on CLR.
- selection rule (fixed before looking at the grid results): among AE configurations with a
  false-positive rate ≤ 5% on both null scenarios, choose the one with the highest mean detection rate
  (k* = true k) over the nine clustered scenarios; ties broken by mean ARI at the true k.

## 4. Open points for the registered E0

- Registered E0 will fit the SparseDOSSA2 template to the CRC control samples (`fit_SparseDOSSA2`)
  instead of the HMP Stool template, use 50 replicates per scenario and 50 prediction-strength repeats.
- The grid here uses 20 PS repeats, n_init = 5 and k ∈ {1,…,6} to keep run time to ~1–2 h on 14 cores.
- DMM k criterion (decide before registration, see §6): keep Laplace and report the gate failure, or
  re-test DMM with a lower pseudo-count depth (e.g. 10³) on simulations only.

## 5. Grid results (10 replicates per scenario, HMP Stool template, n = 600)

`results/tables/e0_calibration_runs.csv`, `results/tables/e0_calibration_runs_pcadiag.csv`

| configuration | false-positive rate (both nulls) | detection rate (k* = true k, 9 clustered scenarios) | mean ARI at true k |
|---|---|---|---|
| **AE-16 + diagonal GMM** | 0.00 | **0.36** | 0.53 |
| PCA-16 + diagonal GMM | 0.00 | 0.30 | 0.54 |
| PCA-8 + full GMM | 0.00 | 0.27 | 0.57 |
| PCA-8 + diagonal GMM | 0.00 | 0.27 | 0.52 |
| AE-8 + diagonal GMM | 0.00 | 0.24 | 0.48 |
| AE-8 + full GMM | 0.00 | 0.23 | 0.59 |
| PCA-16 + full GMM | 0.00 | 0.23 | 0.54 |
| AE-16 + full GMM | 0.00 | 0.16 | 0.54 |
| k-means on CLR | 0.00 | 0.14 | 0.44 |

- By the pre-set rule (§3) the proposed configuration is **AE-16 + diagonal-covariance GMM**.
- The PCA + diagonal GMM configurations were not in the original grid; they were added after the
  first results to make the AE-vs-PCA comparison fair (same GMM). AE-16-diag's edge over PCA-16-diag
  (0.36 vs 0.30) comes from weak two-cluster scenarios (k2_s1: 0.9 vs 0.2); PCA-diag is better on
  strongly separated k = 4 (0.7 vs 0.3). **The autoencoder does not clearly outperform PCA.**
- Power is limited for every method: k = 2 strongly separated is always found; k = 3 strongly separated
  in 70–90% of replicates; k = 4 rarely; weak/moderate k ≥ 3 never. A negative result on real data
  therefore rules out strongly separated structure with few clusters, not all discrete structure.
- Threshold sensitivity (re-scored from saved PS values): lowering the PS threshold to 0.7 raises the
  false-positive rate to 0.05 (AE-16-diag), 0.10 (AE-8-diag) and 0.30 (k-means); 0.8 is the only
  threshold with zero false positives for all methods, so the conventional 0.8 is kept.
- With 10 null replicates, an observed 0/10 false positives has a 95% upper bound of ~0.26; the
  registered E0 (50 replicates) is needed to support the ≤ 10% criterion.

## 6. Classical baselines: PAM–JSD and DMM (09 Oct 2026)

`R/04_e0_classical.R`, `results/tables/e0_classical_runs.csv`. Same 110 simulated datasets as §5
(10 replicates × 11 scenarios, HMP Stool template, n = 600), genus level, prevalence ≥ 10%.

| method (k criterion) | FPR null_plain | FPR null_gradient | detection (9 clustered scenarios) | mean ARI at true k |
|---|---|---|---|---|
| PAM–JSD (prediction strength ≥ 0.8) | 0.00 | **0.30** | 0.11 (k2_s1 0.7; all others ≤ 0.2) | 0.19 |
| PAM–JSD (Calinski–Harabasz, secondary) | 1.00 | 1.00 | — (CH cannot return k = 1) | — |
| DMM (Laplace, its standard criterion) | **1.00** | **1.00** | 0.12 | 0.70 |
| DMM (Laplace k*, kept only if PS(k*) ≥ 0.8; post hoc) | 0.00 | 0.00 | 0.06 | — |

- **DMM with the Laplace criterion always over-estimates k** (k* ∈ {3,…,6} on every null and every
  clustered dataset). With pseudo-counts at depth 10⁴, the likelihood rewards extra components. Given the
  true k, DMM separates clusters well (ARI 0.87–0.95 at s1/s3), so the problem is the choice of k,
  not the partition.
- **PAM–JSD finds clusters in 30% of continuous-gradient datasets** (k* = 2 or 3) with the PS rule,
  and the CH criterion always returns k ≥ 2. This reproduces the critique that enterotype-style
  clustering partitions continuous gradients (Koren 2013; Knights 2014).
- Both classical methods fail the interpretability gate (FPR ≤ 10%) in this pilot; the AE/PCA + GMM and
  k-means pipelines pass it (§5). This is reported as an E0 result, not a reason to drop the baselines:
  their real-data results are reported with the gate failure stated.
- The post-hoc PS-confirmed DMM rule removes the false positives but leaves almost no power (DMM PS
  estimated from 5 splits only). It is not adopted as the registered rule; possible pre-registration
  choices (keep Laplace and report the failure; or lower pseudo-count depth) are listed in §4.
