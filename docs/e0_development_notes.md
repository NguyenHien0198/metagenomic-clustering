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

## 7. Registered E0 — AE-16, PCA-16, k-means (15–16 Oct 2026)

Registered settings (analysis plan v1.2.1 §6): SparseDOSSA2 template fitted to the 654 CRC controls
(217 species, λ = 0.1; EM converged in 4 iterations, 6.4 h; `R/07_fit_template.R`), 50 replicates ×
11 scenarios × n ∈ {650, 1 300}, k ∈ {1,…,8}, 50 PS repeats, n_init 10, one AE seed per dataset.
`results/tables/e0_calibration_{runs,summary}_registered_n{650,1300}.csv`.

Run log: the first template fit (started 14 Oct 12:56) was killed in EM iteration 4 by a Windows
Update restart (15 Oct 01:51; `logs/07_fit_template_run1_interrupted.err`). It was restarted unchanged
(same script, seed 2026) on 15 Oct 11:45. No other interruption.

Simulated data match the real controls in sparsity (zero fraction 0.624–0.628 vs 0.626; median
species per sample 79–81 vs 84; replicate 1 of each scenario, n = 650).

| method | n | FPR null_plain | FPR null_gradient | detection (9 clustered) | detection (k = 2) | mean ARI at true k | gate (FPR ≤ 0.10, both sizes) |
|---|---|---|---|---|---|---|---|
| AE-16 + diag GMM | 650 | 0.08 | **0.20** | 0.03 | 0.10 | 0.04 | **fail** |
| | 1 300 | **0.56** | **0.18** | 0.06 | 0.17 | 0.04 | |
| PCA-16 + diag GMM | 650 | 0.00 | 0.00 | 0.10 | 0.31 | 0.31 | **pass** |
| | 1 300 | 0.00 | 0.00 | 0.08 | 0.23 | 0.24 | |
| k-means on CLR | 650 | **0.98** | **0.76** | 0.26 | 0.77 | 0.00 | **fail** |
| | 1 300 | **1.00** | **0.98** | 0.34 | 0.98 | 0.00 | |

- **The autoencoder fails the interpretability gate** and, with the CRC template, hardly recovers
  planted clusters (ARI at true k 0.01–0.15 even at k2_s3, where PCA-16 reaches 0.93/0.78). This is
  much worse than in the development grid on the HMP template (§5: detection 0.36, ARI 0.53).
- Diagnostic (k2_s3, n = 650, replicates 1–3; not part of the registered analysis): the AE trains
  normally (68–138 epochs, no dead latent units) but its validation MSE (0.65–0.68, standardised CLR)
  is higher than the reconstruction error of a 16-component PCA (≈ 0.58; 42% of variance explained).
  The cluster signal is present but diluted in the latent space (max per-dimension R² with the true
  label 0.24–0.32 vs 0.73–0.78 for PCA), so a diagonal GMM does not separate it. No implementation
  error was found; the input standardisation follows the registered description.
- **k-means on CLR almost always returns k = 2** (FPR 0.76–1.00): k-means splits are stable under
  prediction strength even without structure, so PS ≥ 0.8 does not protect k-means.
- **PCA-16 + diagonal GMM is the only pipeline that passes the gate**; its power is low (k = 2 found
  in 23–31% of replicates; k ≥ 3 almost never).
- Consequence under the registered rules (§7 of the plan): H1, H1b and H2 conclusions for the
  autoencoder are **not interpretable**; E1/E2 are still run and reported in full as registered, with
  the gate failure stated next to every AE result. PCA-16 results are interpretable. Any AE variant
  tried from now on (e.g. other architecture or training) is a deviation and exploratory only.
- PAM–JSD and DMM (registered run) are in progress.

## 8. Registered E0 — PAM–JSD and DMM; gate summary (19 Oct 2026)

`R/04_e0_classical.R`, `results/tables/e0_classical_runs_registered_n{650,1300}.csv`; genus level,
50 PS repeats (PAM), k ≤ 8, DMM k by Laplace (as registered).

Run log: the n = 650 run was interrupted once when the computer was shut down (16 Oct ~22:00;
384/550 datasets checkpointed) and resumed unchanged. At n = 1 300 the auxiliary DMM statistic
"PS at k*" (5 splits; not a registered outcome) was dropped after the first 20 datasets because it
made the run take ~7 days (`30af97d`); registered outcomes are unaffected.

| method | n | FPR null_plain | FPR null_gradient | detection (9 clustered) | detection (k = 2) | mean ARI at true k |
|---|---|---|---|---|---|---|
| PAM–JSD (PS ≥ 0.8) | 650 | 0.00 | 0.08 | 0.04 | 0.11 | 0.33 |
| | 1 300 | 0.02 | **0.16** | 0.06 | 0.15 | 0.33 |
| DMM (Laplace) | 650 | **1.00** | **1.00** | 0.17 | 0.00 | 0.81 |
| | 1 300 | **1.00** | **1.00** | 0.03 | 0.00 | 0.82 |

DMM's Laplace criterion picks k* = 6–8 on every dataset, including the nulls; given the true k its
partitions are accurate (ARI ≈ 0.82). PAM–JSD splits the continuous gradient in 16% of datasets at
n = 1 300 and almost never recovers planted clusters.

**Interpretability gate (FPR ≤ 0.10 at both sizes), all registered methods:**

| method | gate |
|---|---|
| AE-16 + diagonal GMM (proposed) | fail (null_gradient 0.20 / 0.18; null_plain 0.56 at n = 1 300) |
| PCA-16 + diagonal GMM (matched comparator) | **pass** (0.00 everywhere) |
| k-means on CLR | fail (0.76–1.00) |
| PAM–JSD | fail (null_gradient 0.16 at n = 1 300) |
| DMM | fail (1.00) |

Only PCA-16 + GMM yields interpretable H1/H2 conclusions; its power is low (k = 2 detected in
23–31% of replicates, k ≥ 3 almost never), so a negative PCA result rules out only strongly
separated structure with few clusters. All methods are still run in E1/E2 as registered, with the
gate result stated next to each.
