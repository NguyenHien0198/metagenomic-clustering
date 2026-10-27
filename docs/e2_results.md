# E2 on real data — diagnostic value of cluster information (H3), CRC

The run took 27 Oct 2026, 17:54–19:27 (`scripts/run_e2.sh`). All units completed: 100 LOCO units (2 learners × 5 AE seeds × 10 cohorts) and 50 within-cohort units. Outputs:

- `results/tables/e2_loco_per_cohort.csv`
- `results/tables/e2_loco_tests.csv`
- `results/tables/e2_within_per_cohort.csv`
- `results/e2/k_choice.json`

**Status: exploratory.** H1 is not supported for CRC (`docs/e1_results.md`). As registered (§7), configurations C and D therefore use the BIC-optimal k ≥ 2 of each AE seed, which is k = 8 for all seeds. The AE also failed the E0 gate.

Sanity check: configuration A with the L1-logistic learner reproduces the registered baseline, with a LOCO median AUC of 0.739 against 0.740 in `scripts/03_baseline_classification.py`.

## 1. LOCO tests (10 held-out cohorts)

| Learner | Config | Median ΔAUC vs A | Cohorts improved | Wilcoxon p (one-sided) | Holm p | Median ΔMCC | H3 criterion |
|---|---|---|---|---|---|---|---|
| L1-logistic | C | 0.000 | 1/10 | 0.75 | 1.00 | 0.000 | not met |
| L1-logistic | D | −0.061 | 2/10 | 0.97 | 1.00 | −0.016 | not met |
| RF | C | +0.001 | 5/10 | 0.41 | 0.82 | 0.000 | — |
| RF | D | −0.039 | 1/10 | 0.98 | 0.98 | −0.037 | — |

Median per-cohort AUC and MCC (MCC at threshold 0.5):

| Learner | A | B | C | D |
|---|---|---|---|---|
| L1-logistic, AUC | 0.739 | 0.752 | 0.744 | 0.732 |
| RF, AUC | 0.777 | 0.722 | 0.778 | 0.745 |
| L1-logistic, MCC | 0.357 | 0.405 | 0.378 | 0.345 |
| RF, MCC | 0.388 | 0.314 | 0.388 | 0.312 |

## 2. What the results show

- **C (CLR features plus GMM posteriors) equals A.** The L1 penalty almost never selects the posterior features: |ΔAUC| ≤ 0.001 in all 10 cohorts. With RF, ΔAUC stays within ±0.02 in every cohort.
- **D (mixture of experts with 8 clusters) is worse than A.**
  - L1-logistic: ΔAUC is −0.04 to −0.11 in 8/10 cohorts.
  - RF: the bootstrap CI excludes 0 in 5/10 cohorts.
  - Splitting about 1,200 training samples across eight soft experts costs more in variance than any cluster-specific signal gains.
  - The two cohorts where D helps, HanniganGD_2017 (+0.10) and GuptaA_2019, are small (n = 55 and 59). In both, the CIs include 0.
- **Within-cohort CV** (repeated 5-fold × 10, L1-logistic, Nadeau–Bengio corrected t-test) gives the same picture.
  - C: ΔAUC is within ±0.005 in every cohort, and no p-value is below 0.38.
  - D: ΔAUC is below 0 in 9/10 cohorts, down to −0.13; in the remaining cohort it is +0.001.
- **B (latent space only), descriptive.** With L1-logistic, the 16-dimensional AE latent space reaches a median AUC of 0.752, close to the CLR features (0.739). With RF it reaches 0.722 against 0.777. This shows how much disease signal the unsupervised representation keeps on real data.
  - On the simulated pipeline-test data, B was much worse than A (0.53 against 0.76).
  - The difference between B and A was not part of a registered test.

**Conclusion (exploratory):** on CRC, adding cluster information from the AE latent space does not improve cross-cohort diagnosis, and stratifying by clusters makes it worse. This agrees with E1, where there are no distinct clusters to exploit.

## 3. Implementation notes

These choices were not fixed by the plan; they were decided before running and documented in `scripts/07_e2_diagnostic.py`:

- The per-cohort ΔAUC used in the Wilcoxon test is the median over the 5 AE seeds of the per-seed ΔAUC.
- The bootstrap CIs and the AUC/MCC values in the tables use seed-averaged predictions. For that reason a point ΔAUC and its CI come from slightly different estimators.
- Within-cohort: the per-fold AUC is the median over seeds, and the Nadeau–Bengio test is applied to the 50 fold differences.

## 4. Cluster × disease interaction (MaAsLin2, exploratory)

Computed with `scripts/11_maaslin2_input.py` and `R/09_maaslin2_interaction.R` (MaAsLin2 1.26.0). Outputs:
- `results/maaslin2/`
- `results/tables/maaslin2_all_results.csv`
- `results/tables/maaslin2_interaction_summary.csv`

**Model.** For each species in CRC-all: CLR ~ cluster + disease + cluster × disease + (1 | cohort), a linear mixed model.
- *Cluster:* the AE-16 + GMM partition at k = 2 (seed 2026), coded so that 1 is the CRC-enriched half.
- *Disease:* CRC versus control.
- *Features:* 223 species with prevalence ≥ 10%. CLR is computed as in E1 and E2.
- *Multiple testing:* BH q < 0.25, the MaAsLin2 default.
- *Interaction term:* MaAsLin2 1.x has no formula interface, so the interaction enters as a product covariate.
- *Choices made at implementation:* the plan says only "MaAsLin2 with cohort as random effect", so the choice of partition, the coding and q < 0.25 were made when the analysis was written.

**Results.**

| Term | Species with q < 0.25, unadjusted | Species with q < 0.25, MMUPHin |
|---|---|---|
| Cluster | 186 | 183 |
| Disease | 73 | 93 |
| Cluster × disease | 54 | 59 |

- **Interaction across versions:** 29 species reach q < 0.25 in both versions, and 28 of these 29 have the same sign.
- **Disease main effect (sanity check):** it recovers the known CRC markers at q < 0.001. These are *Parvimonas micra*, *Gemella morbillorum*, *Fusobacterium nucleatum*, *Peptostreptococcus stomatis*, *Dialister pneumosintes* and *Solobacterium moorei*, all enriched in CRC.

**Interpretation.** The interaction coefficients mostly oppose the cluster main effect:
- Spearman ρ between the cluster and interaction coefficients across all species is −0.45 unadjusted and −0.42 MMUPHin.
- Among the species with interaction q < 0.25, 39 of 54 (unadjusted) and 46 of 59 (MMUPHin) have the opposite sign to the cluster effect.
- Example: *Blautia producta* has cluster +2.6 and interaction −1.1; *Odoribacter splanchnicus* has cluster −3.3 and interaction +1.5.

This pattern is what we expect when a continuous distribution is cut along its main axis of variation:
- In the half where a species is high, its range is truncated.
- Any disease shift along that axis is partly absorbed by the cut.

The partition was also derived from the same CLR profiles that are tested, so the cluster and interaction q-values are not valid in the usual sense (double use of the data).

**Conclusion.** These interactions do not show disease biology specific to a cluster. They are consistent with E1 (no distinct clusters) and with E2 configuration D (stratifying by cluster does not help).
