# Deviations from the registered plan and implementation clarifications

- **Registration:** https://osf.io/vr5bp (plan v1.2.1, git tag `prereg-v1.2.1`, commit `d2151b1`).
- **This record:** 27 Oct 2026, written after E0, E1 and E2 were completed and before the paper was drafted.
- **Use:** it is the source text for the time-stamped OSF update and the paper's supplement (plan §11).
- **Posted:** as updates to the OSF registration. The OSF updates are authoritative where they differ from this file.
  - Sections A–D: 27 Oct 2026.
  - Section E: 28 Oct 2026.

The entries fall into four classes:
- **Deviation:** something the plan specifies that was done differently or not done.
- **Clarification:** a detail the plan does not fix. It was decided before the result it affects was seen, unless stated otherwise.
- **Administrative:** no effect on any analysis.
- **Exploratory:** analyses outside the confirmatory tests, chosen after the confirmatory results were seen.

None of the entries changes a registered decision. H1, H1b, H2 and H3 are not supported under the registered rules, and no entry would reverse those outcomes; the reasons are given per entry.

## A. Deviations

**A1. DMM: prediction strength at k\* was not computed in E0 at n = 1,300 or in E1.**
- *Plan §5:* "prediction strength at k\* reported as secondary".
- *What was done:*
  - In E0 the secondary DMM PS was computed at n = 650 only.
  - At n = 1,300 it was dropped (commit `30af97d`, 19 Oct 2026). Each run needed about 50 extra DMM fits, which made the run about 7 days instead of about 1.
  - In E1 it was not computed, for the same reason.
- *Not affected:* DMM's k\* (Laplace), the E0 false-positive rate, detection rate and ARI, the interpretability gate, the E1 LOCO metrics including transfer prediction strength, and all hypothesis decisions.
- *When decided:* before the n = 1,300 classical results were seen.

## B. Clarifications

**B1. Aggregation over the 5 AE seeds in E1.**
- *Plan §5:* "H1/H2 decisions use the median over seeds".
- *What was done:*
  - H1 is decided per seed (k\* ≥ 2 and PS > null q95), and the decision is the median of the 5 binary per-seed decisions, i.e. the majority.
  - For H2, the median over seeds is taken of each statistic: median LOCO ARI, null q95, median transfer PS, and cluster–cohort NMI.
  - For the paired Wilcoxon tests (H1b(ii) and superiority over classical baselines), each cohort's AE ARI is the median over seeds.
- *Effect:* none. Every individual seed fails H2(i) and H2(ii), and at most 1 of 5 seeds meets H1 in any dataset × version.

**B2. H1b(ii) is required in both versions.**
- The plan requires both the unadjusted and MMUPHin-adjusted versions for H1 and H2, but does not say so for H1b(ii). It was applied in the same way.
- *Effect:* none, because H1b presupposes H1.

**B3. k used for replication when k\* = 1.**
- *Gap in the plan:* LOCO replication is defined "with the same k", but with k\* = 1 there is no partition to replicate.
- *What was done:* LOCO and its null were run at k_tested:
  - k_tested = k\* if k\* ≥ 2;
  - otherwise, the k ≥ 2 with the highest mean prediction strength (AE, PCA, k-means, PAM–JSD);
  - or k = 2 (DMM).
- *Reporting:* these replication statistics are reported as descriptive. They do not enter H2, which requires H1.
- *When decided:* in the code before the real-data run (`scripts/06_e1_existence_replication.py`, `R/08_e1_classical.R`).

**B4. H1 null when k\* = 1.** The Gaussian-null prediction strength was computed at k_tested; it is reported, but it cannot satisfy H1 because H1(i) fails.

**B5. Classical baselines in E1.**
- *Computed* for PAM–JSD, DMM and k-means:
  - k\* by their registered criteria;
  - LOCO ARI, NMI and transfer prediction strength;
  - cluster–cohort NMI and Cramér's V;
  - cluster–disease CMH test (CRC-all).
- *Not computed:* the Gaussian nulls (PS at k\*, LOCO ARI). They are defined in the plan for the AE latent space ("latent mean and covariance"), and no decision rule uses them for the baselines.
- *Timing:* Cramér's V and CMH for PAM–JSD and DMM were computed on 27 Oct 2026 from the saved labels, after the E1 results were seen. They are descriptive and enter no decision.

**B6. E2: k for configurations C and D.**
- *Rule applied as registered:* H1 was not supported for CRC, so C and D use the BIC-optimal k ≥ 2 of each AE seed.
- *Result:* BIC decreased up to the largest k in the grid, so k = 8 for all seeds.
- *Constraint:* the plan restricts k to 1..8 and was not extended.
- *Reporting:* H3 is reported as exploratory, as registered.

**B7. E2: aggregation over AE seeds.**
- *Plan:* the AE is trained with 5 seeds, and E2 does not specify how to combine them.
- *What was done:*
  - Per held-out cohort, ΔAUC = AUC(C or D) − AUC(A) is computed per seed, and the median over seeds enters the Wilcoxon test.
  - Bootstrap CIs and the reported AUC, MCC, sensitivity, specificity, AUPRC and Brier values use seed-averaged predicted probabilities.
- *When decided:* in `scripts/07_e2_diagnostic.py`, commit `5fd98b1`, before the run.

**B8. E2: within-cohort CV (secondary).**
- The inner CV for the L1 penalty is stratified 5-fold, because leave-cohort-out is impossible inside one cohort.
- Per fold, AUC is the median over seeds.
- The Nadeau–Bengio corrected t-test (one-sided) is applied to the 50 fold differences.
- Within-cohort CV was run with the L1-logistic learner only. The random forest, the secondary learner, was run under LOCO.

**B9. E2: sensitivity and specificity.**
- These are reported at the fixed threshold of 0.5, as for MCC. Sensitivity at 90% specificity is reported in addition.
- *Timing:* sensitivity and specificity at 0.5 were added to the summary on 27 Oct 2026, after the first summary had been produced. They are descriptive.

**B10. Gap statistic (secondary k criterion).**
- *Method:* Tibshirani, Walther & Hastie (2001), with reference data uniform over the principal-component-aligned box and B = 50.
- *k selection:* the 1-SE rule over k = 1..8, with the same clustering model as for k\*.
- *Unspecified in the plan:* B and the reference method.

**B11. Visualisation.**
- UMAP maps use the latent space of AE seed 2026. Matching maps of PCA-16 were added.
- Cohort maps are small multiples, one highlighted cohort per panel, because ten overlaid cohort colours cannot be distinguished.
- Embedding-quality metrics use all 5 AE seeds (mean), with the standardised CLR space (the AE input) and the AE latent space of seed 2026 as references. PCoA, t-SNE and UMAP embeddings are 2-dimensional.

## C. Operational events (no change to the analysis)

**C1. Interrupted runs.** Two runs were interrupted:
- The SparseDOSSA2 template fit was stopped by a Windows Update restart on 15 Oct 2026. It was restarted from the beginning with unchanged code and settings.
- The registered E0 run was stopped by a machine shutdown on 16 Oct 2026. It was resumed from per-unit checkpoints; completed units were not re-run.

Seeds are fixed per unit, so the results do not depend on either interruption.

**C2. Pre-registration E0 grid.** The development notes (`docs/e0_development_notes.md` §1–6) predate registration and are disclosed in plan §10. The registered E0 results are in §7–8.

## D. Administrative

**D1. OSF template.** The plan's version line names the *Preregistration for Secondary Data Analysis* template. The registration was submitted with the standard *OSF Preregistration* template, using the same text.

**D2. Wording of the Hypotheses field.** "We do not predict a direction" means that no prediction is made about *whether* each hypothesis will be supported. The hypotheses are directional and are tested one-sided, as stated under *Inference criteria*.

## E. Exploratory analyses

**E1. Exploratory analyses (plan §9 and the E2 MaAsLin2 interaction), chosen after E0–E2 results were seen.**
- MaAsLin2 cluster × disease interaction: LM with random intercept for cohort, interaction given as a product covariate (MaAsLin2 1.x has no formula interface); `docs/e2_results.md` §4.
- Of §9, five analyses were run (`docs/exploratory_results.md`):
  - full-covariance GMM;
  - latent size 8;
  - CRC without GuptaA_2019 and HanniganGD_2017;
  - per-cohort standardisation of CLR features instead of MMUPHin, with LOCO for the one variant that met the H1 rule by seed majority (0 of 5 seeds met H2);
  - ANCOM-BC2 on the AE k = 2 split, compared with enterotype drivers and PAM–JSD.
- Not run: other prevalence thresholds, half-minimum zero replacement, NielsenHB_2014. The random forest was already run as the E2 secondary learner.
- All are exploratory and enter no decision.

**E2. VAE + K-means with silhouette-based K selection (not in the registered list), added 1–2 Dec 2026 during manuscript preparation, after all confirmatory results were known.**
- *Purpose:* test empirically the model-selection rule of Qiao & Ma (medRxiv 2026, doi:10.64898/2026.03.17.26348604, sections 2.2–2.3): K-means on VAE latent means, K = 2–20, K chosen by the highest average silhouette; minimum cluster size 5% (applied by them during interpretation, here automatically).
- *Implementation:* `scripts/19_vae_silhouette_null.py`.
  - Primary variant `l2r` (as in Qiao & Ma): 2-dimensional latent space; CLR followed by robust scaling.
  - Sensitivity variant `l16`: 16-dimensional latent space, CLR + z-scores. This was run first (1 Dec), before the full text of Qiao & Ma was available; the 2-dimensional variant was added on 2 Dec after reading it.
  - Both: hidden layers 128 and 64 as the registered AE (their sizes not fully reported), KL weight 1.
- *Statistics:* silhouette at the selected K; split-half ARI (median of 20 random half splits); both compared with the 95th percentile on Gaussian data with the latent mean and covariance (50 null datasets for simulations, 100 for real data).
- *Data:* 50 replicates of six E0 scenarios at n = 650 (null, gradient, k = 2 s2, k = 3 s1–s3); CRC-all, CRC-patients and IBD-patients, unadjusted, five seeds.
- *Result (l2r):* K ≥ 2 in 100% of simulated datasets; median silhouette about 0.35 with or without planted clusters; both statistics exceeded the Gaussian null in 14% of structureless datasets; real data 0/5, 2/5 and 1/5 seeds. *(l16):* 28–40% and 5/5, 1/5, 4/5.
- Exploratory; enters no decision.
