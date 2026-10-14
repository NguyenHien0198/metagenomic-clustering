# OSF registration — text for the form

Template: drafted for **Preregistration for Secondary Data Analysis** (van den Akker et al. 2021).
**Note (14 Oct 2026):** the registration was filled in with the standard **OSF Preregistration** template instead. Existing-data status and prior access are declared in its *Existing data* field. The version line of `analysis_plan.md` names the secondary-data template; this administrative difference does not affect any analysis and will be listed with the deviations. A field-by-field record of the submitted text will be added here after submission.
Paste each block into the field with the matching heading. Field numbering differs between template versions, so match by heading.
The full plan (`docs/analysis_plan.md`) and the source archive (`osf/metagenomic-clustering_prereg-v1.2.1.zip`) are attached to the registration.
Where a field is answered "see attached plan §x", the attached plan is authoritative.

Frozen plan: version 1.2.1, git tag `prereg-v1.2.1`, commit `d2151b1bf508a0b14aaf4b07247b366dc8928267` (13 Oct 2026).

---

## Title

Are deep-learning gut microbiome clusters reproducible and diagnostically useful? A pre-registered multi-cohort test

## Authors and affiliations

[FILL IN: author list, affiliations, ORCID iDs. Corresponding author: Hien Thanh Thi Nguyen, Can Tho University, ntthien@ctu.edu.vn]

## Description

Recent studies propose that deep representations of gut metagenomes (autoencoders, variational autoencoders) reveal discrete, reproducible community types ("deep enterotypes") that could stratify disease classifiers. Whether gut microbiome composition is discrete or continuous is unresolved, and classical enterotype methods have been criticised for partitioning continuous gradients. This study is a confirmatory falsification test of the claim that an autoencoder latent space reveals discrete, reproducible and diagnostically useful structure. It uses public shotgun metagenomes from 10 colorectal cancer (CRC) cohorts and 5 inflammatory bowel disease (IBD) cohorts. Its main design features are: a no-cluster null in which k = 1 is an admissible answer; calibration of every pipeline on simulated data with and without clusters; leave-one-cohort-out replication with and without batch correction; a matched linear comparator (PCA of the same dimension with the same clustering model); and comparison with classical enterotype methods (PAM on Jensen–Shannon divergence, Dirichlet-multinomial mixtures).

## Hypotheses

**H1 — existence.** In the autoencoder latent space (16 dimensions), samples form discrete clusters beyond what a matched no-cluster Gaussian null produces. Datasets: CRC all samples and CRC patients (primary); IBD patients (secondary).

**H1b — added value of depth.** The autoencoder latent space supports discrete structure more strongly than 16-component PCA with the same clustering model.

**H2 — reproducibility.** Clusters learned on source cohorts replicate in a held-out cohort better than under a null and better than classical clustering, and are not explained by cohort membership.

**H3 — diagnostic value (CRC only).** Adding cluster information to a classifier built on CLR-transformed species abundances improves leave-one-cohort-out CRC-versus-control discrimination.

Rationale: see attached plan §1–2. We do not predict a direction; the decision rules below define support and non-support, and both outcomes will be reported.

## Data: name, source, identifier and access

- Dataset: `curatedMetagenomicData` version 3.20.0 (Bioconductor 3.23; Pasolli et al. 2017, Nat Methods 14:1023). Species-level relative abundance from MetaPhlAn 3, shotgun stool metagenomes.
- Public and openly available without access restrictions; downloaded on 06 Oct 2026 with R 4.6.1.
- Studies used (CRC): FengQ_2015, GuptaA_2019, HanniganGD_2017, ThomasAM_2018a, ThomasAM_2018b, VogtmannE_2016, WirbelJ_2018, YachidaS_2019, YuJ_2015, ZellerG_2014. IBD: the five studies listed in `results/tables/cohort_summary.csv` (attached archive).

## Data collection (original studies)

Case–control and cohort studies of CRC and IBD that collected stool samples and performed shotgun sequencing; processed uniformly by the curatedMetagenomicData team with MetaPhlAn 3. Details are in the original publications and the curatedMetagenomicData documentation.

## Sampling, inclusion and exclusion

Inclusion: studies with a CRC or IBD label; CRC/IBD cases and healthy controls only (adenoma and other conditions excluded); stool; adults (≥ 18 y); no current antibiotic use; one sample per subject (earliest time point). Near-duplicates (Pearson r > 0.99 on log10 relative abundance) were removed. This removed 78 ThomasAM_2019_c samples, which are a re-sequenced subset of YachidaS_2019; after this the cohort fell below eligibility and was excluded. Cohort eligibility: ≥ 20 cases and ≥ 20 controls for diagnostic analyses; ≥ 20 cases for patient-only clustering.

Final sets:
- CRC: 10 cohorts, 1,314 samples (660 CRC / 654 controls).
- IBD patients: 5 cohorts, 640 samples.
- IBD NielsenHB_2014: 81 IBD / 236 controls; exploratory only.

Selection flow: `results/tables/selection_flow.csv`.

## Variables

Input: species-level relative abundance profiles. Labels: disease status (CRC vs control; IBD vs control) and study (cohort) identifier. No other covariates enter the confirmatory analyses.

Pre-processing, all fitted on training data only:
1. Prevalence filter ≥ 10%.
2. Multiplicative zero replacement.
3. Centred log-ratio transform.
4. Two batch versions of every H1/H1b/H2 analysis: unadjusted, and MMUPHin `adjust_batch` with batch = cohort and no disease covariate.

Attached plan §4.

## Prior work with the data and prior knowledge (disclosure)

Before registration the authors have:
- built the dataset, computed descriptive statistics and PERMANOVA. Cohort explains R² = 0.087 of Aitchison variance in CRC, versus 0.005 for disease.
- detected and removed near-duplicates.
- run the reference classifier (configuration A: LASSO and random forest on CLR features) on the real CRC data. Leave-one-cohort-out median AUC was 0.740 (LASSO) and 0.766 (random forest); MCC at threshold 0.5 was 0.357 and 0.370.
- developed and calibrated the clustering pipeline **on simulated data only** (SparseDOSSA2), including a pilot calibration (E0) of all clustering methods.
- tested the full E1/E2 pipeline end to end on simulated multi-cohort data with positive and negative controls.
- performed a literature check.

**No clustering, dimensionality reduction or autoencoder training has been run on the real study data.** The authors have therefore not seen any cluster structure, latent representation or cluster-based classifier result in the real data. The reference AUC/MCC of configuration A is known; it is the comparator for H3 and does not inform any other decision rule. Full list: attached plan §10.

Other publications using these cohorts exist (e.g. Wirbel 2019, Thomas 2019 meta-analyses of CRC classifiers; MMUPHin, Ma 2022, for IBD clustering); the authors have read them and they are cited in the plan.

## Statistical models

- **E0 (calibration on simulated data).** SparseDOSSA2 template fitted to the CRC control samples.
  - Scenarios: no structure; a continuous gradient; k = 2, 3, 4 planted clusters at three separation levels.
  - Sample sizes: n = 650 and 1,300; 50 replicates per scenario and size.
  - Outcomes: false-positive rate, detection rate and ARI for every clustering method.
- **E1 (H1, H1b, H2).**
  - Representation: autoencoder 128–64–16, 5 seeds; comparator PCA-16.
  - Clustering: diagonal-covariance Gaussian mixture, k ∈ {1,…,8}. k* = largest k with prediction strength ≥ 0.8 (k* = 1 if none).
  - H1 null: 100 Gaussian datasets with the latent mean and covariance.
  - Leave-one-cohort-out replication by ARI, NMI and transfer prediction strength, against a null of the median LOCO ARI.
  - Confounding diagnostics: NMI/Cramér's V between cluster and cohort, and between cluster and disease (Cochran–Mantel–Haenszel test stratified by cohort).
  - Classical baselines with their standard k criteria: PAM–JSD (prediction strength), DMM (Laplace), k-means on CLR.
  - Every analysis is run unadjusted and MMUPHin-adjusted.
- **E2 (H3, CRC).** L1-logistic regression with leave-cohort-out inner CV, under leave-one-cohort-out over 10 cohorts. Configurations:
  - A: CLR features.
  - B: latent space only (descriptive).
  - C: CLR features plus GMM posterior probabilities.
  - D: cluster-stratified mixture of experts on CLR features.

  Random forest is a secondary learner.

Full specification: attached plan §5–6.

## Effect sizes

- ARI and NMI (agreement between transferred and de-novo clusters).
- Prediction strength.
- NMI and Cramér's V (cluster–cohort).
- ΔAUC (C or D minus A) per cohort with 95% paired-bootstrap CI (1,000 resamples).
- ΔMCC at a fixed 0.5 probability threshold (secondary, descriptive).
- AUPRC, sensitivity at 90% specificity and Brier score.

## Statistical power

Power for H1/H2 is established by simulation (E0, registered run), not by formula. In the pilot (10 replicates, n = 600), the proposed pipeline detected strongly separated k = 2 in all replicates and k = 3 in 70–90%, but rarely k ≥ 4. A negative result will therefore be interpreted as excluding strongly separated structure with few clusters, not all discrete structure. E0 detection rates will be reported next to every real-data conclusion. For H3, n = 10 held-out cohorts; with Holm correction over two comparisons, a one-sided Wilcoxon signed-rank test requires a consistent improvement in most cohorts.

## Inference criteria

- **Interpretability gate.** A method's real-data H1/H1b/H2 conclusions are interpretable only if its E0 false-positive rate is ≤ 10% at both sample sizes.
- **H1 supported** for a dataset if, in both batch versions:
  - k* ≥ 2 for the autoencoder + GMM; and
  - the observed prediction strength at k* exceeds the 95th percentile of the null.
- **H1b supported** if H1 is supported for the autoencoder and either:
  - H1 is not supported for PCA-16 + GMM; or
  - per-cohort LOCO ARI is higher for the autoencoder than for PCA (paired one-sided Wilcoxon, α = 0.05).
- **H2 supported** if H1 is supported and, in both batch versions:
  - median LOCO ARI exceeds the null 95th percentile;
  - median transfer prediction strength is ≥ 0.8; and
  - cluster–cohort NMI is < 0.10.

  Superiority over each classical method: paired one-sided Wilcoxon on per-cohort ARI, α = 0.05, Holm-corrected over three baselines.
- **H3 supported** if configuration C or D improves over A by a median ΔAUC ≥ 0.02 across the 10 cohorts, with one-sided Wilcoxon p < 0.05, Holm-corrected over the two comparisons. The decision uses the improvement over A, not the absolute AUC. MCC is descriptive and not part of the rule. If H1 is not supported for CRC, C and D are run with k fixed at the BIC-optimal k ≥ 2 and reported as exploratory.

## Data exclusion, missing data and outliers

No samples are excluded beyond the inclusion rules above. There are no missing abundance values; zeros are handled by multiplicative replacement. No outlier removal. If an analysis fails numerically for a cohort (e.g. a model does not converge), this will be reported, the cohort will be excluded from that comparison only, and the event will be listed as a deviation.

## Reliability and robustness

- Autoencoder trained with 5 seeds; decisions use the median, and stability is reported as linear CKA.
- Every H1/H1b/H2 analysis is run unadjusted and MMUPHin-adjusted, and both must agree.
- Sensitivity analyses (exploratory):
  - excluding the two low-depth cohorts;
  - prevalence thresholds of 5% and 20%;
  - full-covariance GMM and latent size 8;
  - random-forest learner;
  - per-cohort standardisation as alternative batch handling.

## Exploratory analyses

Analyses that are not confirmatory and will be reported as such:
- UMAP and other visualisations of the latent space, with trustworthiness, continuity and kNN preservation.
- ANCOM-BC2 cluster signatures compared with classical enterotype drivers.
- Cluster-by-disease interaction (MaAsLin2).
- Within-cohort diagnosis for IBD NielsenHB_2014.
- All sensitivity analyses above.

## Other

Reporting will follow STORMS and TRIPOD+AI. Deviations from this plan will be listed with reasons in a time-stamped OSF update and in the paper's supplementary material.
