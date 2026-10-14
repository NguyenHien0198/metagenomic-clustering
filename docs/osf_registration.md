# OSF registration — record of the submitted text

- **Registration:** https://osf.io/vr5bp (submitted 14 Oct 2026; under embargo). Associated OSF project: https://osf.io/ysqke.
- **Template:** OSF Preregistration (standard). The plan's version line names the *Secondary Data Analysis* template, for which this text was first drafted; the template change is administrative and is listed with the deviations.
- **Registered plan:** version 1.2.1, git tag `prereg-v1.2.1`, commit `d2151b1bf508a0b14aaf4b07247b366dc8928267` (13 Oct 2026). Attached to the registration: `analysis_plan.md` and `osf/metagenomic-clustering_prereg-v1.2.1.zip`.
- **Metadata:** licence CC BY 4.0 recommended (CC0 as fallback); subjects Bioinformatics, Microbiology, Gastroenterology / Digestive System Diseases, Statistics and Probability, Artificial Intelligence and Robotics.

This record is reconstructed from the texts prepared for each field. Where it differs from the registration on OSF (e.g. a field shortened while pasting), the OSF registration is authoritative.

**Known wording issue.** The *Hypotheses* text says "We do not predict a direction", meaning that no prediction is made about *whether* each hypothesis will be supported. The hypotheses themselves are directional and are tested one-sided (*Inference criteria*). To be clarified in the paper and, if possible, in an OSF update.

---

## Title

Are deep-learning gut microbiome clusters reproducible and diagnostically useful? A pre-registered multi-cohort test

## Authors and affiliations

As entered on OSF (contributor list fixed at submission). Corresponding author: Hien Thanh Thi Nguyen, Can Tho University, ntthien@ctu.edu.vn.

## Description

Recent studies propose that deep representations of gut metagenomes (autoencoders, variational autoencoders) reveal discrete, reproducible community types ("deep enterotypes") that could stratify disease classifiers. Whether gut microbiome composition is discrete or continuous is unresolved, and classical enterotype methods have been criticised for partitioning continuous gradients. This study is a confirmatory falsification test of the claim that an autoencoder latent space reveals discrete, reproducible and diagnostically useful structure. It uses public shotgun metagenomes from 10 colorectal cancer (CRC) cohorts and 5 inflammatory bowel disease (IBD) cohorts. Its main design features are: a no-cluster null in which k = 1 is an admissible answer; calibration of every pipeline on simulated data with and without clusters; leave-one-cohort-out replication with and without batch correction; a matched linear comparator (PCA of the same dimension with the same clustering model); and comparison with classical enterotype methods (PAM on Jensen–Shannon divergence, Dirichlet-multinomial mixtures).

## Hypotheses

**H1 — existence.** In the autoencoder latent space (16 dimensions), samples form discrete clusters beyond what a matched no-cluster Gaussian null produces. Datasets: CRC all samples and CRC patients (primary); IBD patients (secondary).

**H1b — added value of depth.** The autoencoder latent space supports discrete structure more strongly than 16-component PCA with the same clustering model.

**H2 — reproducibility.** Clusters learned on source cohorts replicate in a held-out cohort better than under a null and better than classical clustering, and are not explained by cohort membership.

**H3 — diagnostic value (CRC only).** Adding cluster information to a classifier built on CLR-transformed species abundances improves leave-one-cohort-out CRC-versus-control discrimination.

Rationale: see attached plan §1–2. We do not predict a direction; the decision rules below define support and non-support, and both outcomes will be reported.


## Study type

Non-randomized study; Simulation study.

## Intention for causal interpretation

No causal relationship inferred.

## Blinding

No blinding is involved.

## Additional blinding during research or analysis

No formal blinding is used: the analysts know the disease labels and the study design. The following procedures limit analyst influence on the results:
1. **Registration before exposure.** This plan is registered before any clustering, dimensionality reduction or autoencoder training is run on the real study data, so no cluster structure or cluster-based result has been seen. The only real-data results seen before registration (the reference classifier, configuration A) are disclosed in full.
2. **Pipeline choices fixed on simulated data.** Autoencoder architecture, latent size, clustering model, number of initialisations and the prediction-strength threshold were selected on simulated data (SparseDOSSA2), by rules fixed before the simulation results were seen.
3. **Label-free clustering.** Pre-processing, autoencoder training, Gaussian-mixture clustering and MMUPHin batch adjustment do not use disease labels. Labels enter only in the confounding diagnostics and in the classifiers for H3.
4. **No information leakage.** Under leave-one-cohort-out, all pre-processing, representation, clustering and classifier parameters are fitted on the source cohorts only; the held-out cohort is never used for fitting or tuning.
5. **Fixed decision rules.** Thresholds, null models, multiplicity correction and the criteria for support of H1–H3 are fixed in advance. Supported and unsupported outcomes will both be reported.
6. **Scripted, reproducible analysis.** All analyses run from version-controlled scripts with fixed random seeds (registered commit tagged `prereg-v1.2.1`). Any deviation will be reported with its reason in a time-stamped OSF update.

## Study design

Attached files: `analysis_plan.md`, `metagenomic-clustering_prereg-v1.2.1.zip`.

**Overview.** Secondary analysis of existing, publicly available shotgun stool metagenomes; no conditions or treatments are administered. The design has three parts: a simulation study (E0), an observational multi-cohort clustering study (E1) and a paired comparison of classifiers (E2). Full details are in the attached plan (`analysis_plan.md`, §3–7).

**Data structure.** Case–control samples nested in cohorts (studies). CRC: 10 cohorts, 1,314 samples (660 CRC, 654 controls). IBD patients: 5 cohorts, 640 samples (secondary). One sample per subject, so disease status is a between-subject (unpaired) factor. Cohort is the blocking and replication unit: every confirmatory evaluation is leave-one-cohort-out (train on the other cohorts, evaluate on the held-out cohort).

**E0 — simulation (factorial).** The data are synthetic profiles generated with SparseDOSSA2, using a template fitted to the CRC control samples. Factors:
- Scenario (11 levels): no structure; a continuous gradient; and k = 2, 3 or 4 planted clusters at three separation levels.
- Sample size: 650 or 1,300.
- Replicates: 50 per cell.
- Clustering method (5 levels): autoencoder + Gaussian mixture; PCA + Gaussian mixture; k-means; PAM–JSD; Dirichlet-multinomial mixture.

All methods are applied to the same simulated datasets, so method is a within-dataset (paired) factor. Outcomes: false-positive rate, detection rate and adjusted Rand index (ARI) at the true k.

**E1 — existence and reproducibility (H1, H1b, H2).** Each representation × clustering method is applied to the same samples, so methods are compared paired by held-out cohort. Each analysis is run twice, without and with MMUPHin batch adjustment, and both versions must agree. Outcomes:
- number of clusters k* (prediction strength ≥ 0.8), compared against a Gaussian no-cluster null;
- leave-one-cohort-out ARI, normalised mutual information (NMI) and transfer prediction strength;
- cluster–cohort NMI.

**E2 — diagnostic value (H3, CRC only).** Four classifier configurations use the same learner (L1-logistic regression) and are evaluated on the same held-out samples:
- A: CLR features (reference);
- B: latent space only;
- C: A plus cluster probabilities;
- D: cluster-stratified mixture of experts.

Comparisons are paired within each held-out cohort (n = 10). The primary outcome is ΔAUC versus A (one-sided Wilcoxon signed-rank test over cohorts, Holm correction); ΔMCC is a secondary outcome.

**Counterbalancing.** Not applicable (no treatment order). Randomness in data splits, initialisations and simulation is controlled with fixed seeds.

## Data collection procedures

**No new data are collected.** This is a secondary analysis of existing, publicly available data.

**Source and sampling frame.** `curatedMetagenomicData` version 3.20.0 (Bioconductor 3.23; Pasolli et al. 2017), a curated collection of uniformly processed public shotgun metagenomes. We use species-level relative abundances from MetaPhlAn 3. The sampling frame is every study in this resource with a colorectal cancer (CRC) or inflammatory bowel disease (IBD) label. The data were downloaded on 06 Oct 2026 with R 4.6.1. Participants were recruited by the original studies; recruitment methods are described in the original publications.

**Population.** Adults with CRC or IBD, and healthy controls, from case–control and cohort studies that sequenced stool samples.

**Inclusion criteria.** Samples were included if they met all of the following:
- CRC or IBD case, or healthy control (adenoma and other conditions excluded);
- stool sample;
- age ≥ 18 years;
- no current antibiotic use.

One sample per subject was kept (the earliest time point).

**Near-duplicate removal.** Sample pairs with Pearson r > 0.99 on log10 relative abundance were treated as the same specimen or subject. For cross-study pairs, the sample from the smaller study was dropped; for within-study pairs, the later sample was dropped. This removed 78 ThomasAM_2019_c samples (a re-sequenced subset of YachidaS_2019) and one sample each from GuptaA_2019 and NielsenHB_2014.

**Cohort eligibility (re-checked after de-duplication).**
- Diagnostic analyses: ≥ 20 cases and ≥ 20 controls.
- Patient-only clustering: ≥ 20 cases.

After de-duplication, ThomasAM_2019_c fell below eligibility and was excluded.

**Final samples and geographic origin.**
- **CRC:** 10 cohorts, 1,314 samples (660 CRC, 654 controls), from Japan, China, Germany, France, Austria, USA, Canada/USA, India and Italy (two cohorts).
- **IBD patients:** 5 cohorts, 640 samples, from the Netherlands, Denmark/Spain, China/Denmark/Spain and the USA (two cohorts).
- **IBD NielsenHB_2014:** 81 IBD, 236 controls; exploratory only.

The selection flow and per-cohort counts are in the attached archive (`results/tables/selection_flow.csv`, `cohort_summary.csv`) and the attached plan (§3).

**Batch information.** Each cohort was sequenced separately (different centres, protocols and sequencing depths). Cohort is therefore treated as the batch variable and handled by leave-one-cohort-out evaluation and MMUPHin adjustment.

**Simulated data (E0).** Synthetic datasets will be generated with SparseDOSSA2 from a template fitted to the CRC control samples. Scenarios, sample sizes and replicates are given in the Study design section.

**Duration.** The real data were already assembled before registration (06 Oct 2026). No further data collection is planned.

## Sample size

**Units and nesting.** Samples (one per subject) are nested in cohorts (studies). Cohort is the unit of replication for leave-one-cohort-out (LOCO) evaluation. Sample sizes are fixed by the existing data and are **not equal across cohorts**; no subsampling or balancing is done.

**CRC (primary): 10 cohorts, 1,314 samples (660 CRC / 654 controls).**

| Cohort | Country | Samples (CRC / control) |
|---|---|---|
| YachidaS_2019 | Japan | 509 (258 / 251) |
| YuJ_2015 | China | 128 (74 / 54) |
| WirbelJ_2018 | Germany | 125 (60 / 65) |
| ZellerG_2014 | France | 114 (53 / 61) |
| FengQ_2015 | Austria | 107 (46 / 61) |
| VogtmannE_2016 | USA | 104 (52 / 52) |
| ThomasAM_2018b | Italy | 60 (32 / 28) |
| GuptaA_2019 | India | 59 (29 / 30) |
| HanniganGD_2017 | Canada/USA | 55 (27 / 28) |
| ThomasAM_2018a | Italy | 53 (29 / 24) |

Analysis sets: CRC-all, n = 1,314; CRC-patients, n = 660. YachidaS_2019 contributes 39% of the samples. Because replication and diagnostic outcomes are summarised as the **median across held-out cohorts**, each cohort carries equal weight regardless of its size.

**IBD patients (secondary): 5 cohorts, 640 patients.**

| Cohort | Country | IBD patients |
|---|---|---|
| VilaAV_2018 | Netherlands | 355 |
| LiJ_2014 | China/Denmark/Spain | 129 |
| NielsenHB_2014 | Denmark/Spain | 81 |
| HMP_2019_ibdmdb | USA | 55 |
| HallAB_2017 | USA | 20 |

NielsenHB_2014 (81 IBD / 236 controls) is also used for an exploratory within-cohort diagnostic analysis. It is the only IBD cohort with ≥ 20 controls.

**E2 (H3).** The unit of analysis for the confirmatory test is the held-out cohort: n = 10 paired ΔAUC values (one-sided Wilcoxon signed-rank test). Within each cohort, AUC is computed on all of its samples.

**E0 (simulation).**
- 11 scenarios × 2 sample sizes (650 and 1,300 samples per dataset, matching the patient-only and all-sample analyses) × 50 replicates = 1,100 simulated datasets.
- Every clustering method is applied to every dataset.

**Other fixed sizes.**
- Null distributions: 100 Gaussian datasets per analysis.
- Autoencoder: 5 training seeds.
- Prediction strength: 50 random splits.
- Confidence intervals: 1,000 bootstrap resamples.

## Starting and stopping rules

**No new data are collected, and the full eligible dataset is used.** The dataset is fixed at `curatedMetagenomicData` 3.20.0 as downloaded on 06 Oct 2026 (CRC: 10 cohorts, 1,314 samples; IBD: 5 cohorts, 640 patients). The sample size does not depend on results. Studies added in later releases of the resource will not be included in the confirmatory analyses; they may be reported as exploratory.

**End of pilot and start of the study.** Pilot work consisted of pipeline development on **simulated data only**. It ends with this registration. The confirmatory analyses then run in a fixed order:
1. the registered E0 simulation;
2. E1 (existence and reproducibility) on the real data;
3. E2 (diagnostic value) on the real data.

No clustering, dimensionality reduction or autoencoder training is run on the real data before registration.

**Stopping rules.** There is no interim analysis and no optional stopping:
- Every planned analysis (all datasets, methods, batch versions and cohorts) is run to completion and reported, whatever the intermediate results.
- E0 results determine how real-data results are interpreted (the false-positive gate), but they do not stop or alter E1/E2.
- E2 is run even if H1 is not supported: with k fixed at the BIC-optimal k ≥ 2, reported as exploratory.
- The simulation study has a fixed number of replicates (50 per scenario and sample size); no replicates are added or removed after results are seen.
- If an analysis fails for technical reasons (e.g. non-convergence), the failure is reported and handled as described under data exclusion; it is not a reason to stop the study.

## Manipulated variables

**None for the real data.** The study is observational: there is no randomization, and no variable is manipulated in the subjects. Disease status and cohort are observed, not assigned.

**Simulation study (E0) only.** The following factors are set by the researchers when generating synthetic data:
- **Cluster structure:** none; continuous gradient; or k = 2, 3 or 4 planted clusters.
- **Separation:** three levels.
  - s1: 20 species, effect size 8.
  - s2: 40 species, effect size 4.
  - s3: 40 species, effect size 8.
- **Sample size:** 650 or 1,300.

There are 50 replicates per combination, and the replicate seeds are fixed. Details: Study design section and the attached plan §6.

The analytic configurations compared in E1/E2 are measured analytic choices, not manipulated variables; they are described under Statistical models. These are:
- representation × clustering method;
- unadjusted vs MMUPHin-adjusted;
- classifier configurations A–D.

## Measured variables

**Input data.** Species-level relative abundance profiles of stool metagenomes (MetaPhlAn 3, as provided by curatedMetagenomicData 3.20.0). Pre-processing is fitted on training data only:
1. Keep species detected in ≥ 10% of training samples.
2. Replace zeros by multiplicative replacement.
3. Apply the centred log-ratio (CLR) transform.

Every E1 analysis is run on unadjusted data and on data adjusted with MMUPHin `adjust_batch` (batch = cohort, no disease covariate). For PAM–JSD and the Dirichlet-multinomial mixture, profiles are aggregated to genus level.

**Observed labels.**
- Disease status: CRC vs control; IBD vs control (NielsenHB_2014 only).
- Cohort (study) identifier.

Disease status is used only in the confounding diagnostics and the classifiers (E2). It is never used in pre-processing, batch adjustment, representation learning or clustering.

**Outcome measures.**
- **E0 (simulation).**
  - False-positive rate: k* > 1 when no clusters are planted.
  - Detection rate: k* equals the true k.
  - Adjusted Rand index (ARI) at the true k.
- **E1 (H1, H1b, H2).**
  - Number of clusters k* and prediction strength at k*, compared with a Gaussian null.
  - Leave-one-cohort-out ARI and normalised mutual information (NMI) between transferred and de-novo cluster labels.
  - Transfer prediction strength.
  - Cluster–cohort NMI and Cramér's V.
  - Cluster–disease association: Cochran–Mantel–Haenszel test stratified by cohort.
  - Autoencoder stability across seeds (linear CKA).
- **E2 (H3).**
  - Primary: per-cohort AUC of configurations A–D and ΔAUC versus A.
  - Secondary: MCC at a fixed 0.5 threshold, sensitivity at 90% specificity, AUPRC and Brier score.

Exact definitions: attached plan §5–7.

## Indices

**1. CLR features.** For sample i with species proportions x_i1…x_iD (after the prevalence filter):
- Zero replacement: each zero is replaced by δ = ½ × the smallest non-zero proportion in the training data. Non-zero values are rescaled multiplicatively so the profile sums to 1.
- Transform: CLR(x_ij) = log(x_ij) − (1/D) Σ_d log(x_id).
- Features are then standardised to mean 0 and SD 1, with means and SDs from the training data.

**2. Latent representation.**
- Autoencoder: z_i = 16-dimensional bottleneck output of the encoder (128–64–16).
- PCA comparator: scores on the first 16 principal components of the standardised CLR features.

**3. Cluster membership.** A Gaussian mixture with diagonal covariance is fitted to z.
- Posterior probabilities: p_ic = P(cluster c | z_i).
- Hard label: argmax_c p_ic.

**4. Prediction strength (Tibshirani & Walther 2005).**
- Split the data in two halves, A and B. Cluster both halves with k clusters, and assign the B samples to the clusters of the A model.
- For each B-cluster c of size n_c: PS_c = (number of pairs in c that the A model also places together) / (n_c(n_c − 1)/2).
- PS(k) = min over c of PS_c, averaged over 50 random splits. PS(1) = 1 by definition.
- Number of clusters: k* = largest k in {1,…,8} with PS(k) ≥ 0.8; k* = 1 if no k ≥ 2 qualifies.

**5. Transfer prediction strength.** Same statistic, with the source-cohort model as clustering A and the held-out cohort's own clustering as clustering B.

**6. Null thresholds.**
- Gaussian null: 100 datasets simulated with the mean and covariance of the observed latent data.
- Threshold: the 95th percentile of the null distribution of PS(k*) for H1, and of the median LOCO ARI for H2.

**7. Agreement and association.**
- Agreement between transferred and de-novo labels: ARI (Hubert & Arabie 1985) and NMI (arithmetic-mean normalisation).
- Cramér's V = sqrt(χ² / (n × (min(r, c) − 1))), for cluster × cohort and cluster × disease tables.
- Stability across autoencoder seeds: linear CKA.

**8. Diagnostic indices (E2).**
- Configuration D prediction: ŷ_i = Σ_c p_ic × f_c(x_i), where f_c is an L1-logistic classifier trained on all training samples weighted by p_ic.
- AUC: computed per held-out cohort.
- ΔAUC_j = AUC_j(C or D) − AUC_j(A) for held-out cohort j; summarised as the median over the 10 cohorts.
- MCC = (TP·TN − FP·FN) / sqrt((TP+FP)(TP+FN)(TN+FP)(TN+FN)), with predicted class = 1 if predicted probability ≥ 0.5.

Exact implementation: attached plan §4–7 and source archive (`src/mgclust/`).

## Statistical models

Full specification: attached plan §4–8; implementation: attached source archive (`src/mgclust/`, `R/`). Summary:

**Common pre-processing** (fitted on training data only): prevalence filter ≥ 10%; multiplicative zero replacement; CLR transform; standardisation. Every E1 analysis is run twice: unadjusted, and MMUPHin `adjust_batch` (batch = cohort, no covariates).

**Models**
- **Autoencoder** (PyTorch).
  - Architecture: fully connected encoder 128–64–16 with a symmetric decoder; ReLU activations; dropout 0.1.
  - Training: MSE loss; Adam optimiser (learning rate 1e-3, weight decay 1e-4, batch size 64).
  - Early stopping on a 10% validation split: patience 20 epochs, maximum 500 epochs.
  - 5 training seeds; decisions use the median over seeds.
- **Comparator:** PCA with 16 components on the same standardised CLR input.
- **Clustering:** Gaussian mixture with diagonal covariance (scikit-learn; reg_covar 1e-4; 10 initialisations; default convergence tolerance 1e-3, max 100 EM iterations), k ∈ {1,…,8}. k* = largest k with mean prediction strength ≥ 0.8 (2-fold, 50 splits); k* = 1 if none.
- **Classical baselines:**
  - PAM on Jensen–Shannon divergence of genus profiles: k* by the same prediction-strength rule; Calinski–Harabasz as secondary.
  - Dirichlet-multinomial mixture on genus pseudo-counts (depth 10^4): k* by the Laplace approximation.
  - k-means on CLR (10 initialisations).
- **Classifiers (E2):**
  - L1-penalised logistic regression (liblinear solver). C is chosen from 20 log-spaced values in [10^-3, 10^1] by inner leave-cohort-out cross-validation maximising AUC; max 5,000 iterations.
  - Secondary learner: random forest (500 trees, max_features = sqrt).

**H1 (existence).** For each dataset (CRC-all, CRC-patients, IBD-patients), each version and each method:
- Compute k* and the observed prediction strength PS(k*).
- Null model: 100 Gaussian datasets with the mean and covariance of the observed latent data (SigClust principle), each analysed identically.
- **Supported** if, in both versions, k* ≥ 2 and observed PS(k*) > the null 95th percentile.

**H1b (autoencoder vs PCA).** **Supported** if H1 is supported for the autoencoder and either:
- H1 is not supported for PCA-16; or
- per-cohort LOCO ARI is higher for the autoencoder than for PCA (paired one-sided Wilcoxon signed-rank test over held-out cohorts, α = 0.05).

**H2 (reproducibility), leave-one-cohort-out.** For each held-out cohort j:
- Fit pre-processing, representation and mixture on the other cohorts, and transfer the labels to j.
- Cluster j alone with the same k.
- Compare the two labelings by ARI, NMI and transfer prediction strength.
- Null: median LOCO ARI on 100 Gaussian datasets with the same cohort sizes.

**Supported** if H1 is supported and, in both versions:
- (i) median ARI > null 95th percentile;
- (ii) median transfer PS ≥ 0.8;
- (iii) cluster–cohort NMI < 0.10.

Superiority over each classical baseline: paired one-sided Wilcoxon on per-cohort ARI, Holm-corrected over three comparisons. Confounding check: cluster × disease association by a Cochran–Mantel–Haenszel test stratified by cohort (reported, not a decision criterion).

**H3 (diagnostic value, CRC, LOCO over 10 cohorts).** Configurations, all with the same learner:
- A: CLR features.
- B: latent space only (descriptive).
- C: CLR features + GMM posterior probabilities.
- D: mixture of experts. One classifier per cluster on CLR features, trained with the posterior as sample weight; prediction = posterior-weighted average.

Contrasts:
- Primary: C − A and D − A in per-cohort AUC.
- **Supported** if the median ΔAUC ≥ 0.02 and the one-sided Wilcoxon signed-rank p < 0.05 (n = 10 cohorts) after Holm correction over the two contrasts.
- Per-cohort ΔAUC is reported with 95% paired-bootstrap CI (1,000 stratified resamples).
- Secondary: ΔMCC at threshold 0.5 (descriptive).

No interactions or subgroup tests are confirmatory. A cluster × disease interaction (MaAsLin2, cohort as random effect) is exploratory.

**Controls and checks.**
- **E0 simulation as positive and negative controls:** planted clusters (positive) and no-cluster and continuous-gradient data (negative), 50 replicates per scenario × sample size (650, 1,300).
- **Contingency (interpretability gate):** a method's real-data H1/H1b/H2 conclusions are interpreted only if its E0 false-positive rate is ≤ 10% at both sizes. Results of methods failing the gate are still reported, labelled as not interpretable.
- **Contingency for E2:** if H1 is not supported for CRC, C and D are run with k fixed at the BIC-optimal k ≥ 2 and reported as exploratory, not as a test of H3.
- **Pre-registration pipeline checks (already done on simulated data):** a negative control (disease independent of clusters) gave ΔAUC = 0.000; a positive control (disease only in one cluster) gave ΔAUC(D − A) = +0.077, improving in 10/10 cohorts.
- **Convergence:**
  - Autoencoder: early stopping as above.
  - A non-converged GMM, DMM or logistic fit is refitted once with a new seed. If it still fails, the failure is reported and that cohort is excluded from that comparison only.

## Transformations

**Coding.** Disease: 1 = case, 0 = control. Cohort is not a model covariate; it defines the leave-one-cohort-out splits, the MMUPHin batch and the CMH strata. Cluster labels are unordered categories in contingency tables; classifiers use them only as posterior probabilities (C) or sample weights (D).

**Abundance data, in order:**
1. MMUPHin batch adjustment (adjusted version only).
2. Keep species with prevalence ≥ 10%.
3. Multiplicative zero replacement (δ = ½ × smallest non-zero value).
4. CLR transform.
5. Standardise each feature to mean 0, SD 1.

All parameters are estimated on training data only.

**Classical baselines** use genus-level proportions: Jensen–Shannon distance for PAM, and pseudo-counts (× 10^4) for DMM.

No other recoding or imputation; no missing values.

## Inference criteria

**Interpretability gate.** A method's real-data conclusions (H1, H1b, H2) are interpreted only if its false-positive rate in the E0 simulation is ≤ 10% at both sample sizes.

**H1 (existence).** Supported if, in both the unadjusted and MMUPHin-adjusted versions:
- k* ≥ 2 (prediction strength ≥ 0.8); and
- observed prediction strength > the 95th percentile of a Gaussian null (100 datasets). This is equivalent to a one-sided test at α = 0.05.

**H1b (autoencoder vs PCA).** Supported if H1 holds for the autoencoder and either:
- H1 fails for PCA; or
- per-cohort LOCO ARI is higher for the autoencoder (paired one-sided Wilcoxon signed-rank test, α = 0.05).

**H2 (reproducibility).** Supported if H1 holds and, in both versions:
- median LOCO ARI > the null 95th percentile;
- median transfer prediction strength ≥ 0.8;
- cluster–cohort NMI < 0.10.

Superiority over the classical baselines: paired one-sided Wilcoxon test, α = 0.05, Holm-corrected over three comparisons.

**H3 (diagnostic value).** Supported if configuration C or D improves on A by:
- a median ΔAUC ≥ 0.02 across the 10 held-out cohorts; and
- a one-sided Wilcoxon signed-rank p < 0.05 after Holm correction over the two contrasts (C − A, D − A).

MCC is descriptive only.

**Multiplicity.** Holm correction within each hypothesis family. CRC is the primary dataset; IBD results are secondary and are not combined with CRC. Requiring agreement across both batch versions is a conjunctive rule, so it does not inflate false positives.

**Tails.** All tests are one-sided because every hypothesis predicts a specific direction (more structure, better replication, higher AUC). All effect sizes are reported with 95% bootstrap CIs, and both supported and unsupported outcomes are reported.

## Data inclusion and exclusion

**Inclusion.** All samples in curatedMetagenomicData 3.20.0 that meet all of the following:
- from a study with a CRC or IBD label;
- a case or healthy control (adenoma and other conditions excluded);
- a stool sample from an adult (≥ 18 years);
- no current antibiotic use.

One sample per subject is used (the earliest time point).

**Exclusion.**
- **Near-duplicates:** pairs with Pearson r > 0.99 on log10 abundance. The sample from the smaller study is dropped, or the later sample if both are from the same study.
- **Ineligible cohorts:** fewer than 20 cases and 20 controls for diagnosis, or fewer than 20 cases for patient-only clustering.

Final sets: CRC, 10 cohorts, 1,314 samples; IBD, 5 cohorts, 640 patients.

**Outliers.** No outlier removal; all eligible samples are analysed. Zeros are handled by multiplicative replacement.

**Technical failures.** A non-converged fit is refitted once with a new seed. If it still fails, the affected cohort is excluded from that comparison only, and the exclusion is reported.

## Missing data

**Abundance data.** There are no missing values. Species not reported in a sample are true zeros (not detected) and are handled by multiplicative zero replacement, not imputation.

**Outcome and grouping variables.** Disease status and cohort are complete for all included samples (inclusion requires them).

**Eligibility metadata.**
- Age: if numeric age is missing, the recorded age category is used (adult or senior). Samples with neither are excluded.
- Antibiotic use: samples with missing current-antibiotic status are retained (treated as not reported current use). Only samples recorded as current users are excluded.

No other covariates are used, so no imputation is performed. All models use all included samples.

## Other — context and additional information

**Prior access to the data (disclosure).** The data are existing and public. Before registration the authors:
- built the dataset and removed near-duplicates;
- computed descriptive statistics and PERMANOVA (cohort R² = 0.087 vs disease 0.005);
- ran the reference classifier only (configuration A, CLR features): LOCO median AUC 0.740 (LASSO) and 0.766 (random forest); MCC 0.357 and 0.370.

All pipeline development and tuning used **simulated data only**. **No clustering, dimensionality reduction or autoencoder training has been run on the real data.** Configuration A informs no decision rule except as the H3 reference.

**Positioning.** This is a confirmatory falsification test of claims that deep latent spaces reveal discrete, reproducible, diagnostically useful gut-microbiome clusters. It does not propose a new method. Supported and unsupported outcomes will both be reported.

**Materials.** The analysis plan v1.2.1 and source code are frozen at git tag `prereg-v1.2.1` (commit d2151b1), attached as `analysis_plan.md` and a source archive. The plan was drafted for the OSF *Secondary Data Analysis* template; this standard template was used instead, with prior data access declared here.

**Reporting and deviations.** Reporting will follow STORMS and TRIPOD+AI. Any deviation will be listed with its reason in a time-stamped OSF update and in the paper's supplement.


---

# Appendix — first draft for the Secondary Data Analysis template (not submitted as such)

### Data: name, source, identifier and access

- Dataset: `curatedMetagenomicData` version 3.20.0 (Bioconductor 3.23; Pasolli et al. 2017, Nat Methods 14:1023). Species-level relative abundance from MetaPhlAn 3, shotgun stool metagenomes.
- Public and openly available without access restrictions; downloaded on 06 Oct 2026 with R 4.6.1.
- Studies used (CRC): FengQ_2015, GuptaA_2019, HanniganGD_2017, ThomasAM_2018a, ThomasAM_2018b, VogtmannE_2016, WirbelJ_2018, YachidaS_2019, YuJ_2015, ZellerG_2014. IBD: the five studies listed in `results/tables/cohort_summary.csv` (attached archive).

### Data collection (original studies)

Case–control and cohort studies of CRC and IBD that collected stool samples and performed shotgun sequencing; processed uniformly by the curatedMetagenomicData team with MetaPhlAn 3. Details are in the original publications and the curatedMetagenomicData documentation.

### Sampling, inclusion and exclusion

Inclusion: studies with a CRC or IBD label; CRC/IBD cases and healthy controls only (adenoma and other conditions excluded); stool; adults (≥ 18 y); no current antibiotic use; one sample per subject (earliest time point). Near-duplicates (Pearson r > 0.99 on log10 relative abundance) were removed. This removed 78 ThomasAM_2019_c samples, which are a re-sequenced subset of YachidaS_2019; after this the cohort fell below eligibility and was excluded. Cohort eligibility: ≥ 20 cases and ≥ 20 controls for diagnostic analyses; ≥ 20 cases for patient-only clustering.

Final sets:
- CRC: 10 cohorts, 1,314 samples (660 CRC / 654 controls).
- IBD patients: 5 cohorts, 640 samples.
- IBD NielsenHB_2014: 81 IBD / 236 controls; exploratory only.

Selection flow: `results/tables/selection_flow.csv`.

### Variables

Input: species-level relative abundance profiles. Labels: disease status (CRC vs control; IBD vs control) and study (cohort) identifier. No other covariates enter the confirmatory analyses.

Pre-processing, all fitted on training data only:
1. Prevalence filter ≥ 10%.
2. Multiplicative zero replacement.
3. Centred log-ratio transform.
4. Two batch versions of every H1/H1b/H2 analysis: unadjusted, and MMUPHin `adjust_batch` with batch = cohort and no disease covariate.

Attached plan §4.

### Prior work with the data and prior knowledge (disclosure)

Before registration the authors have:
- built the dataset, computed descriptive statistics and PERMANOVA. Cohort explains R² = 0.087 of Aitchison variance in CRC, versus 0.005 for disease.
- detected and removed near-duplicates.
- run the reference classifier (configuration A: LASSO and random forest on CLR features) on the real CRC data. Leave-one-cohort-out median AUC was 0.740 (LASSO) and 0.766 (random forest); MCC at threshold 0.5 was 0.357 and 0.370.
- developed and calibrated the clustering pipeline **on simulated data only** (SparseDOSSA2), including a pilot calibration (E0) of all clustering methods.
- tested the full E1/E2 pipeline end to end on simulated multi-cohort data with positive and negative controls.
- performed a literature check.

**No clustering, dimensionality reduction or autoencoder training has been run on the real study data.** The authors have therefore not seen any cluster structure, latent representation or cluster-based classifier result in the real data. The reference AUC/MCC of configuration A is known; it is the comparator for H3 and does not inform any other decision rule. Full list: attached plan §10.

Other publications using these cohorts exist (e.g. Wirbel 2019, Thomas 2019 meta-analyses of CRC classifiers; MMUPHin, Ma 2022, for IBD clustering); the authors have read them and they are cited in the plan.

### Statistical models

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

### Effect sizes

- ARI and NMI (agreement between transferred and de-novo clusters).
- Prediction strength.
- NMI and Cramér's V (cluster–cohort).
- ΔAUC (C or D minus A) per cohort with 95% paired-bootstrap CI (1,000 resamples).
- ΔMCC at a fixed 0.5 probability threshold (secondary, descriptive).
- AUPRC, sensitivity at 90% specificity and Brier score.

### Statistical power

Power for H1/H2 is established by simulation (E0, registered run), not by formula. In the pilot (10 replicates, n = 600), the proposed pipeline detected strongly separated k = 2 in all replicates and k = 3 in 70–90%, but rarely k ≥ 4. A negative result will therefore be interpreted as excluding strongly separated structure with few clusters, not all discrete structure. E0 detection rates will be reported next to every real-data conclusion. For H3, n = 10 held-out cohorts; with Holm correction over two comparisons, a one-sided Wilcoxon signed-rank test requires a consistent improvement in most cohorts.

### Inference criteria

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

### Data exclusion, missing data and outliers

No samples are excluded beyond the inclusion rules above. There are no missing abundance values; zeros are handled by multiplicative replacement. No outlier removal. If an analysis fails numerically for a cohort (e.g. a model does not converge), this will be reported, the cohort will be excluded from that comparison only, and the event will be listed as a deviation.

### Reliability and robustness

- Autoencoder trained with 5 seeds; decisions use the median, and stability is reported as linear CKA.
- Every H1/H1b/H2 analysis is run unadjusted and MMUPHin-adjusted, and both must agree.
- Sensitivity analyses (exploratory):
  - excluding the two low-depth cohorts;
  - prevalence thresholds of 5% and 20%;
  - full-covariance GMM and latent size 8;
  - random-forest learner;
  - per-cohort standardisation as alternative batch handling.

### Exploratory analyses

Analyses that are not confirmatory and will be reported as such:
- UMAP and other visualisations of the latent space, with trustworthiness, continuity and kNN preservation.
- ANCOM-BC2 cluster signatures compared with classical enterotype drivers.
- Cluster-by-disease interaction (MaAsLin2).
- Within-cohort diagnosis for IBD NielsenHB_2014.
- All sensitivity analyses above.

### Other

Reporting will follow STORMS and TRIPOD+AI. Deviations from this plan will be listed with reasons in a time-stamped OSF update and in the paper's supplementary material.
