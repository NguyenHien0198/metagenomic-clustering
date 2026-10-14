# Pre-registered analysis plan

**Title.** Are deep-learning gut microbiome clusters reproducible and diagnostically useful? A pre-registered multi-cohort test.

**Version.** 1.2.1 (13 Oct 2026; 1.2 with a shorter title, no change to the analysis. 1.2 = 1.1 plus threshold review, MCC as secondary outcome and the classical-baseline E0 pilot, see §10). **Frozen for registration on 13 Oct 2026** (git tag `prereg-v1.2.1`); registered on OSF (template: *Preregistration for Secondary Data Analysis*) before any clustering, dimensionality reduction or autoencoder training is run on real data. Any later change is a deviation (§11). **Registered:** https://osf.io/vr5bp (14 Oct 2026, under embargo; OSF project: https://osf.io/ysqke).

**Code.** `metagenomic-clustering/` (this repository). The registered version is the commit tagged `prereg-v1.2.1`; its hash and a source archive are attached to the OSF entry. Development history before registration: `docs/e0_development_notes.md`, `docs/literature_check.md`.

---

## 1. Background and positioning

Whether gut-microbiome composition forms discrete groups (enterotypes) or continuous gradients is unresolved (Arumugam 2011; Koren 2013; Knights 2014; Costea 2018; Frioux 2023). Cross-study analyses with classical methods found no reproducible discrete structure in IBD (MMUPHin; Ma et al. 2022). Recent work proposes that deep representations reveal clearer, more reproducible clusters (VAE-based "deep enterotyping", Qiao & Ma 2026, preprint; autoencoder archetypes, Meawad et al. 2025), and that community types can stratify CRC classifiers (Guven Gulhan et al. 2024).

This study is a **confirmatory falsification test** of the claim that a deep latent space reveals discrete, reproducible and diagnostically useful structure. It is not a proposal of a new clustering method. Its distinguishing features are: a no-cluster null in which k = 1 is an admissible answer; calibration of every pipeline on simulated data with and without clusters; leave-one-cohort-out replication with and without batch correction; a matched linear comparator (PCA with the same clustering model) to isolate the contribution of the deep representation; and pre-registration.

## 2. Hypotheses

| | Hypothesis | Data |
|---|---|---|
| **H1 — existence** | In the autoencoder latent space, samples form discrete clusters beyond what a matched no-cluster null produces. | CRC (all; patients only) — primary. IBD patients — secondary |
| **H1b — added value of depth** | The autoencoder latent space supports discrete structure more strongly than PCA of the same dimension with the same clustering model. | as H1 |
| **H2 — reproducibility** | Clusters learned on source cohorts replicate in a held-out cohort, better than a null and than classical clustering, and are not explained by cohort membership. | as H1 |
| **H3 — diagnostic value** | Cluster information improves cross-cohort CRC-vs-control discrimination over a model that does not use it. | CRC only |

The IBD analyses are a secondary, conceptual replication of MMUPHin (Ma et al. 2022) in a deep latent space; only one IBD cohort has enough healthy controls, so IBD is not used for H3.

Each hypothesis has a decision rule fixed in §7. Supported and unsupported outcomes are reported in full.

## 3. Data (existing; status of access disclosed in §10)

- Source: `curatedMetagenomicData` 3.20 (Bioconductor 3.23), MetaPhlAn 3 species-level relative abundance, shotgun only.
- Inclusion (`R/01_build_dataset.R`): studies with a CRC or IBD label; cases and healthy controls only (adenoma and other conditions excluded); stool; adults (≥ 18 y); no current antibiotic use; one sample per subject (earliest time point).
- Near-duplicate removal: sample pairs with Pearson r > 0.99 on log10 relative abundance are treated as the same specimen/subject; for cross-study pairs the sample of the smaller study is dropped, for within-study pairs the later one. This removed 78 ThomasAM_2019_c samples (a re-sequenced subset of YachidaS_2019, independently documented elsewhere) and one sample each in GuptaA_2019 and NielsenHB_2014; the two remaining ThomasAM_2019_c samples fall below the eligibility threshold, so the cohort is excluded.
- Cohort eligibility (re-checked after de-duplication): *diagnostic* if ≥ 20 cases and ≥ 20 controls; *patient clustering* if ≥ 20 cases.

| Set | Cohorts | Samples | Cases / controls | Use |
|---|---|---|---|---|
| CRC | 10 (JPN, CHN, DEU, FRA, AUT, USA, CAN/USA, IND, ITA ×2) | 1,314 | 660 / 654 | H1, H1b, H2, H3 |
| IBD patients | 5 (NLD, DNK/ESP, CHN/DNK/ESP, USA ×2) | 640 | 640 / — | H1, H1b, H2 (secondary) |
| IBD NielsenHB_2014 | 1 | 317 | 81 / 236 | exploratory only |

## 4. Pre-processing (all parameters fitted on training data only)

1. Prevalence filter: keep species detected in ≥ 10% of training samples.
2. Zero replacement: multiplicative replacement with δ = ½ × smallest non-zero training proportion.
3. Centred log-ratio (CLR).
4. Batch handling — every H1/H1b/H2 analysis is run in two versions: **unadjusted**, and **MMUPHin-adjusted** (`adjust_batch`, batch = cohort, no disease covariate, hence label-free; transductive because the held-out cohort's unlabelled profiles are used — declared and accepted). Cohort explains R² = 0.087 of Aitchison variance in CRC versus 0.005 for disease (PERMANOVA), so unadjusted clusters may track cohort; adjustment may remove genuine between-population differences. Requiring agreement across both versions (§7) guards against both.

## 5. Methods

**Representation (tested).** Fully connected autoencoder, encoder 128–64–16, symmetric decoder, ReLU, dropout 0.1, weight decay 1e-4, Adam (lr 1e-3, batch 64), MSE loss on standardised CLR input, early stopping on a 10% validation split (patience 20, max 500 epochs). Trained with 5 seeds; H1/H2 decisions use the median over seeds; stability reported as mean pairwise linear CKA. Latent size 16 was fixed on simulations (§6, E0 development).

**Representation (matched comparator, H1b).** PCA with 16 components on the same standardised CLR input.

**Clustering model for both.** Gaussian mixture with **diagonal** covariance (reg_covar 1e-4, 10 initialisations), k ∈ {1,…,8}; returns posterior membership probabilities. The configuration (AE latent 16 + diagonal GMM) was selected on simulated data by a rule fixed before the grid results were seen (highest detection rate with zero false positives; `docs/e0_development_notes.md` §3, §5).

**Classical baselines.** PAM on Jensen–Shannon divergence of genus-level profiles (Arumugam et al. 2011), k* by the prediction-strength rule below, Calinski–Harabasz reported as secondary; Dirichlet-multinomial mixture on genus-level counts (Holmes et al. 2012), k* by the Laplace approximation (its standard criterion, k = 1 admissible), prediction strength at k* reported as secondary — applying the prediction-strength rule to DMM needs ~200 DMM fits per dataset and is not feasible; k-means on CLR (10 initialisations). The classical methods are kept with their standard k criteria even though, in the E0 pilot, DMM-Laplace over-estimated k on every null dataset and PAM–JSD found clusters in 30% of gradient nulls (`docs/e0_development_notes.md` §6): showing how standard practice behaves is part of the falsification test, and the interpretability gate (§7) governs how their real-data results are read.

**Number of clusters.** For every method except DMM, k* = the largest k whose mean prediction strength (Tibshirani & Walther 2005; 2-fold, 50 random splits, 10 initialisations per fit) is ≥ 0.8; k* = 1 if none. BIC and gap statistic are reported as secondary criteria. The 0.8 threshold was retained because it was the only threshold with zero false positives for all methods on simulations (lowering to 0.7 raised k-means false positives to 30%).

**Classifiers (H3, CRC).** Same learner for every configuration: L1-logistic regression with C chosen by inner leave-cohort-out CV (primary); random forest, 500 trees (secondary).
- A: CLR features (reference; already run, §10)
- B: autoencoder latent representation only (descriptive: diagnostic signal retained by the unsupervised latent space)
- C: CLR features + GMM posterior membership probabilities
- D: cluster-stratified mixture of experts on CLR features — one classifier per cluster, trained with the posterior as sample weight; prediction = posterior-weighted average

C and D keep the features of A and only add cluster information, so H3 tests the value of the clusters, not the information loss of the latent space. In end-to-end tests on simulated data, a latent-only model (B) reached LOCO AUC 0.53–0.58 whereas CLR features (A) reached 0.76, because the unsupervised latent space retains the dominant variation (clusters, cohort) and drops a weaker disease signal (§10).

## 6. Experiments

**E0 — calibration on simulated data (registered run).** SparseDOSSA2 (Ma et al. 2021) with a template fitted to the CRC control samples (`fit_SparseDOSSA2`). Scenarios: (a) no structure; (b) a continuous gradient (one N(0,1) covariate affecting 40 species, effect 4); (c) k = 2, 3, 4 planted clusters at three separation levels — s1 = 20 species, effect 8; s2 = 40 species, effect 4; s3 = 40 species, effect 8 — with affected species drawn from the 60 most prevalent and random signs (rationale and pilot in `docs/e0_development_notes.md` §1). Sample sizes 650 and 1,300 (matching patient-only and all-sample analyses); 50 replicates per scenario and size. Methods: AE-16 + diagonal GMM, PCA-16 + diagonal GMM, k-means on CLR, PAM–JSD, DMM. Outcomes per method: false-positive rate (k* > 1 under a or b), detection rate (k* = true k under c), ARI at the true k.

**E1 — existence and reproducibility (H1, H1b, H2).** Leave-one-cohort-out. For held-out cohort j: fit pre-processing, representation and GMM on the other cohorts; transfer cluster labels to j; separately cluster j alone with the same k; compare by ARI and NMI (Hungarian matching only to pair clusters when comparing cluster mean profiles). Replication is also measured by the *transfer prediction strength*: the prediction-strength statistic with the source-cohort model as the training clustering and the held-out cohort's own clustering as the test clustering. (Splitting a small held-out cohort in two was too unstable: on simulated data with real, well-separated clusters, within-cohort prediction strength reached 0.8 in only 10–20% of ~130-sample cohorts, versus a median transfer prediction strength of 0.83 unadjusted and 0.96 MMUPHin-adjusted.) Null distributions: for H1, prediction strength at k* on 100 Gaussian datasets with the latent mean and covariance (SigClust principle; 20 random splits each); for H2, the median LOCO ARI on 100 such datasets with the same cohort sizes. Confounding diagnostics: NMI and Cramér's V between cluster and cohort, and between cluster and disease (Cochran–Mantel–Haenszel test stratified by cohort). Run for CRC-all, CRC-patients and IBD-patients; unadjusted and MMUPHin-adjusted; for the autoencoder, the PCA comparator and every classical baseline.

**E2 — diagnostic value (H3).** Leave-one-cohort-out over the 10 CRC cohorts (primary); repeated stratified 5-fold × 10 within each cohort (secondary). Cluster-by-disease interaction: MaAsLin2 with cohort as random effect (exploratory).

**Visualisation (descriptive).** UMAP (n_neighbors 15, min_dist 0.1) of the latent space, colour = cluster, opacity = maximum posterior; companion maps by cohort and disease. Trustworthiness, continuity and kNN preservation at k = 5, 10, 20, with both the latent and the CLR space as reference, compared with PCA, PCoA (Aitchison), t-SNE and UMAP on CLR.

## 7. Decision rules

**Interpretability gate (from E0).** H1/H1b/H2 conclusions for a method are interpretable only if its E0 false-positive rate is ≤ 10% at both sample sizes. Detection rates from E0 are reported next to every real-data conclusion, so that "no clusters found" is read as "no clusters of the kind this method can detect" (in the pilot, strongly separated k = 2 was always detected, k = 3 in 70–90% of replicates, k ≥ 4 rarely).

**H1 supported** for a dataset if, in **both** unadjusted and adjusted versions: (i) k* ≥ 2 for AE-16 + GMM; (ii) the observed prediction strength at k* exceeds the 95th percentile of the null distribution.

**H1b supported** if H1 is supported for the autoencoder and either (i) H1 is not supported for PCA-16 + GMM, or (ii) per-cohort LOCO ARI (E1) is higher for the autoencoder than for PCA (paired Wilcoxon over held-out cohorts, one-sided, α = 0.05).

**H2 supported** if H1 is supported and, in both versions: (i) median LOCO ARI across held-out cohorts > 95th percentile of the null; (ii) median transfer prediction strength across held-out cohorts ≥ 0.8; (iii) cluster–cohort NMI < 0.10 (for two clusters over ten cohorts of 130 samples, NMI ≈ 0.10 corresponds to the share of one cluster ranging from 10% to 90% across cohorts, and NMI ≈ 0.46 to clusters coinciding with groups of cohorts; the threshold tolerates geographic variation in cluster frequency but rejects cohort-defined clusters). Superiority over classical methods: paired Wilcoxon on per-cohort ARI, one-sided, α = 0.05, Holm-corrected over the three baselines.

**H3 supported** if, under LOCO with the L1-logistic learner, configuration C or D improves AUC over A by a median ΔAUC ≥ 0.02 across the 10 cohorts with one-sided Wilcoxon p < 0.05, Holm-corrected over the two comparisons (C, D). Per-cohort ΔAUC with 95% paired-bootstrap CI (1,000 resamples) is reported. The decision uses the improvement over A, not the absolute AUC: A already reaches a LOCO median AUC of 0.74 without any cluster information, so a high absolute AUC of C or D would not show that clusters help. **Secondary outcome:** Matthews correlation coefficient (MCC) at a fixed probability threshold of 0.5 (never tuned on the held-out cohort), reported for A–D as median per-cohort MCC and ΔMCC versus A with 95% paired-bootstrap CI; MCC is threshold-dependent and sensitive to cross-cohort calibration shift, so it is descriptive and not part of the decision rule. Sensitivity, specificity, AUPRC and Brier score are reported alongside. If H1 is not supported for CRC, C and D are still run with k fixed at the BIC-optimal k ≥ 2 and reported as exploratory.

## 8. Statistics

- 95% CIs: percentile bootstrap, 1,000 resamples, stratified by class, resampling subjects.
- Within-cohort CV comparisons: Nadeau–Bengio corrected resampled t-test.
- Multiplicity: Holm within each hypothesis family.
- Effect sizes reported with every p-value.
- Seeds fixed (2026 + replicate index); software versions recorded (`results/sessionInfo_*.txt`, `uv.lock`).

## 9. Exploratory (not confirmatory) analyses

Sensitivity excluding the two low-depth cohorts (GuptaA_2019, HanniganGD_2017; 6–9 M reads, ~45 species/sample); prevalence thresholds 5% and 20%; half-minimum pseudo-count; full-covariance GMM and latent size 8; random-forest learner; per-cohort feature standardisation as alternative batch handling; ANCOM-BC2 cluster signatures compared with the Bacteroides/Prevotella/Ruminococcus enterotype drivers and the Bact2 type; IBD NielsenHB_2014 within-cohort diagnosis.

## 10. Disclosure of prior data access and development

Before registration the authors have:
- built the dataset (§3), computed descriptive statistics and PERMANOVA, and detected/removed near-duplicates;
- run configuration A (CLR classifiers, LASSO and random forest) under both evaluation protocols. LOCO median AUC: LASSO 0.740, random forest 0.766 (global standardisation);
- developed and tuned the pipeline **on simulated data only** (SparseDOSSA2 built-in HMP stool template): simulation design, prediction-strength initialisations, and the AE/GMM configuration (`docs/e0_development_notes.md`);
- tested E1 and E2 end to end on simulated multi-cohort data (10 pseudo-cohorts with batch effects, 2 planted clusters, a disease label; `R/05_simulate_pipeline_test.R`, `scripts/test_pipeline_e1_e2.py`). This led to three revisions from version 1.0: H2(ii) uses transfer prediction strength instead of within-cohort prediction strength; configurations C and D use CLR features plus cluster information instead of the latent space; null sizes were set to 100 and seeds to 5 for computational feasibility. A positive control for H3 (disease signal present only in one cluster) gave a median ΔAUC(D − A) of +0.077 with improvement in 10/10 cohorts; a negative control (disease independent of clusters) gave ΔAUC(C − A) = 0.000;
- performed a literature check (`docs/literature_check.md`);
- (version 1.2) run the E0 pilot of the classical baselines on the same simulated data (§5; `docs/e0_development_notes.md` §6); computed MCC at threshold 0.5 from the saved configuration-A predictions (LOCO median MCC: LASSO 0.357, random forest 0.370, global standardisation); reviewed all thresholds in §5 and §7 and kept them unchanged, adding a simulation-based reference for the NMI threshold (§7, H2(iii)).

**No clustering, dimensionality reduction or autoencoder training has been run on the real study data.** The configuration-A results do not inform any decision rule except that A is the reference for H3.

## 11. Deviations

Any deviation from this plan will be listed with its reason in the paper's supplementary material and in a time-stamped OSF update.

## Key references

Arumugam 2011 *Nature* 473:174; Koren 2013 *PLoS Comput Biol* 9:e1002863; Knights 2014 *Cell Host Microbe* 16:433; Costea 2018 *Nat Microbiol* 3:8; Frioux 2023 *Cell Host Microbe* 31:1111; Ma 2022 *Genome Biol* 23:208 (MMUPHin); Qiao & Ma 2026 medRxiv doi:10.64898/2026.03.17.26348604; Meawad 2025 *Microbiome* doi:10.1186/s40168-025-02240-5; Guven Gulhan 2024 *Mol Omics* 20:397; Holmes 2012 *PLoS ONE* 7:e30126; Tibshirani & Walther 2005 *JCGS* 14:511; Liu 2008 *JASA* 103:1281; Ma 2021 *PLoS Comput Biol* 17:e1008913; Wirbel 2019 *Nat Med* 25:679; Thomas 2019 *Nat Med* 25:667.
