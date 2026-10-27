# Exploratory analyses (plan §9) — robustness of H1 and what the AE k = 2 split is

Run 27–28 Oct 2026, after E0, E1 and E2 were complete and their results seen. Everything here is **exploratory**. None of it changes a registered decision, and it is reported as such in the paper.

Selection: of the §9 items, five were run because each answers an objection a reader would raise to the E1 null result or to the interpretation of the AE partition:

| # | Analysis | Objection it answers | Script |
|---|---|---|---|
| 1 | Full-covariance GMM on the E1 latents | "Diagonal GMM cannot fit correlated clusters" | `scripts/12_exploratory_h1.py` |
| 2 | Latent size 8 (AE-8, PCA-8) | "16 dimensions dilute the structure" | same |
| 3 | CRC without the low-depth cohorts (GuptaA_2019, HanniganGD_2017) | "Shallow cohorts add noise" | same |
| 4 | Per-cohort standardisation of CLR features instead of MMUPHin | "Batch handling hides or creates structure" | same, then `scripts/13_exploratory_loco.py` |
| 5 | ANCOM-BC2 on the AE k = 2 split vs enterotype drivers | "The AE split is just the enterotypes" | `R/10_ancombc2_enterotype.R` |

Not run, and why:
- Other prevalence thresholds and half-minimum zero replacement: the E0 gate and E1 show no structure that a preprocessing detail could plausibly turn into k\* ≥ 2 for PCA.
- Random forest for E2: already run as the registered secondary learner (`docs/e2_results.md`).
- NielsenHB_2014 as an additional IBD cohort: no new question beyond IBD-patients.

Settings are the registered ones unless stated: k = 1..8, prediction strength (PS) with 50 splits and threshold 0.8, Gaussian null with 100 datasets × 20 splits, 10 GMM inits, 5 AE seeds (2026–2030), PCA with seed 2026. The per-unit H1 rule (k\* ≥ 2 and PS > null q95) and the majority-of-seeds aggregation are as in E1 (`docs/deviations.md` B1).

Outputs:
- `results/tables/exploratory_h1_units.csv`, `results/tables/exploratory_h1_summary.csv` (analyses 1–4, 114 units, 1.5 h)
- `results/tables/exploratory_loco_cohort_std.csv` (LOCO for analysis 4)
- `results/tables/ancombc2_crc_all.csv`, `results/tables/ancombc2_ibd_patients.csv`, `results/tables/ancombc2_enterotype_drivers.csv` (analysis 5)

## 1. Robustness of H1 (analyses 1–4)

H1 by majority of AE seeds; for PCA one unit. "Both" = the rule holds in both the unadjusted and the MMUPHin version, as registered; cohort\_std replaces MMUPHin and has only one version.

| Variant | CRC-all AE | CRC-all PCA | CRC-patients AE | CRC-patients PCA | IBD-patients AE | IBD-patients PCA |
|---|---|---|---|---|---|---|
| E1 (registered) | 1/5, 1/5 | k\*=1, 1 | 1/5, 0/5 | 1, 1 | 0/5, 0/5 | 1, 1 |
| Full-covariance GMM | 1/5, 0/5 | 1, 1 | 0/5, 0/5 | 1, 1 | 0/5, 0/5 | 1, 1 |
| Latent size 8 | 1/5, 0/5 | 1, 1 | 0/5, 0/5 | 1, 1 | 0/5, 0/5 | **2 (H1 met)**, 1 |
| Without low-depth cohorts | 1/5, 1/5 | 1, 1 | 0/5, 0/5 | 1, 1 | — | — |
| Per-cohort standardisation | **3/5** (one version) | 1 | 0/5 | 1 | 0/5 | 1 |

Cells: AE = seeds meeting H1 (unadjusted, MMUPHin); PCA = k\* (unadjusted, MMUPHin).

How to read it:
- **No variant supports H1 under the registered rule.** The H1 null result does not depend on the covariance model, the latent size, or the low-depth cohorts.
- **Full-covariance GMM.** The null q95 drops to 0.55–0.58 (a full-covariance GMM on a single Gaussian gives unstable splits), but the observed PS also stays below 0.8: k\* = 1 in 29 of 30 AE units and all PCA units.
- **PCA-8, IBD-patients, unadjusted.** k\* = 2 with PS 0.85 vs null q95 0.72 (p = 0.01), split 159 / 481. It does not hold after MMUPHin (k\* = 1, PS 0.80 vs 0.72), so it fails the both-versions requirement. It agrees with E1, where PCA-16 on IBD-patients had more structure than the null at k = 2 (PS 0.70 vs 0.63) without reaching 0.8: IBD-patients has weak, batch-sensitive structure at k = 2.
- **Per-cohort standardisation, CRC-all, AE.** All 5 seeds give k\* = 2, and 3 of 5 beat the null (PS 0.84–0.86 vs q95 0.81–0.84, p = 0.01–0.02); the other 2 do not (p = 0.57, 0.38). The margins are small, and AE failed the E0 gate (false-positive rate above 10% on structureless data), so a 3/5 majority is within what the AE produces without structure. PCA on the same features gives k\* = 1. Standardisation removes cohort means, so cluster–cohort NMI is ≈ 0.002 by construction. LOCO does not replicate it (§2).
- **Cluster–cohort NMI** (median over units): full\_cov 0.05, latent8 0.05, no\_lowdepth 0.04, cohort\_std 0.003; all below the registered 0.10.

## 2. LOCO replication of the per-cohort-standardised CRC-all split

Run 28 Oct 2026, 00:09–00:13 (`scripts/13_exploratory_loco.py`). The method is E1's LOCO with the cohort\_std representation, at k = 2:
- For each held-out cohort, the prevalence filter, CLR and AE are fitted on the source cohorts.
- Each cohort is standardised with its own mean and SD.
- The transferred labels are compared with a de novo GMM on the held-out cohort.

| AE seed | H1 unit | Median LOCO ARI | Null q95 | Transfer PS | Cluster–cohort NMI | ARI with E1 split | H2 unit |
|---|---|---|---|---|---|---|---|
| 2026 | no | 0.21 | 0.69 | 0.56 | 0.001 | 0.45 | no |
| 2027 | no | 0.48 | 0.66 | 0.57 | 0.001 | — (E1 k = 1) | no |
| 2028 | yes | 0.32 | 0.59 | 0.54 | 0.002 | 0.47 | no |
| 2029 | yes | 0.44 | 0.56 | 0.60 | 0.002 | 0.48 | no |
| 2030 | yes | 0.52 | 0.60 | 0.57 | 0.002 | 0.46 | no |

- **The split does not replicate.**
  - LOCO ARI is below the Gaussian-null q95 in all 5 seeds.
  - Transfer PS is 0.54–0.60, far below 0.8.
  - 0 of 5 seeds meet H2, as in E1 (`docs/e1_results.md` §2).
- **It is largely the same CRC-associated axis as in E1.**
  - Its ARI with the E1 partition is 0.45–0.48.
  - Within cohorts it is associated with CRC: CMH p < 10⁻⁸ in every seed, pooled OR ≈ 2.0–2.2.
- **Conclusion.** Removing cohort means makes the AE's k = 2 split slightly more stable within the data, but not reproducible across cohorts. The 3/5 H1 majority is best read as AE over-detection (E0) on a continuous disease-associated gradient.

## 3. What the AE k = 2 split is (analysis 5, ANCOM-BC2)

Model per genus: `genus ~ cluster + disease (CRC-all) | cluster (IBD-patients) + (1 | cohort)`. Inputs:
- genus pseudo-counts (relative abundance × 10⁴), prevalence ≥ 10% (CRC-all 107, IBD-patients 97 genera);
- partition = E1 AE-16, seed 2026, unadjusted, k = 2;
- Holm-adjusted q < 0.05.

The cluster is coded 1 = higher mean Bacteroides CLR (sign convention only). In CRC-all this is the control-enriched half (712 samples).

Enterotype drivers (Arumugam 2011) and Faecalibacterium (low in Bact2, Vieira-Silva 2020), log fold change cluster 1 vs 0:

| Genus | CRC-all LFC (SE) | q | IBD-patients LFC (SE) | q |
|---|---|---|---|---|
| Bacteroides | 0.33 (0.15) | 1 | 0.19 (0.23) | 1 |
| Prevotella | 1.60 (0.27) | 3 × 10⁻⁷ | 2.50 (0.44) | 4 × 10⁻⁶ |
| Ruminococcus | 0.50 (0.19) | 0.60 | 0.33 (0.28) | 1 |
| Faecalibacterium | 1.20 (0.16) | 3 × 10⁻¹² | 0.93 (0.24) | 0.010 |

Agreement with PAM–JSD k = 2 (the classical enterotype procedure, E1): ARI −0.003 (CRC-all) and 0.07 (IBD-patients).

Significant genera (CRC-all 17, IBD-patients 7):
- Higher in cluster 1: Prevotella, [Eubacterium], Faecalibacterium, Roseburia, Lachnospira, Eubacterium, Alistipes. In IBD-patients, Prevotella, Faecalibacterium, Coprococcus.
- Higher in cluster 0: Erysipelatoclostridium, Enterocloster, Eggerthella, Parvimonas, Flavonifractor, [Clostridium], Streptococcus, Actinomyces, Ruthenibacterium, Blautia. In IBD-patients, Enterocloster (LFC −2.18), Flavonifractor, Eggerthella, [Clostridium].

Interpretation:
- **The AE split is not the enterotype split.** Bacteroides and Ruminococcus do not differ, and the partition is unrelated to PAM–JSD.
- **It follows a gradient from butyrate producers to dysbiosis-associated taxa.** One side has SCFA producers (Faecalibacterium, Roseburia, Lachnospira, Eubacterium) and Prevotella. The other side has taxa repeatedly reported as enriched in CRC (Parvimonas, Streptococcus, Eggerthella) or in IBD and after antibiotics (Enterocloster, Flavonifractor, Erysipelatoclostridium). This resembles the Bact2 profile, but in our data it is the two ends of a continuum: PCA finds k\* = 1, and the AE k = 2 split does not replicate across cohorts (E1 §2).
- This is why the split is enriched for CRC (E1 CMH test) and why using it as a feature adds nothing to the species-level classifier (E2): it is a coarse projection of the same gradient the classifier already uses.

## 4. Summary for the paper

- The absence of reproducible clusters (H1, H2) holds under:
  - a full-covariance GMM;
  - a smaller latent space;
  - removing the shallow cohorts;
  - a different batch treatment.
- The only H1-positive results are:
  - one PCA-8 unit in IBD-patients that does not survive batch adjustment;
  - a marginal 3/5 AE majority after per-cohort standardisation in CRC-all, from a method that failed the E0 gate. It fails LOCO replication in all 5 seeds (§2).
- The AE k = 2 partition is a dichotomised dysbiosis gradient (SCFA producers vs dysbiosis-associated taxa), not the Bacteroides/Prevotella enterotypes.
