# Literature check before registration (07 Oct 2026)

Web search by a research sub-agent; items marked **[UNVERIFIED]** must be read in full before citing.

## Closest prior work

| Paper | What they did / found | Overlap |
|---|---|---|
| Ma et al. 2022, *Genome Biol* 23:208 — MMUPHin. doi:10.1186/s13059-022-02753-4 | Meta-analysis of 10 IBD cohorts with batch correction and discrete-structure discovery: no evidence of discrete clusters within cohorts, not reproducible across studies; two continuous dysbiosis gradients instead. | Substantial (H1/H2, IBD) — our IBD analysis is effectively a replication in a deep latent space |
| Qiao & Ma 2026, medRxiv — VAE-based deep enterotyping and Parkinson's disease. doi:10.64898/2026.03.17.26348604 **[UNVERIFIED: full text not read]** | VAE latent + k-means on 1,957 16S samples (6 PD cohorts) + 725 shotgun; claims a "clearer and more reproducible" 3-cluster solution than PAM/DMM, linked to diagnosis. | Substantial — closest design; different disease and data type |
| Meawad et al. 2025, *Microbiome* — functional archetypes. doi:10.1186/s40168-025-02240-5 **[UNVERIFIED: volume/article no.]** | Deep autoencoder + archetypal analysis on 9,838 healthy shotgun metagenomes; 3 functional archetypes that confound disease signals. | Substantial (H1), partial (H3) |
| Frioux et al. 2023, *Cell Host Microbe* 31(7):1111–1125.e6 — enterosignatures | NMF into 5 genus-level enterosignatures; individuals are mixtures. | Substantial for framing H1 |
| Guven Gulhan et al. 2024, *Mol Omics* 20(6):397–416. doi:10.1039/d4mo00016a | Enterotype-stratified meta-analysis of 1,579 shotgun samples (healthy/adenoma/CRC); per-enterotype random forests and markers; no deep latent space, no LOCO. | Substantial for H3 |
| Costea et al. 2018, *Nat Microbiol* 3:8–16 (+ publisher correction doi:10.1038/s41564-018-0114-x) | Enterotype landscape; standard classifier. | Partial |
| Koren et al. 2013, *PLoS Comput Biol* 9:e1002863 | Enterotype detection depends on method, distance, depth, data type; prediction strength. | Partial (H2) |
| Knights et al. 2014, *Cell Host Microbe* 16:433–437 | Gradients rather than discrete types. | Partial (H1) |
| Liao, Shang & Sun 2023, *Bioinformatics* 39(12):btad747 — GDmicro | GCN + domain adaptation, leave-one-study-out CRC/IBD. | Partial (H3) |
| Armstrong et al. 2021, *mSystems* 6:e00691-21 | UMAP vs PCoA; embedding artefacts. | Partial (caution for visualisation) |

No pre-registered computational microbiome study was found (absence of evidence only).

## Novelty

The **combination** is novel: deep latent space + formal no-cluster null (k = 1 admissible) + simulation calibration + LOCO replication with/without MMUPHin + diagnostic value + pre-registration.

Safe claims: first pre-registered, simulation-calibrated test of discrete vs continuous structure in a deep latent space of shotgun gut metagenomes; first test of cross-cohort replication of autoencoder-derived clusters with and without batch correction in CRC and IBD; first test of whether deep-latent cluster posteriors / cluster-stratified experts improve cross-cohort CRC AUC.

**Not** safe: first autoencoder/VAE enterotyping (Qiao & Ma 2026; Meawad 2025); first cross-cohort reproducibility test of enterotypes (Koren 2013, Costea 2018, MMUPHin 2022); first test of discrete IBD subtypes (MMUPHin); first community-type-stratified CRC classifier (Guven Gulhan 2024).


## ThomasAM_2019_c / YachidaS_2019 overlap

Independently documented: a 2025 *Cell* paper (188(15); doi:10.1016/j.cell.2025.04.014 — **[UNVERIFIED: author list and exact sentence]**) removed 80 ThomasAM_2019_c samples overlapping YachidaS_2019; curatedMetagenomicDataCuration issue #90 also flags these samples. Consistent with our own detection (78/80, r > 0.999).

## Additional must-cite

Qiao & Ma 2026; Meawad 2025; Guven Gulhan 2024; Arumugam 2011 (*Nature* 473:174–180); Wirbel 2019 and Thomas 2019 (*Nat Med*); Pasolli 2017 (*Nat Methods*); Wirbel 2021 (SIAMCAT, *Genome Biol*); *Nat Med* 2024 on CRC microbiome confounders, doi:10.1038/s41591-024-02963-2 **[UNVERIFIED: authors]**.
