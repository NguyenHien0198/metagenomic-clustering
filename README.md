# mgclust — are deep-learning gut microbiome clusters reproducible and diagnostically useful?

Code, analysis plan and result tables for the pre-registered study *"Are deep-learning gut microbiome clusters reproducible and diagnostically useful? A pre-registered multi-cohort test"* (Nguyen HTT, Pahamak P, Nguyen HT).

- **Pre-registration (OSF):** https://osf.io/vr5bp. The registered analysis plan is `docs/analysis_plan.md` at tag `prereg-v1.2.1`.
- **Deviations from the plan:** `docs/deviations.md`.
- **Data:** public shotgun metagenomes from curatedMetagenomicData 3.20 (MetaPhlAn 3). Raw data are not stored here; `R/01_build_dataset.R` downloads and rebuilds them.

## Layout

```
R/            data download (curatedMetagenomicData), PERMANOVA, simulation (SparseDOSSA2), PAM–JSD/DMM,
              MMUPHin, MaAsLin2, ANCOM-BC2
src/mgclust/  Python library: data loading, preprocessing (CLR pipeline), autoencoder, clustering,
              prediction strength, replication, diagnostic models
scripts/      analysis steps (numbered in run order) and shell drivers (run_*.sh)
docs/         analysis plan, deviations, results notes
results/      tables (results/tables), figures, per-sample predictions, sessionInfo
```

## Installation (tested on Windows 11; R 4.6.1, Bioconductor 3.23, Python 3.12)

```bash
Rscript R/00_install_packages.R      # curatedMetagenomicData, MMUPHin, ANCOMBC, DirichletMultinomial, vegan
Rscript -e "BiocManager::install('Maaslin2')"
Rscript R/00b_install_sparsedossa2.R # SparseDOSSA2 from GitHub (removed from Bioconductor 3.23)
uv sync --python 3.12                # Python dependencies pinned in uv.lock
```

Set `RSCRIPT` if Rscript is not at `C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe`.

## Reproducing the analyses

| Step | Command | What it does |
|---|---|---|
| Data | `Rscript R/01_build_dataset.R` | sample selection, de-duplication, selection flow |
| Description | `uv run python scripts/02_describe.py`; `Rscript R/02_permanova.R` | cohort summaries; PERMANOVA |
| Baseline | `uv run python scripts/03_baseline_classification.py` | species-level diagnostic baseline |
| E0 calibration | `bash scripts/run_e0_registered.sh` | SparseDOSSA2 simulations (R/07, R/03) and calibration of all methods |
| E1 existence and replication | `bash scripts/run_e1.sh`; `uv run python scripts/08_e1_summary.py`; `scripts/09_gap_statistic.py` | AE-16/PCA-16 + GMM, PAM–JSD, DMM, k-means; prediction strength vs Gaussian null; LOCO |
| E2 diagnosis | `bash scripts/run_e2.sh` | configurations A–D, LOCO and within-cohort |
| Visualisation | `uv run python scripts/10_visualise.py` | UMAP maps |
| MaAsLin2 / ANCOM-BC2 | `scripts/11_maaslin2_input.py`; `R/09_maaslin2_interaction.R`; `R/10_ancombc2_enterotype.R` | exploratory differential abundance |
| Exploratory robustness | `bash scripts/run_exploratory.sh`; `bash scripts/run_exploratory_loco.sh` | variants listed in `docs/deviations.md` §E |
| Paper outputs | `scripts/14_paper_figures.py`; `scripts/15_additional_files.py`; `scripts/16_table1.py` | figures, additional files, Table 1 (written to `paper/`) |

Seeds are fixed (2026 plus the replicate index). Shell drivers keep checkpoints and can be re-run to resume. Software versions are recorded in `uv.lock` and `results/sessionInfo_*.txt`.

Scripts named `test_*`, `debug_*` and `explore_*` were used during development on simulated data or metadata only.

## Licence

MIT (see `LICENSE`). Please cite the paper and the Zenodo archive, https://doi.org/10.5281/zenodo.24673997 (`CITATION.cff`).
