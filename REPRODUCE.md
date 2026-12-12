# Reproducibility Guide

## Software Environments

- **Python:** Create the conda environment with `conda env create -f env/conda-env.yml && conda activate 5ari-glioma`. The DuckDB dependency for the TriNetX patient-level pipeline is pinned in `env/requirements-tnx.txt`.
- **R (>= 4.4):** Install required CRAN and Bioconductor packages into your default user R library with `Rscript env/install_packages.R` (or into an isolated project library via `PROJECT_R_LIB=R_libs Rscript env/install_packages.R`). The optional Lin Visium spotwise extraction script additionally requires the GitHub R package `cytosignal`.
- **External CLI tools:** `plink2` (on `PATH`, or override via `PLINK2`) and `tabix` for full MR harmonization and LD matrix generation; `rsvg-convert`, `pdftocairo`, `pdftotext`, and `magick` (ImageMagick) for composite figure assembly.

## Local Reproduction from Committed Aggregates

No external downloads or restricted volumes are required to regenerate standalone supplementary tables, aggregate-backed tissue plausibility (03_tissue_plausibility/) summaries, and aggregate-backed figures:

```bash
make tables     # regenerates ST22, ST23, and ST24 (via 04_genetics_mr/run_mr.sh)
make recompute  # recomputes aggregate-backed tissue plausibility (03_tissue_plausibility/) summaries (clonal CNV, GBM-Space hierarchy, sex interaction)
make figures    # regenerates aggregate-backed clinical and tissue figures
make composite  # assembles composite Figure 1 (01_clinical_trinetx/03_figures/assemble_figure1.py)
make all        # runs tables, recompute, and figures
```

All final figures (`05_displays/figures/`), journal Source Data files (`05_displays/source_data/`), and canonical Supplementary Tables (`05_displays/tables/ST22_cosmos/`, `05_displays/tables/ST23_evalues.csv`, `05_displays/tables/ST24_mendelian_randomization.csv`, alongside tissue plausibility (03_tissue_plausibility/) tables) are committed directly in this repository. Under `make tables`, `bash 04_genetics_mr/run_mr.sh` recomputes `02_wald.R` and `03_coloc.R` directly from the committed `04_genetics_mr/data_aggregates/mr/harmonized_*.tsv` tables and formats `05_displays/tables/ST24_mendelian_randomization.csv` via `05_build_st24_mr.R`.

## Full Reproduction on Public Multi-Omic and Genetic Datasets

1. Download the public datasets cataloged in [`data/LOCATIONS.tsv`](data/LOCATIONS.tsv) (GEO, ArrayExpress, Zenodo, GDC/CPTAC, Synapse, GTEx v10/v8, MetaBrain, FinnGen R13, MVP GW-PheWAS, and 1000 Genomes EUR) into the repository-local `data/` subdirectories (`data/reference/`, `data/bulk_rnaseq/`, `data/scrna_seq/`, `data/spatial/`, and `data/interim/`; per-dataset override environment variables are documented at the top of each script, and `$MR_REF_DIR` overrides `data/reference/` for Mendelian randomization).
2. Run the cohort analysis modules in `03_tissue_plausibility/` (`01_isoform_and_chromatin/`, `02_cellular_and_clonal/`, `03_spatial_colocalization/`, `04_survival_and_icb/`) followed by the figure scripts in `03_tissue_plausibility/05_figures/`.
3. Run the complete Mendelian randomization pipeline (`01_harmonize.R` through `05_build_st24_mr.R`) via `bash 04_genetics_mr/run_mr.sh`.

## Restricted Electronic Health Record Environments

- **TriNetX (`01_clinical_trinetx/`):** Platform queries run within the TriNetX Research-USA network and are parsed with `01_clinical_trinetx/01_platform/parse_platform_exports.py` (supplying raw Export All folders via `$TNX_EXPORT_DIR`). The patient-level target-trial emulation pipeline (`01_clinical_trinetx/02_patient_level_tte/run_tte.sh`) runs on the licensed patient-level TriNetX extract (`$TNX_VOLUME` and `$TNX_ZIP_FILE`) under institutional DUA. Exported aggregates follow the TriNetX small-cell suppression rule (`1-9` suppressed).
- **Epic Cosmos (`02_clinical_cosmos/`):** Cohort definitions (`01_concepts/cohort_concept_spec.csv`) and analytical modules (`02_analysis/01_bph_age_window.R` through `09_per_protocol_ipcw.R`, orchestrated by `02_analysis/run_cosmos_analysis.R`) execute inside the locked Epic Cosmos research environment. Exported aggregates follow the Epic Cosmos small-cell masking rule (`1-10` masked), and `02_clinical_cosmos/03_table/build_st22_cosmos.py` reproduces `05_displays/tables/ST22_cosmos/` directly from `02_clinical_cosmos/data_aggregates/cosmos_*.csv`.
