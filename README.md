# 5α-Reductase Inhibition and Risk of Glioma in Males

Analysis code, disclosure-screened aggregate datasets, figures, and Source Data accompanying ***5α-Reductase Inhibition and Risk of Glioma in Males***.

## Repository Structure

```text
01_clinical_trinetx/        TriNetX Research-USA platform cohorts and patient-level target-trial emulation
  01_platform/              Platform export parser and E-value sensitivity bounds (ST23)
  02_patient_level_tte/     DuckDB ingest, cohort construction, PSM/Cox, ITT and per-protocol IPCW
  03_figures/               Figure 1, Extended Data Figs. 1-5, and Supplementary Fig. 1 scripts
  data_aggregates/          Disclosure-screened aggregate outputs (counts 1-9 suppressed)

02_clinical_cosmos/         Independent external validation in Epic Cosmos (Fig. 1b, ST22)
  01_concepts/              Cohort concept dictionary and schema specification
  02_analysis/              1:20 PSM/Cox modules (01-08), per-protocol IPCW (09), and runner (run_cosmos_analysis.R)
  03_table/                 Supplementary Table 22 builder (build_st22_cosmos.py)
  data_aggregates/          Disclosure-screened Cosmos aggregates (counts 1-10 masked)

03_tissue_plausibility/     Human tissue, single-cell, spatial, epigenomic, and proteomic analyses
  01_isoform_and_chromatin/ SRD5A1 expression and promoter accessibility vs SRD5A2 silencing
  02_cellular_and_clonal/   Malignant-cell localization, clonal CNV persistence, depth-matched snRNA profile
  03_spatial_colocalization/ Proliferative and tumor-core spatial niche enrichment (Lin, TSKGA, GBM-Space)
  04_survival_and_icb/      Multi-cohort survival meta-analysis (ST17) and exploratory ICB cohort (ST18)
  05_figures/               Figure 2, Extended Data Figs. 6-10, and Supplementary Figs. 2-4 scripts
  data_aggregates/          Committed public tissue, spatial, survival, and proteomics summary tables

04_genetics_mr/             SRD5A1 drug-target Mendelian randomization and coloc.abf colocalization (ST24)
05_displays/                Final figures (Fig. 1-2, ED01-ED10, SuppFig1-4), Source Data CSVs, and Supplementary Tables
data/                       Public dataset accession table (LOCATIONS.tsv) and data-access notes
env/                        R and Python environment specifications
```

## Manuscript-to-Code Index

| Manuscript Display / Analysis | Scripts | Key Aggregates / Outputs |
| :--- | :--- | :--- |
| **Figure 1a-c** (Dutasteride vs finasteride KM, external validation forest, composite) | `01_clinical_trinetx/01_platform/parse_platform_exports.py`, `01_clinical_trinetx/03_figures/{fig1b_validation_forest.py,fig1c_km.R,assemble_figure1.py}` | `01_clinical_trinetx/data_aggregates/{platform_psm.csv,platform_cox.csv}`, `05_displays/figures/Figure1.pdf` |
| **Extended Data Figs. 1-5 & Supp. Fig. 1** (CONSORT, PSA-anchored Cox, 5-ARI PSM, negative controls, TRT, Love plots) | `01_clinical_trinetx/03_figures/{ed01_consort.R,ed02_psa_cox.R,ed03_psm_forest.R,ed04_specificity.R,ed05_testosterone_and_sf1_love.R}` | `01_clinical_trinetx/data_aggregates/{platform_flow.csv,platform_psm.csv,platform_cox.csv}`, `05_displays/figures/{ED01..ED05,SuppFig1}*.pdf` |
| **ST1-ST10, ST19-ST21** (TriNetX platform and patient-level target-trial emulation, ITT, PP-IPCW, negative controls, balance) | `01_clinical_trinetx/02_patient_level_tte/{01_ingest.py,02_concepts.py,03_marts.py,04_cohorts.R,05_outcome.R,06_psm_cox.R,07_sensitivities.R,08_target_trial_per_protocol.R,09_target_trial_balance.R}` | `01_clinical_trinetx/data_aggregates/target_trial/{psm_1to1,...,negative_control_cancers}.csv` |
| **ST23** (E-value sensitivity bounds) | `01_clinical_trinetx/01_platform/evalues.py` | `05_displays/tables/ST23_evalues.csv` |
| **Figure 1b & ST22** (Epic Cosmos external validation: 1:20 PSM, per-protocol IPCW, cohort flow, balance) | `02_clinical_cosmos/01_concepts/cohort_concept_spec.csv`, `02_clinical_cosmos/02_analysis/{01_bph_age_window.R..09_per_protocol_ipcw.R,run_cosmos_analysis.R}`, `02_clinical_cosmos/03_table/build_st22_cosmos.py` | `02_clinical_cosmos/data_aggregates/cosmos_*.csv`, `05_displays/tables/ST22_cosmos/` |
| **Fig. 2a, ED06 & ST11-ST12** (Normal brain baseline isoforms, GTEx v10, Oh SVZ-GBM ladder & snRNA, chromatin silencing) | `03_tissue_plausibility/01_isoform_and_chromatin/{01_walchli_baseline/01_unsorted_celltype.R,02_gtex_normal_brain/01_regional_expression.R,03_oh2026_svz_ladder/01_precursor_ladder.R,03_oh2026_svz_ladder/02_paired_limma.R,04_oh2026_snrna/01_load_and_detection.R,07_terekhanova_snatac/01_locus_accessibility.R,08_pai_snatac/01_malignant_promoter_accessibility.R,10_stepniak_histone/01_promoter_histone_marks.R}`, `03_tissue_plausibility/05_figures/{fig2/a_baseline_walchli.R,ed/ed06_gtex_chromatin.R}` | `05_displays/figures/{Figure2.pdf,ED06_gtex_chromatin.pdf}`, `05_displays/tables/ST12_oh_svz_ladder.csv` |
| **ED07 & Supp. Fig. 2** (TCGA bulk ATAC, CPTAC-GBM proteomics, Kim steroidogenic pathway) | `03_tissue_plausibility/01_isoform_and_chromatin/{05_kim2025_pathway/01_steroidogenic_pathway.R,06_cptac_proteomics/01_protein_detection.R,06_cptac_proteomics/02_mrna_protein.R,09_tcga_bulk_atac/01_promoter_contrast.R}`, `03_tissue_plausibility/05_figures/{ed/ed07_atac_cptac.R,supplementary/supp_fig2_steroid_pathway.R}` | `05_displays/figures/{ED07_atac_cptac.pdf,SuppFig2_steroid_pathway.pdf}` |
| **Fig. 2b-c, ED08, Supp. Fig. 3, ST13 & ST16** (Malignant localization, clonal CNV persistence, GBM-Space depth-matched snRNA profile) | `03_tissue_plausibility/02_cellular_and_clonal/{01_tcga_bulk/01_tcga_expression.R,02_scrna_atlases/01_gbmap_panel_extract.py,02_scrna_atlases/02_lin_scrna_extract.py,02_scrna_atlases/03_walchli_umap.R,03_jackson_and_wu/01_jackson_myeloid_vs_malignant.R,03_jackson_and_wu/02_wu_rna_compartment.R,03_jackson_and_wu/03_wu_atac_accessibility.R,04_clonal_cnv/01_extract.R..05_summary.R,05_gbmspace_multiome/01_snrna_extract.py,05_gbmspace_multiome/02_snrna_detection.py,05_gbmspace_multiome/03_metacell_accessibility.py,05_gbmspace_multiome/04_srd5a1_malignant_profile.py}`, `03_tissue_plausibility/05_figures/{fig2/b_in_gbm_raincloud.R,fig2/c_umap_singlecell.R,ed/ed08_scrna_replication.R,supplementary/supp_fig3_clonal.R}` | `05_displays/figures/{ED08_scrna_replication.pdf,SuppFig3_clonal.pdf}`, `05_displays/tables/ST13_clonal_srd5a1.csv` |
| **Fig. 2d, ED09 & ST14-ST15** (Spatial proliferative and niche enrichment across Lin, TSKGA, and GBM-Space Visium) | `03_tissue_plausibility/03_spatial_colocalization/{01_lin_and_tskga_visium/01_extract_spotwise.R,01_lin_and_tskga_visium/02_lin_spatial_analysis.R,01_lin_and_tskga_visium/03_tskga_spatial_analysis.R,02_gbmspace_visium/01_per_section_scores.R,02_gbmspace_visium/02_assemble_section_rho.R,02_gbmspace_visium/03_spatial_hierarchy.R}`, `03_tissue_plausibility/05_figures/{fig2/d_spatial_grid.R,composites/assemble_figure2.py,ed/ed09_spatial_caterpillar.R}` | `05_displays/figures/{Figure2.pdf,ED09_spatial_caterpillar.pdf}`, `05_displays/source_data/ed09_*_source_data.csv` |
| **Fig. 2e, ED10, Supp. Fig. 4 & ST17-ST18** (Multi-cohort survival meta-analysis, sex interaction, exploratory ICB cohort) | `03_tissue_plausibility/04_survival_and_icb/{01_survival_meta/01_meta_cox.R,01_survival_meta/02_collect_st17.R,01_survival_meta/03_sex_interaction.R,01_survival_meta/run_st17_strata.sh,02_gbm_icb_ghannam/01_icb_survival.R}`, `03_tissue_plausibility/05_figures/{fig2/e_survival.R,ed/ed10_survival_specificity.R,supplementary/supp_fig4_icb_survival.R}` | `05_displays/figures/{ED10_survival_specificity.pdf,SuppFig4_icb_survival.pdf}`, `05_displays/tables/ST18_icb_srd5a1_survival.csv` |
| **ST24** (Cortical `SRD5A1` drug-target MR, LD-aware IVW, `coloc.abf`, and `SRD5A2` instrument eligibility) | `04_genetics_mr/{01_harmonize.R,02_wald.R,03_coloc.R,04_ld_ivw.R,05_build_st24_mr.R,run_mr.sh}` | `05_displays/tables/ST24_mendelian_randomization.csv` |

## System Requirements

- **Operating systems tested:** macOS 15 (Apple Silicon, arm64) and Linux (x86_64).
- **Software versions tested:** R >= 4.4 (tested on R 4.6.1), Python 3.11–3.12 (conda environment in [`env/conda-env.yml`](env/conda-env.yml)).
- **Hardware:** Standard desktop or laptop computer (8+ GB RAM; no GPU or non-standard hardware is required for local aggregate reproduction). Full raw-data single-cell, spatial, and TriNetX DuckDB pipelines recommend 16–32 GB RAM.

## Installation

1. Create the Python environment: `conda env create -f env/conda-env.yml && conda activate 5ari-glioma` (optional DuckDB ingest dependency: `pip install -r env/requirements-tnx.txt`).
2. Install required CRAN and Bioconductor R packages: `Rscript env/install_packages.R`.
3. **Typical installation time:** 5–15 minutes on a standard desktop computer with broadband internet (longer if compiling R packages from source).

## Demo and Expected Output (Quick Start)

No external downloads or restricted volumes are required to run the full aggregate-reproducible pipeline (`make all`):

```bash
make tables     # regenerate ST22, ST23, and ST24 (live Wald + coloc + ST24) from committed aggregates
make recompute  # recompute aggregate-backed tissue plausibility (03_tissue_plausibility/) summaries (clonal CNV, GBM-Space hierarchy, sex interaction)
make figures    # regenerate aggregate-backed clinical and tissue figures
make composite  # assemble composite Figure 1 (requires rsvg-convert, pdftocairo, pdftotext, magick)
make all        # run tables, recompute, and figures
```

- **Expected run time:** ~20–30 seconds for `make all` on a standard laptop/desktop computer.
- **Expected output:** `make tables` writes `05_displays/tables/ST22_cosmos/ST22_{A_estimates,B_flow,C_balance}.csv`, `05_displays/tables/ST23_evalues.csv`, and `05_displays/tables/ST24_mendelian_randomization.csv`; `make recompute` and `make figures` write regenerated summaries and PDF/PNG/SVG figures into `01_clinical_trinetx/outputs/`, `03_tissue_plausibility/outputs/`, and `04_genetics_mr/outputs/` (leaving committed reference displays under `05_displays/figures/` untouched).

See [`REPRODUCE.md`](REPRODUCE.md) for full software setup and execution instructions across local aggregate reproduction, public multi-omic/genetic datasets, and restricted EHR environments.

## Data Privacy and Availability

- **No patient-level clinical data** are included in this repository. TriNetX and Epic Cosmos analyses execute inside their respective licensed institutional environments; only disclosure-screened aggregate tables are included here.
- **Public multi-omic and genetic datasets** (GTEx v10, TCGA-GBM/LGG, CGGA, GLASS, REMBRANDT, DepMap, GBmap, Wälchli, Lin, TSKGA, GBM-Space, Oh, Kim, Jackson, Wu, CPTAC-GBM, Terekhanova, Pai, Stępniak, Ghannam ICB, MetaBrain, GTEx v8 eQTL, MVP, FinnGen R13, 1000 Genomes EUR) are cataloged with accessions in [`data/LOCATIONS.tsv`](data/LOCATIONS.tsv).

## Citation

If you use this code or aggregate tables, please cite the accompanying manuscript (*5α-Reductase Inhibition and Risk of Glioma in Males*) and this repository (`https://github.com/Jonah-Keller/5ari-glioma-males`).

## License

MIT License (see [`LICENSE`](LICENSE)).
