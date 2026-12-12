# 03_tissue_plausibility: Human Tissue Biological Plausibility

Analysis scripts, committed cohort- and donor-level aggregate tables, shared helpers, and figure producers supporting Figure 2, Extended Data Figs. 6–10, Supplementary Figs. 2–4, and Supplementary Tables 11–18.

## Directory Layout

- `01_isoform_and_chromatin/`: Normal-brain and glioblastoma `SRD5A1` expression, protein concordance, and promoter chromatin accessibility versus `SRD5A2` absence and epigenetic silencing:
  - `01_walchli_baseline/01_unsorted_celltype.R`: Broad cell-type expression in unsorted adult control and GBM scRNA-seq (Wälchli et al.).
  - `02_gtex_normal_brain/01_regional_expression.R`: GTEx v10 isoform expression across 13 normal brain regions plus prostate and liver controls (`data_aggregates/gtex_v10/isoform_by_tissue.csv`).
  - `03_oh2026_svz_ladder/`: Paired SVZ-to-GBM precursor ladder (`01_precursor_ladder.R`) and empirical-Bayes limma-trend model (`02_paired_limma.R`; GSE301596, Supplementary Table 12).
  - `04_oh2026_snrna/01_load_and_detection.R`: Per-library nuclear transcript detection across six tissue contexts (GSE301788, Extended Data Fig. 6b).
  - `05_kim2025_pathway/01_steroidogenic_pathway.R`: De novo versus terminal steroidogenic pathway detection in paired SVZ and tumor snRNA-seq (GSE217892, Supplementary Fig. 2).
  - `06_cptac_proteomics/`: CPTAC-GBM TMT proteomics detection (`01_protein_detection.R`) and mRNA-protein Spearman concordance (`02_mrna_protein.R`; Extended Data Fig. 7b–c, Supplementary Table 11E).
  - `07_terekhanova_snatac/01_locus_accessibility.R`: Malignant-nucleus promoter accessibility enrichment in HTAN/Terekhanova snATAC-seq (GSE240822, Extended Data Fig. 6c).
  - `08_pai_snatac/01_malignant_promoter_accessibility.R`: Malignant-nucleus Tn5 promoter insertion density in Pai et al. snATAC-seq (GSE286415, Extended Data Fig. 6c).
  - `09_tcga_bulk_atac/01_promoter_contrast.R`: Within-patient TCGA bulk ATAC-seq promoter contrasts (Extended Data Fig. 7a, Supplementary Table 11G).
  - `10_stepniak_histone/01_promoter_histone_marks.R`: Bulk glioma promoter ChIP-seq histone marks (`H3K27me3`, `H3K4me3`, `H3K27ac`; Extended Data Fig. 6d).
- `02_cellular_and_clonal/`: Malignant-cell localization, clonal CNV persistence across subclones, and depth-matched `SRD5A1+`/`AR+` malignant snRNA profiling:
  - `01_tcga_bulk/01_tcga_expression.R`: TCGA-GBM bulk `log2(TPM + 1)` expression.
  - `02_scrna_atlases/`: GBmap (`01_gbmap_panel_extract.py` -> `scrna_atlases/gbmap_by_state.csv`), Lin et al. scRNA-seq (`02_lin_scrna_extract.py`), and Wälchli GBM UMAP expression export (`03_walchli_umap.R`).
  - `03_jackson_and_wu/`: Jackson et al. donor-paired myeloid-vs-malignant contrast (`01_jackson_myeloid_vs_malignant.R`, Supplementary Table 11B) and Wu et al. Multiome RNA/ATAC (`02_wu_rna_compartment.R`, `03_wu_atac_accessibility.R`, Supplementary Table 11A, Extended Data Figs. 6c, 8d).
  - `04_clonal_cnv/`: inferCNV subclone partitioning and abundance-matched `SRD5A1` persistence testing (`01_extract.R` through `05_summary.R`, `helpers_clonal.R`; Supplementary Table 13, Supplementary Fig. 3).
  - `05_gbmspace_multiome/`: GBM-Space (E-MTAB-17183) streaming snRNA extraction (`01_snrna_extract.py`), compartment detection (`02_snrna_detection.py`), scDORI metacell chromatin accessibility (`03_metacell_accessibility.py`), and 1:1 UMI-depth-matched `SRD5A1+`/`AR+` malignant profiling (`04_srd5a1_malignant_profile.py`; Supplementary Tables 11F, 16).
- `03_spatial_colocalization/`: Spatial co-localization of the `SRD5A1×AR` composite with curated transcriptional modules (Supplementary Tables 14–15, Extended Data Fig. 9):
  - `01_lin_and_tskga_visium/`: Per-spot extraction (`01_extract_spotwise.R`), Lin et al. full-roster and 20-donor subset spatial correlations (`02_lin_spatial_analysis.R`), and TSKGA published-QC descriptive summaries (`03_tskga_spatial_analysis.R`).
  - `02_gbmspace_visium/`: Per-section scoring (`01_per_section_scores.R`), section correlation assembly (`02_assemble_section_rho.R`), and section-within-donor REML with donor CR2/Satterthwaite pooling (`03_spatial_hierarchy.R`).
- `04_survival_and_icb/`: Multi-cohort survival meta-analysis and ICB-treated glioblastoma analyses:
  - `01_survival_meta/`: Per-cohort covariate-adjusted Cox models (`01_meta_cox.R`), 20-stratum ST17 aggregation (`02_collect_st17.R`, `run_st17_strata.sh`), male-vs-female `SRD5A1` interaction (`03_sex_interaction.R`, Supplementary Table 17I), and shared cohort loaders (`loaders.R`).
  - `02_gbm_icb_ghannam/01_icb_survival.R`: Multivariable Cox model and adjusted Q1/Q4 survival curves in ICB-treated glioblastoma (Ghannam et al.; Supplementary Table 18, Supplementary Fig. 4).
- `05_figures/`: Producers for Figure 2 (`fig2/`, `composites/assemble_figure2.py`), Extended Data Figs. 6–10 (`ed/`, including `ed06_target_availability_panels.R`), and Supplementary Figs. 2–4 (`supplementary/`).
- `helpers/`: Shared R utilities (`fig2_style.R`, `palette.R`, `forest_panel.R`, `km_panel.R`, `hierarchy.R`, `module_scoring.R`, `survival_contract.R`).
- `data_aggregates/`: Committed cohort- and donor-level aggregate CSVs backing Supplementary Tables 11–18, Figure 2, Extended Data Figs. 6–10, and Supplementary Figs. 2–4.

## Pre-Computed and Staged External Inputs

Most aggregate tables under `data_aggregates/` are produced directly by the scripts listed above. The following files are upstream pre-tabulated or staged inputs rather than outputs regenerated by an in-repo extraction script:

- `03_tissue_plausibility/outputs/depmap/depmap_long_expr.rds`: Pre-formatted DepMap glioblastoma cell-line expression table read by `05_figures/fig2/b_in_gbm_raincloud.R`.
- `03_tissue_plausibility/outputs/cellxgene_donor/per_donor_by_sex.csv`: Pre-aggregated GBmap donor-by-sex expression summary read by `05_figures/fig2/b_in_gbm_raincloud.R`.
- `data/interim/cellxgene_donor/cellxgene_umap_subsample.csv` (overridable via `GBM_GBMAP_UMAP_CSV`): Staged GBmap UMAP subsample table read by `05_figures/fig2/c_umap_singlecell.R`.
- `data/spatial/lin2026/fig2d_obs_P131_B1.csv` (overridable via `FIG2D_OBS_CSV`): Staged spot-level niche annotations (`ER`, `rename_domain`) for Visium section `P131_B1`, read by `05_figures/fig2/d_spatial_grid.R`.
- `data/interim/tskga_spotwise.csv` (overridable via `TSKGA_SPOTWISE_CSV`): Pre-extracted TSKGA per-spot expression and pathway score table read by `03_spatial_colocalization/01_lin_and_tskga_visium/03_tskga_spatial_analysis.R`.
- `data_aggregates/kim2025/celltype_detection.csv`: Committed cell-type-level detection aggregate from Kim et al. 2025 (GSE217892), read by `05_figures/ed/ed08_scrna_replication.R` (paired SVZ/tumor steroidogenic pathway summaries in `steroidogenic_pathway.csv` are produced in-repo by `01_isoform_and_chromatin/05_kim2025_pathway/01_steroidogenic_pathway.R`).
- `data_aggregates/survival_km_quartiles/*`: Committed pooled quartile Kaplan-Meier curve tables, at-risk counts, summary statistics (`summary.csv`), and SHA-256 `manifest.json`, verified and read by `helpers/km_panel.R` for Figure 2e(ii) and Extended Data Fig. 10b.
