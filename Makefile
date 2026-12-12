# Analysis reproduction Makefile
PYTHON ?= python3
RSCRIPT ?= Rscript

.PHONY: help tables recompute figures composite all

help:
	@echo "Targets:"
	@echo "  make tables     Regenerate standalone Supplementary Tables from committed aggregates:"
	@echo "                    - ST22: 05_displays/tables/ST22_cosmos/"
	@echo "                    - ST23: 05_displays/tables/ST23_evalues.csv"
	@echo "                    - ST24: 05_displays/tables/ST24_mendelian_randomization.csv"
	@echo "                            (via 04_genetics_mr/run_mr.sh: Wald, coloc, ST24)"
	@echo "  make recompute  Recompute aggregate-backed tissue plausibility (03_tissue_plausibility/) summaries (clonal CNV, GBM-Space hierarchy, sex interaction)"
	@echo "  make figures    Regenerate aggregate-backed clinical and tissue figures"
	@echo "  make composite  Assemble composite Figure 1 (requires rsvg-convert, pdftocairo, pdftotext, magick)"
	@echo "  make all        Run tables, recompute, and figures"

# Outputs:
#   ST23 -> 05_displays/tables/ST23_evalues.csv
#   ST22 -> 05_displays/tables/ST22_cosmos/
#   ST24 -> 05_displays/tables/ST24_mendelian_randomization.csv
tables:
	$(PYTHON) 01_clinical_trinetx/01_platform/evalues.py
	$(PYTHON) 02_clinical_cosmos/03_table/build_st22_cosmos.py
	RSCRIPT=$(RSCRIPT) bash 04_genetics_mr/run_mr.sh

recompute:
	$(RSCRIPT) 03_tissue_plausibility/02_cellular_and_clonal/04_clonal_cnv/05_summary.R
	$(RSCRIPT) 03_tissue_plausibility/03_spatial_colocalization/02_gbmspace_visium/03_spatial_hierarchy.R
	$(RSCRIPT) 03_tissue_plausibility/04_survival_and_icb/01_survival_meta/03_sex_interaction.R

figures:
	$(PYTHON) 01_clinical_trinetx/03_figures/fig1b_validation_forest.py
	$(RSCRIPT) 01_clinical_trinetx/03_figures/fig1c_km.R
	$(RSCRIPT) 01_clinical_trinetx/03_figures/ed01_consort.R
	$(RSCRIPT) 01_clinical_trinetx/03_figures/ed02_psa_cox.R
	$(RSCRIPT) 01_clinical_trinetx/03_figures/ed03_psm_forest.R
	$(RSCRIPT) 01_clinical_trinetx/03_figures/ed04_specificity.R
	$(RSCRIPT) 01_clinical_trinetx/03_figures/ed05_testosterone_and_sf1_love.R
	$(RSCRIPT) 03_tissue_plausibility/05_figures/fig2/a_baseline_walchli.R
	$(RSCRIPT) 03_tissue_plausibility/05_figures/fig2/e_survival.R
	$(RSCRIPT) 03_tissue_plausibility/05_figures/ed/ed07_atac_cptac.R
	$(RSCRIPT) 03_tissue_plausibility/05_figures/ed/ed08_scrna_replication.R
	$(RSCRIPT) 03_tissue_plausibility/05_figures/ed/ed09_spatial_caterpillar.R
	$(RSCRIPT) 03_tissue_plausibility/05_figures/ed/ed10_survival_specificity.R
	$(RSCRIPT) 03_tissue_plausibility/05_figures/supplementary/supp_fig2_steroid_pathway.R
	$(RSCRIPT) 03_tissue_plausibility/05_figures/supplementary/supp_fig4_icb_survival.R

composite:
	$(PYTHON) 01_clinical_trinetx/03_figures/fig1b_validation_forest.py
	$(RSCRIPT) 01_clinical_trinetx/03_figures/fig1c_km.R
	$(PYTHON) 01_clinical_trinetx/03_figures/assemble_figure1.py

all: tables recompute figures
