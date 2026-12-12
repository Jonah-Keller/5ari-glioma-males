# Figure 2b: SRD5A1, SRD5A2, and AR expression raincloud panels across five
# glioblastoma datasets (TCGA-GBM bulk, DepMap glioma lines, GBmap malignant
# donor means, Walchli GBM unsorted, and Ghannam pre-ICB bulk).
suppressPackageStartupMessages({
  library(here); library(dplyr); library(tidyr); library(readr)
  library(ggplot2); library(patchwork)
})
source(here::here("03_tissue_plausibility", "helpers", "fig2_style.R"))

OUT_FIG <- Sys.getenv("FIG2_PANEL_OUT", here::here("03_tissue_plausibility", "outputs", "fig2b"))
dir.create(OUT_FIG, recursive = TRUE, showWarnings = FALSE)

GENES <- c("SRD5A1","SRD5A2","AR")
GENE_PALETTE <- GENE_PALETTE_NM[GENES]

# TCGA-GBM per-patient log2(TPM + 1).
lt <- readRDS(here::here("03_tissue_plausibility", "outputs", "tcga", "tcga_long_log2tpm.rds"))
roster <- here::here("data", "bulk_rnaseq", "tcga", "tcga-gbm_clinical.rds")
TCGA_GBM_PATIENTS <- if (file.exists(roster)) readRDS(roster)$submitter_id else unique(lt$patient[lt$project == "TCGA-GBM"])
lt <- lt %>%
  filter(gene %in% GENES, patient %in% TCGA_GBM_PATIENTS) %>%
  group_by(patient, gene) %>% summarise(value = mean(log2_tpm), .groups="drop") %>%
  mutate(layer = "TCGA-GBM bulk", gene = factor(gene, levels = GENES))

# DepMap per-glioma-line log2(TPM + 1).
dm_long <- readRDS(here::here("03_tissue_plausibility", "outputs", "depmap", "depmap_long_expr.rds")) %>%
  filter(gene %in% GENES,
         OncotreeLineage == "Brain Cancer",
         OncotreePrimaryDisease == "glioma") %>%
  transmute(patient = ModelID, gene, value = log2_tpm, layer = "DepMap glioma lines")
dm_long$gene <- factor(dm_long$gene, levels = GENES)

# GBmap per-donor malignant mean expression.
gb_donor <- read_csv(here::here("03_tissue_plausibility", "outputs", "cellxgene_donor", "per_donor_by_sex.csv"),
                     show_col_types=FALSE) %>%
  filter(subset == "malignant") %>%
  select(donor_id, SRD5A1 = SRD5A1_mean, SRD5A2 = SRD5A2_mean, AR = AR_mean) %>%
  pivot_longer(-donor_id, names_to="gene", values_to="value") %>%
  mutate(layer = "GBmap malignant",
         gene = factor(gene, levels = GENES))

# Walchli unsorted GBM per-cell-type mean expression.
wl_gbm <- read_csv(here::here("03_tissue_plausibility", "data_aggregates", "walchli", "walchli_unsorted_summary.csv"),
                   show_col_types=FALSE) %>%
  filter(condition == "GBM", gene %in% GENES) %>%
  mutate(cell_type = recode(cell_type, `T-cells` = "T cells")) %>%
  group_by(cell_type, gene) %>%
  summarise(value = weighted.mean(mean_expr, n_cells, na.rm=TRUE),
            .groups = "drop") %>%
  mutate(layer = "Wälchli GBM",
         gene = factor(gene, levels = GENES),
         patient = cell_type) %>%
  select(patient, gene, value, layer)

build_panel <- function(d, title, y_label) {
  ggplot(d, aes(gene, value, fill = gene)) +
    geom_violin(width = 0.9, trim = TRUE, scale = "width",
                alpha = 0.45, linewidth = 0.3, color = "grey25") +
    geom_boxplot(width = 0.10, outlier.shape = NA,
                 fill = "white", color = "black", linewidth = 0.3) +
    geom_point(position = position_jitter(width = 0.10, height = 0, seed = 42),
               alpha = 0.35, size = 0.35, color = "grey40", stroke = 0) +
    scale_fill_manual(values = GENE_PALETTE, guide = "none") +
    labs(title = title, x = NULL, y = y_label) +
    theme_fig2_nm(base_size = 7) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5,
                                    size = 7.5, family = "Arial"),
          # 45-degree gene ticks so neighboring labels cannot touch;
          # 1.5 mm extra bottom margin keeps rotated descenders on the canvas.
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          plot.margin = margin(t = 1, r = 1.5, b = 1.5, l = 1, unit = "mm"))
}

# Ghannam ICB-GBM pre-ICB bulk log2(TPM + 1).
gh_path <- here::here("03_tissue_plausibility", "data_aggregates", "gbm_icb_ghannam", "bulk_gene_tpm_long.csv")
gh <- NULL
if (file.exists(gh_path)) {
  gh <- read_csv(gh_path, show_col_types = FALSE) %>%
    filter(gene %in% GENES) %>%
    group_by(patient, gene) %>% summarise(value = mean(log2tpm), .groups = "drop") %>%
    mutate(layer = "Ghannam ICB-GBM", gene = factor(gene, levels = GENES)) %>%
    select(patient, gene, value, layer)
}

p_tcga <- build_panel(lt,       "TCGA-GBM",          "log2(TPM + 1)")
p_dm   <- build_panel(dm_long,  "DepMap Glioma",     "log2(TPM + 1)")
p_gb   <- build_panel(gb_donor, "GBmap Malignant",   "mean log-norm")
p_wl   <- build_panel(wl_gbm,   "Wälchli GBM",       "mean log-norm")

panels <- list(p_tcga, p_dm, p_gb, p_wl)
if (!is.null(gh))
  panels <- c(panels, list(build_panel(gh, "Ghannam ICB-GBM", "log2(TPM + 1)")))
assembled <- patchwork::wrap_plots(panels, ncol = length(panels))

fig2_save(assembled, "fig2b_in_gbm_raincloud", OUT_FIG,
          width_mm = as.numeric(Sys.getenv("FIG2B_W_MM", NM_DC_W_MM)),
          height_mm = as.numeric(Sys.getenv("FIG2B_H_MM", 80)))

# Summary statistics table.
hd <- bind_rows(
  lt %>% group_by(layer, gene) %>%
    summarise(n=n(), pct_above1=round(100*mean(value > 1),1),
              median=round(median(value),3), mean=round(mean(value),3), .groups="drop"),
  dm_long %>% group_by(layer, gene) %>%
    summarise(n=n(), pct_above1=round(100*mean(value > 1),1),
              median=round(median(value),3), mean=round(mean(value),3), .groups="drop"),
  gb_donor %>% group_by(layer, gene) %>%
    summarise(n=n(), pct_above1=NA_real_,
              median=round(median(value),4), mean=round(mean(value),4), .groups="drop"),
  wl_gbm %>% group_by(layer, gene) %>%
    summarise(n=n(), pct_above1=NA_real_,
              median=round(median(value),4), mean=round(mean(value),4), .groups="drop"))
if (!is.null(gh)) hd <- bind_rows(hd,
  gh %>% group_by(layer, gene) %>%
    summarise(n = n(), pct_above1 = round(100*mean(value > 1),1),
              median = round(median(value),3), mean = round(mean(value),3), .groups="drop"))
write_csv(hd, file.path(OUT_FIG, "fig2b_headline_numbers.csv"))
cat(sprintf("[done] b_in_gbm_raincloud.R -> %s\n", OUT_FIG))
