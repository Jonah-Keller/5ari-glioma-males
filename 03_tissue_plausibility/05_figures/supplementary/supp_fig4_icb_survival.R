# Supplementary Fig. 4: exploratory ICB-treated GBM cohort (Ghannam et al.),
# multivariable Cox-adjusted SRD5A1 Q1 vs Q4 survival from ICB initiation
# using aggregates exported by 04_survival_and_icb/02_gbm_icb_ghannam/01_icb_survival.R.
suppressPackageStartupMessages({
  library(ggplot2); library(readr); library(here)
})
source(here("03_tissue_plausibility", "helpers", "fig2_style.R"))
source(here("03_tissue_plausibility", "helpers", "km_panel.R"))

TAB <- here("03_tissue_plausibility", "data_aggregates", "gbm_icb_ghannam")
OUT <- Sys.getenv("OUT_DIR", here("03_tissue_plausibility", "outputs", "supp_fig4_icb_survival"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

adj <- as.data.frame(read_csv(file.path(TAB, "icb_adjusted_curves.csv"), show_col_types = FALSE))
cox <- read_csv(file.path(TAB, "icb_multivariable_cox.csv"), show_col_types = FALSE)

srd5a1_row <- cox[cox$term == "SRD5A1_sd", ]
pal <- km_palette("SRD5A1", c("Q1", "Q4"))
XL <- c(0, 36); BRK <- 6
fmt_p <- function(p) if (p < 0.001) "P < 0.001" else sprintf("P = %.3f", p)

draw_icb_curve <- function(curve, title) {
  curve$strata <- factor(curve$strata, levels = c("Q1", "Q4"))
  g <- km_panel_draw(curve, pal = pal, legend_title = "SRD5A1 quartile", legend_labs = c("Q1", "Q4"),
                     xlab = "Months from ICB initiation", ylab = "Overall survival probability",
                     xlim = XL, break_time_by = BRK, conf_int = FALSE)
  g + labs(title = title) + theme(plot.title = element_text(size = 7.5, hjust = 0.5, lineheight = 1.15))
}
p_adj <- draw_icb_curve(adj, sprintf("ICB-treated GBM (multivariable-adjusted)\nHR per SD %.2f (%.2f\u2013%.2f), %s; n = %d, %d deaths",
                                     srd5a1_row$HR, srd5a1_row$lo, srd5a1_row$hi, fmt_p(srd5a1_row$p),
                                     srd5a1_row$n, srd5a1_row$nevent))

fig2_save(p_adj, "SuppFig4_icb_survival", OUT, width_mm = 94, height_mm = 85)
cat(sprintf("[done] supp_fig4_icb_survival.R -> %s\n", OUT))
