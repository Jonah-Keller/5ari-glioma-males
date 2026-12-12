# Extended Data Fig. 10 (Supplementary Table 17): per-cohort survival
# meta-analysis forests (row a) and quartile Kaplan-Meier curves (row b).
# Output: 03_tissue_plausibility/outputs/ed10_survival_specificity/ED10_survival_specificity.{pdf,png,svg}
suppressPackageStartupMessages({
  library(here); library(dplyr); library(readr); library(ggplot2); library(patchwork)
})
source(here::here("03_tissue_plausibility", "helpers", "fig2_style.R"))
source(here::here("03_tissue_plausibility", "helpers", "forest_panel.R"))
source(here::here("03_tissue_plausibility", "helpers", "km_panel.R"))

ST17_DIR <- here::here("03_tissue_plausibility", "data_aggregates", "assembled_tissue")
OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "ed10_survival_specificity"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

km_data <- load_km_quartiles()
summ <- km_data$summary

center_title <- theme(plot.title = element_text(hjust = 0.5))

# Row a: per-cohort survival forests.
pool <- read_csv(file.path(ST17_DIR, "ST17_pooled.csv"), show_col_types = FALSE)
fits <- read_csv(file.path(ST17_DIR, "ST17_cohort_diagnostics.csv"), show_col_types = FALSE)

forest_cell <- function(stratum, predictor) {
  z <- pool %>% filter(stratum == !!stratum, sex == "male",
                       predictor == !!predictor)
  dco <- fits %>% filter(stratum == !!stratum, sex == "male",
                         predictor == !!predictor)
  stopifnot(nrow(z) == 1L, nrow(dco) == z$k, sum(dco$n) == z$n, sum(dco$events) == z$events)
  bind_rows(dco %>% transmute(stratum, predictor, cohort, n, events, HR, lo, hi, p, covars),
            tibble(stratum = stratum, predictor = predictor, cohort = "META (REML+HKSJ)",
                   n = z$n, events = z$events, HR = z$HR, lo = z$lo, hi = z$hi, p = z$p,
                   covars = sprintf("REML+HKSJ, k = %d, I2 = %s, tau2 = %s", z$k, z$I2, z$tau2)))
}
cells <- list(list("HGG_IDH_WT", "AR",     "i. HGG \u00d7 IDH-WT \u00d7 Male\nAR"),
              list("GBM",        "SRD5A1", "ii. Grade IV \u00d7 Male\nSRD5A1"),
              list("GBM",        "AR",     "iii. Grade IV \u00d7 Male\nAR"))
fsrc <- list()
COHORT_DISPLAY <- c(`META (REML+HKSJ)` = "Pooled", GLASS = "GLASS", CGGA_microarray = "CGGA array",
                    CGGA_325 = "CGGA 325", CGGA_693 = "CGGA 693", TCGA = "TCGA", REMBRANDT = "REMBRANDT")
forests <- lapply(cells, function(cl) {
  fdf <- forest_cell(cl[[1]], cl[[2]])
  fsrc[[length(fsrc) + 1L]] <<- fdf
  k <- sum(!grepl("^META", fdf$cohort))
  forest_panel(fdf, GENE_PALETTE_NM[[cl[[2]]]], show_pooled = k >= 3,
               xlab = sprintf("HR per 1 SD of %s (log scale)", cl[[2]])) +
    labs(title = cl[[3]]) + center_title +
    scale_x_log10(breaks = c(0.5, 0.75, 1, 1.25, 1.5, 2),
                  labels = c("0.50", "", "1.00", "", "1.50", "2.00"),
                  limits = c(min(0.5, min(fdf$lo)), max(2, max(fdf$hi)))) +
    theme(axis.text = element_text(size = 7), axis.title.x = element_text(size = 7)) +
    scale_y_discrete(labels = function(x) unname(COHORT_DISPLAY[x]))
})
row_a <- wrap_plots(forests, ncol = 3)

# Row b: quartile Kaplan-Meier panels.
ph <- summ %>% filter(stratum == "HGG", gene == "AR")
stopifnot(ph$ph_p < 0.05)
km_specs <- list(list("GBM", "AR",     "i. Grade IV \u00d7 all\nAR"),
                 list("HGG", "SRD5A1", "ii. Grades III\u2013IV \u00d7 all\nSRD5A1"),
                 list("HGG", "AR",     "iii. Grades III\u2013IV \u00d7 all\nAR"))
kms <- lapply(km_specs, function(s) {
  k <- km_panel(s[[1]], s[[2]], km_data$dir, summ, title_extra = " ")
  k$plot + labs(title = s[[3]], x = "Months", y = "OS probability") + center_title +
    theme(plot.subtitle = element_text(hjust = 0.5, size = 6.5),
          legend.position = "bottom", legend.direction = "horizontal",
          legend.box = "horizontal", legend.text = element_text(size = 5.5),
          legend.title = element_text(size = 6), legend.key.size = unit(3, "mm"),
          legend.margin = margin(t = 1, b = 0)) +
    guides(color = guide_legend(nrow = 1, byrow = TRUE),
           fill = guide_legend(nrow = 1, byrow = TRUE))
})
row_b <- wrap_plots(kms, ncol = 3)

fig <- (row_a / row_b) + plot_layout(heights = c(75, 70))
fig2_save(fig, "ED10_survival_specificity", OUT, NM_DC_W_MM, 145)

write_csv(bind_rows(fsrc), file.path(OUT, "ed10_row_a_forests_source_data.csv"))
cat("[done] ED10_survival_specificity ->", OUT, "\n")
