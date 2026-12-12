# Figure 2e: primary survival meta-analysis forest (i) and grade-IV SRD5A1
# quartile Kaplan-Meier curve (ii) from ST17 and survival_km_quartiles tables.
# Output: 03_tissue_plausibility/outputs/fig2e_survival/
suppressPackageStartupMessages({
  library(here); library(dplyr); library(readr); library(ggplot2); library(patchwork)
})
source(here::here("03_tissue_plausibility", "helpers", "fig2_style.R"))
source(here::here("03_tissue_plausibility", "helpers", "forest_panel.R"))
source(here::here("03_tissue_plausibility", "helpers", "km_panel.R"))

ST17_DIR <- here::here("03_tissue_plausibility", "data_aggregates", "assembled_tissue")
OUT <- Sys.getenv("FIG2_PANEL_OUT", Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "fig2e_survival")))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

km_data <- load_km_quartiles()

# Forest panel: ST17 primary survival meta-analysis, 2e(i).
pool <- read_csv(file.path(ST17_DIR, "ST17_pooled.csv"), show_col_types = FALSE)
fits <- read_csv(file.path(ST17_DIR, "ST17_cohort_diagnostics.csv"), show_col_types = FALSE)
z <- pool %>% filter(stratum == "HGG_IDH_WT", sex == "male", predictor == "SRD5A1")
dco <- fits %>% filter(stratum == "HGG_IDH_WT", sex == "male",
                       predictor == "SRD5A1")
stopifnot(nrow(z) == 1L, nrow(dco) == 5L, sum(dco$n) == 369L, sum(dco$events) == 320L)

COLOR <- GENE_PALETTE_NM[["SRD5A1"]]
fdf <- bind_rows(dco %>% select(cohort, n, events, HR, lo, hi, p),
                 tibble(cohort = "META (REML+HKSJ)", n = z$n, events = z$events,
                        HR = z$HR, lo = z$lo, hi = z$hi, p = z$p)) %>%
  filter(is.finite(HR))
ORDER <- c("META (REML+HKSJ)", "GLASS", "CGGA_microarray", "CGGA_325", "CGGA_693", "TCGA")
stopifnot(setequal(fdf$cohort, ORDER),
          identical(intersect(FOREST_COHORT_ORDER, fdf$cohort), ORDER))

COHORT_DISPLAY <- c(`META (REML+HKSJ)` = "Pooled", GLASS = "GLASS", CGGA_microarray = "CGGA array",
                    CGGA_325 = "CGGA 325", CGGA_693 = "CGGA 693", TCGA = "TCGA")
p_forest <- forest_panel(fdf, COLOR, xlab = "HR per 1 SD of SRD5A1") +
  scale_y_discrete(labels = function(x) unname(COHORT_DISPLAY[x])) +
  labs(title = "HGG \u00d7 IDH-WT \u00d7 Male")

# Quartile Kaplan-Meier panel: 2e(ii).
k_main <- km_panel("GBM", "SRD5A1", km_data$dir, km_data$summary)
stopifnot(k_main$stats$n == 422L, k_main$stats$events == 360L)

# Composite 2e (183 x 85 mm, i/ii tags; embedded by assemble_figure2.py).
tag <- theme(plot.tag = element_text(size = as.numeric(Sys.getenv("FIG2_SUBTAG_PT", NM_TAG_SIZE)),
                                     face = "bold", family = NM_FONT))
f_i  <- p_forest    + labs(tag = "i")  + tag
k_ii <- k_main$plot + labs(tag = "ii") + tag
composite <- (f_i | plot_spacer() | k_ii | plot_spacer()) +
  plot_layout(widths = c(1.05, 0.08, 0.78, 0.09))
fig2_save(composite, "fig2e_composite", OUT, NM_DC_W_MM, as.numeric(Sys.getenv("FIG2E_H_MM", 85)))

write_csv(fdf %>% mutate(cohort = as.character(cohort)) %>% arrange(match(cohort, ORDER)) %>%
            select(cohort, n, events, HR, lo, hi, p),
          file.path(OUT, "source_forest_HGG_IDH_WT_male_SRD5A1.csv"))

cat("[done] fig2e_survival ->", OUT, "\n")
