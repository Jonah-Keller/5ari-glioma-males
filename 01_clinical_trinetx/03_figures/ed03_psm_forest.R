# Extended Data Fig. 3: Principal propensity-score matched 5-ARI contrasts
# within the BPH cohort for temozolomide-treated glioma.
suppressPackageStartupMessages({ library(here); library(dplyr) })
source(here::here("01_clinical_trinetx", "03_figures", "helpers", "clinical_utils.R"))
source(here::here("01_clinical_trinetx", "03_figures", "helpers", "save_panel.R"))

spec <- tibble::tribble(
  ~analysis_id,            ~label,             ~section,
  "dut_vs_untreated",      "vs Untreated BPH", "Dutasteride",
  "dut_vs_fin",            "vs Finasteride",   "Dutasteride",
  "fin_vs_untreated",      "vs Untreated BPH", "Finasteride",
  "any5ari_vs_untreated",  "vs Untreated BPH", "Any 5-ARI")

psm_src <- load_platform_psm()
stopifnot(all(spec$analysis_id %in% psm_src$analysis[psm_src$outcome_num == 1]))
df <- spec %>%
  inner_join(psm_src %>% filter(outcome_num == 1) %>%
               select(analysis, hr, hr_lo, hr_hi),
             by = c("analysis_id" = "analysis")) %>%
  transmute(section, label, est = hr, lo = hr_lo, hi = hr_hi)

p <- forest_table_plot(df, axis_ticks = c(0.25, 0.5, 1), var_header = "Comparison", base_size = 11)
save_panel(tnx_out_dir("extended_data"), "ED03_psm_forest", p, w = FIG_WIDTH_IN, h = 3.2)
cat(sprintf("ED03_psm_forest written (%d rows; dut_vs_untreated=%.2f, dut_vs_fin=%.2f, fin_vs_untreated=%.2f, any5ari_vs_untreated=%.2f)\n",
            nrow(df), df$est[1], df$est[2], df$est[3], df$est[4]))
