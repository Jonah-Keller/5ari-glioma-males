# Extended Data Fig. 2: PSA-anchored mutually adjusted Cox sensitivity model
# (TriNetX platform, model psa_cox_glioma, adding BPH as a covariate).
suppressPackageStartupMessages({ library(here); library(dplyr) })
source(here::here("01_clinical_trinetx", "03_figures", "helpers", "clinical_utils.R"))
source(here::here("01_clinical_trinetx", "03_figures", "helpers", "save_panel.R"))

cox <- load_platform_cox() %>%
  filter(model == "psa_cox_glioma")
stopifnot(nrow(cox) >= 14L)

df <- cox_covariate_spec() %>%
  inner_join(cox %>% rename(est = hr), by = "covariate") %>%
  select(section, label, est, lo, hi)
stopifnot(nrow(df) == 14L)

p <- forest_table_plot(df, axis_ticks = c(0.3, 0.5, 1, 2, 4),
                       var_header = "Covariate", base_size = 11.5, widths = c(1.3, 1))
save_panel(tnx_out_dir("extended_data"), "ED02_psa_cox", p, w = FIG_WIDTH_IN, h = 5.3)

dut <- df[df$label == "Dutasteride", ]
cat(sprintf("ED02_psa_cox written (ED 2; Dutasteride HR %.3f [%.3f-%.3f])\n",
            dut$est, dut$lo, dut$hi))
