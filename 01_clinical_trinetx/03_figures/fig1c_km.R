# Figure 1c: Cumulative incidence of temozolomide-treated glioma for
# dutasteride vs untreated BPH (top) and dutasteride vs finasteride (bottom).
suppressPackageStartupMessages({ library(here); library(dplyr); library(patchwork) })
source(here::here("01_clinical_trinetx", "03_figures", "helpers", "clinical_utils.R"))
source(here::here("01_clinical_trinetx", "03_figures", "helpers", "save_panel.R"))

km    <- load_platform_km()
brain <- load_platform_psm() %>% filter(outcome_num == 1)
stopifnot(all(c("dut_vs_untreated", "dut_vs_fin") %in% names(km)),
          all(c("dut_vs_untreated", "dut_vs_fin") %in% brain$analysis))

kmA   <- km_curve(     km, "dut_vs_untreated", "Dutasteride", "Untreated BPH")
kmB   <- km_curve(     km, "dut_vs_fin",       "Dutasteride", "Finasteride")
riskA <- km_risk_table(km, "dut_vs_untreated", "Dutasteride", "Untreated BPH")
riskB <- km_risk_table(km, "dut_vs_fin",       "Dutasteride", "Finasteride")

fig <- (kmA / riskA / kmB / riskB) +
  plot_layout(heights = c(5, 1.2, 5, 1.2))

save_panel(tnx_out_dir("figure1"), "fig1c_km", fig, w = FIG_WIDTH_IN, h = 9.5)

r_untreated <- brain[brain$analysis == "dut_vs_untreated", ]
r_fin       <- brain[brain$analysis == "dut_vs_fin", ]
cat(sprintf("fig1c_km written (dut_vs_untreated HR %.2f [%.2f-%.2f]; dut_vs_fin HR %.2f [%.2f-%.2f])\n",
            r_untreated$hr, r_untreated$hr_lo, r_untreated$hr_hi, r_fin$hr, r_fin$hr_lo, r_fin$hr_hi))
