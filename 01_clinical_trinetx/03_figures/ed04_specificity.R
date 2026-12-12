# Extended Data Fig. 4: Organ specificity across four cancers (glioma, bladder,
# colorectal, melanoma) for dutasteride and finasteride vs untreated BPH.
suppressPackageStartupMessages({ library(here); library(dplyr) })
source(here::here("01_clinical_trinetx", "03_figures", "helpers", "clinical_utils.R"))
source(here::here("01_clinical_trinetx", "03_figures", "helpers", "save_panel.R"))

analysis_ids <- c("dut_vs_untreated", "fin_vs_untreated")
COMPARISON_LABELS <- c(dut_vs_untreated = "Dutasteride", fin_vs_untreated = "Finasteride")
OUTCOME_LABELS <- c(`1` = "Glioma (TMZ)",            `2` = "Bladder (C67)",
                    `3` = "Colorectal (C18\u2013C20)", `4` = "Melanoma (C43)")
PAL   <- DRUG_PAL[c("Dutasteride", "Finasteride")]

psm_src <- load_platform_psm()
need <- expand.grid(analysis = analysis_ids, outcome_num = 1:4)
miss <- need[!paste(need$analysis, need$outcome_num) %in% paste(psm_src$analysis, psm_src$outcome_num), ]
if (nrow(miss)) stop("PSM aggregate rows missing: ", paste(miss$analysis, miss$outcome_num, sep = "/", collapse = ", "))

df <- psm_src %>%
  filter(analysis %in% analysis_ids, outcome_num %in% 1:4) %>%
  transmute(comparison = factor(COMPARISON_LABELS[analysis], levels = COMPARISON_LABELS),
            outcome    = factor(OUTCOME_LABELS[as.character(outcome_num)], levels = unname(OUTCOME_LABELS)),
            est = hr, lo = hr_lo, hi = hr_hi)

# Order outcomes by dutasteride effect (largest at top).
df$outcome <- factor(df$outcome,
  levels = df %>% filter(comparison == COMPARISON_LABELS[["dut_vs_untreated"]]) %>%
             arrange(abs(log(est))) %>% pull(outcome) %>% as.character())

p <- grouped_forest_plot(df,
                         color_col  = "comparison",
                         palette    = PAL,
                         axis_ticks = c(0.1, 0.3, 1, 3),
                         base_size  = 12)
save_panel(tnx_out_dir("extended_data"), "ED04_specificity", p, w = FIG_WIDTH_NARROW_IN, h = 4.0)

gl <- df %>% filter(outcome == "Glioma (TMZ)")
cat(sprintf("ED04_specificity written (Glioma TMZ: Dut=%.2f, Fin=%.2f)\n",
            gl$est[gl$comparison == "Dutasteride"],
            gl$est[gl$comparison == "Finasteride"]))
