# Supplementary Fig. 1 (two-panel covariate-balance Love plots) and
# Extended Data Fig. 5 (systemic testosterone replacement therapy forest plot).
suppressPackageStartupMessages({ library(here); library(ggplot2); library(dplyr); library(patchwork) })
source(here::here("01_clinical_trinetx", "03_figures", "helpers", "clinical_utils.R"))
source(here::here("01_clinical_trinetx", "03_figures", "helpers", "save_panel.R"))

AMBER <- "#B8860B"  # Love plot reference line at SMD = 0.10
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

bl  <- load_platform_baseline()
psm <- load_platform_psm()
cox <- load_platform_cox()
stopifnot(all(c("dut_vs_untreated", "dut_vs_fin") %in% names(bl)))

# Supplementary Fig. 1: covariate balance before and after matching
clean_covar_label <- function(x) {
  x <- gsub("25-30", "25\u201330", x, fixed = TRUE)
  x <- gsub("kg/m2", "kg/m\u00b2", x, fixed = TRUE)
  x <- gsub("Alcohol related disorders", "Alcohol-related disorders", x, fixed = TRUE)
  x <- ifelse(x == "tamsulosin", "Tamsulosin",
       ifelse(x == "prazosin", "Prazosin",
       ifelse(x == "testosterone", "Testosterone", x)))
  x
}

love_panel <- function(analysis_id, title, tag_lab) {
  rows <- bl[[analysis_id]]$rows
  df <- do.call(rbind, lapply(rows, function(r) data.frame(
    char   = clean_covar_label(r$char %||% ""),
    before = abs(as.numeric(r$smd_before %||% NA)),
    after  = abs(as.numeric(r$smd_after  %||% NA)))))
  df <- df[!is.na(df$before), ]
  df <- df[order(df$before), ]
  df$char <- factor(df$char, levels = df$char)
  pts <- rbind(
    data.frame(char = df$char, smd = df$before, stage = "Before matching"),
    data.frame(char = df$char, smd = df$after,  stage = "After matching")
  )
  pts$stage <- factor(pts$stage, levels = c("Before matching", "After matching"))
  ggplot(df) +
    geom_vline(xintercept = 0.1, linetype = "22", color = AMBER, linewidth = 0.45) +
    geom_segment(aes(y = char, yend = char, x = after, xend = before),
                 color = "grey80", linewidth = 0.35) +
    geom_point(data = pts, aes(x = smd, y = char, fill = stage, color = stage),
               shape = 21, size = 2.0, stroke = 0.55) +
    scale_fill_manual(values = c("Before matching" = "white", "After matching" = FOREST_BLUE), name = NULL) +
    scale_color_manual(values = c("Before matching" = "grey35", "After matching" = FOREST_BLUE), name = NULL) +
    scale_x_continuous(limits = c(0, max(0.48, max(df$before, na.rm = TRUE) * 1.05)),
                       expand = expansion(mult = c(0.02, 0.02))) +
    labs(title = title, tag = tag_lab, x = "|Standardized mean difference|", y = NULL) +
    theme_clinical(base_size = 10.5) +
    theme(plot.title       = element_text(face = "bold", size = 11.0, hjust = 0),
          plot.tag         = element_text(face = "bold", size = 13.0, family = CLINICAL_FONT_FAMILY),
          axis.text.y      = element_text(size = 9.2, colour = "black", lineheight = 1.05),
          axis.text.x      = element_text(size = 9.5, colour = "black"),
          axis.title.x     = element_text(size = 10.0, colour = "black", margin = margin(t = 4)),
          axis.line        = element_line(linewidth = 0.45, colour = "black"),
          axis.ticks       = element_line(linewidth = 0.45, colour = "black"),
          axis.ticks.length = unit(3.0, "pt"),
          legend.position  = "top",
          legend.text      = element_text(size = 10.0, colour = "black"),
          plot.margin      = margin(5, 8, 6, 4))
}

sf1 <- (love_panel("dut_vs_untreated", "Dutasteride vs untreated BPH", "a") /
        love_panel("dut_vs_fin", "Dutasteride vs finasteride", "b")) +
       plot_layout(ncol = 1, guides = "collect") &
       theme(legend.position = "top")
save_panel(tnx_out_dir("supplementary"), "SuppFig1_love_plots", sf1, w = FIG_WIDTH_IN, h = 8.6)

# Extended Data Fig. 5: systemic testosterone replacement therapy forest plot
spec <- tibble::tribble(
  ~analysis_id,                 ~label,                          ~section,
  "trt_vs_no_trt",              "TRT vs No TRT (no hypo)",       "Propensity-score matched (Z12.5)",
  "hypogonad_trt_vs_untreated", "Hypo + TRT vs Untreated Hypo",  "Propensity-score matched (Z12.5)")

stopifnot(all(spec$analysis_id %in% psm$analysis[psm$outcome_num == 1]))
cox_trt <- cox[cox$model %in% c("bph_cox_glioma", "psa_cox_glioma") & tolower(cox$covariate) == "testosterone", ]
stopifnot(nrow(cox_trt) == 2L)
df_cox_trt <- tibble::tibble(
  section = "Mutually adjusted Cox",
  label   = ifelse(cox_trt$model == "bph_cox_glioma", "TRT (BPH-anchored Cox)", "TRT (PSA-anchored Cox)"),
  est     = cox_trt$hr,
  lo      = cox_trt$lo,
  hi      = cox_trt$hi
)

df_ed5 <- spec %>%
  inner_join(psm %>% filter(outcome_num == 1) %>% select(analysis, hr, hr_lo, hr_hi),
             by = c("analysis_id" = "analysis")) %>%
  transmute(section, label, est = hr, lo = hr_lo, hi = hr_hi) %>%
  bind_rows(df_cox_trt)
stopifnot(nrow(df_ed5) == 4L)

ed5 <- forest_table_plot(df_ed5, axis_ticks = c(0.5, 0.75, 1, 1.5, 2),
                         var_header = "Comparison", base_size = 11, widths = c(1.25, 1))
save_panel(tnx_out_dir("extended_data"), "ED05_testosterone", ed5, w = FIG_WIDTH_IN, h = 4.1)

cat("SuppFig1_love_plots + ED05_testosterone written (SF1, ED5)\n")
