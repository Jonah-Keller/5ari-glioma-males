# Extended Data Fig. 1: CONSORT cohort-flow diagram built from TriNetX
# platform summary tables and the Epic Cosmos external validation flow table.
suppressPackageStartupMessages({
  library(here); library(ggplot2); library(grid)
})
source(here::here("01_clinical_trinetx", "03_figures", "helpers", "clinical_utils.R"))

run_df  <- utils::read.csv(tnx_agg_dir("platform_run.csv"), stringsAsFactors = FALSE)
flow_df <- utils::read.csv(tnx_agg_dir("platform_flow.csv"), stringsAsFactors = FALSE)
psm_df  <- load_platform_psm()
flow_n  <- function(step_name) {
  v <- flow_df$patients[flow_df$step == step_name]
  if (length(v) != 1L) stop("flow step missing or ambiguous: ", step_name)
  as.integer(v)
}

N_network     <- as.integer(run_df$network_males[1])
N_bph_preexcl <- flow_n("bph_preexcl")
N_main_BPH    <- flow_n("bph_base")
N_sens_PSA    <- flow_n("psa_base")
N_excluded    <- N_bph_preexcl - N_main_BPH
N_tnx_primary <- as.integer(psm_df$matched_n[psm_df$analysis == "dut_vs_fin" & psm_df$outcome == "TMZ"][1])
stopifnot(N_excluded > 0L, is.finite(N_tnx_primary))

# Epic Cosmos external validation cohort flow (cosmos_cohort_flow.csv)
cos_flow_path <- here::here("02_clinical_cosmos", "data_aggregates", "cosmos_cohort_flow.csv")
cos_flow      <- utils::read.csv(cos_flow_path, stringsAsFactors = FALSE)
elig_row      <- cos_flow[cos_flow$step == "eligible_for_matching", , drop = FALSE]
match_row     <- cos_flow[cos_flow$step == "matched_1to20", , drop = FALSE]
stopifnot(nrow(elig_row) == 1L, nrow(match_row) == 1L)
N_cos_pre     <- as.integer(elig_row$dut[1]) + as.integer(elig_row$fin[1])
N_cos_dut     <- as.integer(match_row$dut[1])
N_cos_fin     <- as.integer(match_row$fin[1])
stopifnot(is.finite(N_cos_pre), is.finite(N_cos_dut), is.finite(N_cos_fin))
cos_counts    <- utils::read.csv(here::here("02_clinical_cosmos", "data_aggregates", "cosmos_matched_counts.csv"),
                                 stringsAsFactors = FALSE)
cos_ratio     <- cos_counts$achieved_ratio[cos_counts$run_label == "primary_tmz"]
stopifnot(length(cos_ratio) == 1L, is.finite(cos_ratio))

# Styling
BOX_FILL    <- "#E8EDF1"
COSMOS_FILL <- "#F4EEF2"
BORDER      <- "#595959"
ACCENT      <- DRUG_PAL[["Dutasteride"]]
COSMOS_COL  <- "#AA457E"
ARROW       <- "#404040"
pt2mm       <- 1 / 2.845
fmt_n       <- function(x) format(x, big.mark = ",")

# Box coordinates and text
boxes <- list(
  A = list(cx = 50, cy = 91, w = 50, h = 11.5, border = BORDER, fill = BOX_FILL, lines = list(
    list("TriNetX Research-USA Network",             "bold",  11.0),
    list("Males",                                    "plain", 10.0),
    list(sprintf("n = %s", fmt_n(N_network)),        "bold",  10.0))),
  B = list(cx = 25, cy = 72, w = 44, h = 11.5, border = BORDER, fill = BOX_FILL, lines = list(
    list("First BPH diagnosis at 40\u201380 years",  "bold",  11.0),
    list("ICD-10 N40.0 or N40.1",                    "plain", 10.0),
    list(sprintf("n = %s", fmt_n(N_bph_preexcl)),    "bold",  10.0))),
  EX = list(cx = 49, cy = 58.5, w = 27, h = 8.2, border = BORDER, fill = BOX_FILL, lines = list(
    list("Universal exclusions",                     "plain", 10.0),
    list(sprintf("n = %s", fmt_n(N_excluded)),       "bold",  10.0))),
  C = list(cx = 25, cy = 42, w = 44, h = 18.5, border = ACCENT, fill = BOX_FILL, lines = list(
    list("Principal Cohort (BPH)",                   "bold",  11.0),
    list("After universal exclusions",               "plain", 10.0),
    list(sprintf("n = %s", fmt_n(N_main_BPH)),       "bold",  10.0),
    list("Fig. 1; Extended Data Figs. 3, 4",         "italic", 9.0))),
  D = list(cx = 76, cy = 42, w = 44, h = 21.5, border = BORDER, fill = BOX_FILL, lines = list(
    list("Prostate-Screening Cohort (Z12.5)",        "bold",  10.3),
    list("First ICD-10 Z12.5 at 40\u201380 years,",  "plain", 10.0),
    list("after universal exclusions",               "plain", 10.0),
    list(sprintf("n = %s", fmt_n(N_sens_PSA)),       "bold",  10.0),
    list("Extended Data Figs. 2 (Cox), 5 (TRT)",     "italic", 9.0))),
  E1 = list(cx = 22.5, cy = 14, w = 42, h = 21.5, border = ACCENT, fill = BOX_FILL, lines = list(
    list("Primary Matched Contrast (TriNetX)",       "bold",  10.2),
    list("Dutasteride vs Finasteride (1:1 PSM)",     "plain",  9.5),
    list("183-day landmark, 15-year window",         "plain",  9.3),
    list(sprintf("n = %s per arm", fmt_n(N_tnx_primary)), "bold", 9.6),
    list("Fig. 1b,c; Extended Data Fig. 3",          "italic", 8.8))),
  E2 = list(cx = 77.5, cy = 14, w = 44, h = 22.0, border = COSMOS_COL, fill = COSMOS_FILL, lines = list(
    list("External Validation (Epic Cosmos)",        "bold",  10.2),
    list(sprintf("Eligible BPH n = %s; up to 1:20 (1:%.1f)", fmt_n(N_cos_pre), cos_ratio), "plain", 8.2),
    list(sprintf("Matched Dutasteride n = %s", fmt_n(N_cos_dut)), "bold", 9.2),
    list(sprintf("Matched Finasteride n = %s", fmt_n(N_cos_fin)), "bold", 9.2),
    list("Fig. 1b; Supplementary Table 22",          "italic", 8.8)))
)

rects <- do.call(rbind, lapply(boxes, function(b) data.frame(
  xmin = b$cx - b$w / 2, xmax = b$cx + b$w / 2,
  ymin = b$cy - b$h / 2, ymax = b$cy + b$h / 2,
  border = b$border, fill = b$fill)))

LINE_SP <- 3.25
txt <- do.call(rbind, lapply(boxes, function(b) {
  n  <- length(b$lines)
  y0 <- b$cy + (n - 1) / 2 * LINE_SP
  do.call(rbind, lapply(seq_len(n), function(i) data.frame(
    x = b$cx, y = y0 - (i - 1) * LINE_SP,
    label = b$lines[[i]][[1]],
    face  = b$lines[[i]][[2]],
    size  = b$lines[[i]][[3]] * pt2mm)))
}))

# Connector segments and arrows
arrow_head   <- arrow(length = unit(0.18, "cm"), type = "closed")
make_segment <- function(x, y, xe, ye, arr = TRUE) {
  data.frame(x = x, y = y, xe = xe, ye = ye, arr = arr)
}
arrows_df <- rbind(
  make_segment(50, 85.2, 50, 81.5, arr = FALSE),
  make_segment(25, 81.5, 76, 81.5, arr = FALSE),
  make_segment(25, 81.5, 25, 78.2),
  make_segment(76, 81.5, 76, 53.2),
  make_segment(25, 66.2, 25, 51.8),
  make_segment(25, 58.5, 35.0, 58.5),
  make_segment(25, 32.7, 25, 25.2)
)
arr_yes <- arrows_df[arrows_df$arr,  ]
arr_no  <- arrows_df[!arrows_df$arr, ]

box_grobs <- lapply(seq_len(nrow(rects)), function(i) {
  r <- rects[i, ]
  annotation_custom(
    grob = grid::roundrectGrob(
      r  = grid::unit(2.5, "mm"),
      gp = grid::gpar(fill = r$fill, col = r$border,
                      lwd = if (r$border %in% c(ACCENT, COSMOS_COL)) 1.4 else 0.8)),
    xmin = r$xmin, xmax = r$xmax, ymin = r$ymin, ymax = r$ymax)
})

p <- Reduce("+",
  box_grobs,
  ggplot() +
    geom_segment(data = arr_no,
                 aes(x = .data$x, y = .data$y, xend = .data$xe, yend = .data$ye),
                 colour = ARROW, linewidth = 0.5, lineend = "round") +
    geom_segment(data = arr_yes,
                 aes(x = .data$x, y = .data$y, xend = .data$xe, yend = .data$ye),
                 colour = ARROW, linewidth = 0.5, arrow = arrow_head, lineend = "round") +
    geom_segment(aes(x = 44.0, y = 14, xend = 56.0, yend = 14),
                 colour = COSMOS_COL, linewidth = 0.55, linetype = "22")) +
  geom_text(data = txt,
            aes(x = .data$x, y = .data$y, label = .data$label,
                fontface = .data$face, size = .data$size),
            family = CLINICAL_FONT_FAMILY, colour = "black") +
  annotate("text", x = 50.0, y = 18.2, label = "External\nvalidation",
           size = 7.6 * pt2mm, fontface = "italic", colour = COSMOS_COL,
           family = CLINICAL_FONT_FAMILY, lineheight = 0.95) +
  scale_size_identity() +
  coord_cartesian(xlim = c(0, 100), ylim = c(1, 98.5), clip = "off") +
  theme_void()

output_dir <- tnx_out_dir("extended_data")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(output_dir, "ED01_consort.pdf"), p,
       width = 7.25, height = 7.2, device = cairo_pdf, bg = "white")
ggsave(file.path(output_dir, "ED01_consort.png"), p,
       width = 7.25, height = 7.2, dpi = 300, bg = "white")
cat(sprintf("ED01_consort written (network=%s, BPH=%s, excl=%s, PSA=%s, dut_vs_fin=%s, Cosmos=%s/%s)\n",
            fmt_n(N_network), fmt_n(N_main_BPH), fmt_n(N_excluded), fmt_n(N_sens_PSA),
            fmt_n(N_tnx_primary), fmt_n(N_cos_dut), fmt_n(N_cos_fin)))
