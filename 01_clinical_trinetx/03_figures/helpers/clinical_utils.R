# Shared styling, platform aggregate loaders, and plotting helpers for
# Figure 1, Extended Data Figs. 1-5, and Supplementary Fig. 1.

tnx_repo_root <- function() {
  here::here()
}

tnx_agg_dir <- function(...) {
  file.path(tnx_repo_root(), "01_clinical_trinetx", "data_aggregates", ...)
}

tnx_out_dir <- function(...) {
  base <- Sys.getenv("OUT_DIR", unset = "")
  if (!nzchar(base)) {
    base <- file.path(tnx_repo_root(), "01_clinical_trinetx", "outputs")
  }
  file.path(base, ...)
}

CLINICAL_FONT_FAMILY <- "Arial"

DRUG_PAL <- c(
  "Dutasteride"   = "#4A6B8E",  # slate-blue (focal exposure)
  "Finasteride"   = "#C68A3B",  # warm amber
  "Untreated BPH" = "#9A9A9A"   # light grey (neutral comparator)
)
FOREST_BLUE <- DRUG_PAL[["Dutasteride"]]

FIG_WIDTH_IN        <- 7.25
FIG_WIDTH_NARROW_IN <- 7.0

CLINICAL_PLOT_SIZES <- list(
  panel_tag       = 12,
  legend_key_size = 0.70
)

# Carry-forward fill for Kaplan-Meier cumulative-incidence curves.
ffill <- function(v) {
  v <- as.numeric(v)
  for (i in seq_along(v)) if (is.na(v[i]) && i > 1) v[i] <- v[i - 1]
  v
}

# Platform aggregate data loaders
load_platform_psm <- function() {
  utils::read.csv(tnx_agg_dir("platform_psm.csv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
}

load_platform_cox <- function() {
  utils::read.csv(tnx_agg_dir("platform_cox.csv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
}

load_platform_baseline <- function() {
  jsonlite::fromJSON(tnx_agg_dir("platform_exports", "baseline.json"),
                     simplifyVector = FALSE)
}

load_platform_km <- function() {
  jsonlite::fromJSON(tnx_agg_dir("platform_exports", "km_curves.json"),
                     simplifyVector = TRUE)
}

# Cox covariate display specification for the PSA-anchored sensitivity model (ED Fig. 2).
cox_covariate_spec <- function() {
  tibble::tribble(
    ~covariate,                            ~label,               ~section,
    "Dutasteride",                         "Dutasteride",        "Androgen-axis drugs",
    "finasteride",                         "Finasteride",        "Androgen-axis drugs",
    "testosterone",                        "Testosterone (TRT)", "Androgen-axis drugs",
    "tamsulosin",                          "Tamsulosin",         "Other cardiovascular/urologic drugs",
    "prazosin",                            "Prazosin",           "Other cardiovascular/urologic drugs",
    "spironolactone",                      "Spironolactone",     "Other cardiovascular/urologic drugs",
    "Beta-blocker class",                  "Beta-blocker class", "Other cardiovascular/urologic drugs",
    "tadalafil",                           "Tadalafil",          "Other cardiovascular/urologic drugs",
    "Benign prostatic hyperplasia",        "BPH",                "Clinical history & risk factors",
    "Asthma",                              "Asthma",             "Clinical history & risk factors",
    "Atopic dermatitis",                   "Atopic dermatitis",  "Clinical history & risk factors",
    "Vasomotor and allergic rhinitis",     "Allergic rhinitis",  "Clinical history & risk factors",
    "Age at Index",                        "Age (per year)",     "Demographics & prior history",
    "Personal history of irradiation",     "Prior irradiation",  "Demographics & prior history")
}

# Kaplan-Meier cumulative-incidence panels
RISK_X_EXPAND <- ggplot2::expansion(mult = c(0.05, 0.08))

km_curve <- function(km, analysis_id, tx_lab, ref_lab,
                     palette = DRUG_PAL,
                     xlim = c(0, 10), base_size = 12) {
  km_entry <- km[[analysis_id]]
  t        <- as.numeric(km_entry$time) / 365.25
  tx       <- (1 - ffill(km_entry$treat$surv)) * 100
  rf       <- (1 - ffill(km_entry$ref$surv))   * 100
  d  <- rbind(data.frame(time = t, ci = tx, arm = tx_lab),
              data.frame(time = t, ci = rf, arm = ref_lab))
  d$arm <- factor(d$arm, levels = c(tx_lab, ref_lab))
  ymax <- max(c(tx, rf), na.rm = TRUE) * 1.15
  x_breaks <- seq(0, 10, by = 2)
  title_md <- sprintf(
    "<span style='color:%s'>**%s**</span> vs <span style='color:%s'>**%s**</span>",
    palette[[tx_lab]], tx_lab, palette[[ref_lab]], ref_lab)

  ggplot2::ggplot(d, ggplot2::aes(.data$time, .data$ci, colour = .data$arm)) +
    ggplot2::geom_step(linewidth = 0.7, direction = "hv") +
    ggplot2::scale_colour_manual(values = palette[c(tx_lab, ref_lab)], name = NULL) +
    ggplot2::scale_x_continuous(limits = xlim, breaks = x_breaks, expand = RISK_X_EXPAND) +
    ggplot2::scale_y_continuous(limits = c(0, ymax),
                                labels = function(x) sprintf("%.2f", x),
                                expand = ggplot2::expansion(c(0.01, 0))) +
    ggplot2::labs(x = "Years since index", y = "Cumulative incidence (%)",
                  title = title_md) +
    ggplot2::theme_classic(base_size = base_size, base_family = CLINICAL_FONT_FAMILY) +
    ggplot2::theme(
      text            = ggplot2::element_text(family = CLINICAL_FONT_FAMILY, size = base_size),
      axis.line       = ggplot2::element_line(linewidth = 0.6, colour = "black"),
      axis.ticks      = ggplot2::element_line(linewidth = 0.5, colour = "black"),
      axis.text       = ggplot2::element_text(size = base_size, colour = "black"),
      axis.title.x    = ggplot2::element_text(size = base_size,
                                              margin = ggplot2::margin(t = 6)),
      axis.title.y    = ggplot2::element_text(size = base_size,
                                              margin = ggplot2::margin(r = 4)),
      plot.title      = ggtext::element_markdown(hjust = 0.5, size = base_size,
                                                 family = CLINICAL_FONT_FAMILY,
                                                 margin = ggplot2::margin(b = 4)),
      legend.position = "none",
      plot.margin     = ggplot2::margin(6, 16, 2, 6))
}

km_risk_table <- function(km, analysis_id, tx_lab, ref_lab,
                          times          = seq(0, 10, 2),
                          base_size      = 12,
                          left_margin_pt = 105,
                          label_gap_frac = 0.18,
                          unit = 1000, digits = 1) {
  km_entry <- km[[analysis_id]]; rt <- km_entry$risk_table
  if (is.null(rt) || (is.data.frame(rt) && nrow(rt) == 0)) return(NULL)
  rc <- rbind(
    data.frame(arm = tx_lab,  time = rt$years, n = rt$treat_n),
    data.frame(arm = ref_lab, time = rt$years, n = rt$ref_n))
  rc$arm <- factor(rc$arm, levels = c(tx_lab, ref_lab))
  rc$y   <- ifelse(rc$arm == tx_lab, -1, -2)
  mult   <- 10 ^ digits
  rc$lab <- formatC(floor(rc$n / unit * mult) / mult,
                    format = "f", digits = digits)

  off     <- diff(range(times)) * label_gap_frac
  labs_df <- data.frame(x = min(times) - off, y = c(-1, -2),
                        arm = c(tx_lab, ref_lab))

  ggplot2::ggplot(rc, ggplot2::aes(.data$time, .data$y)) +
    ggplot2::geom_text(ggplot2::aes(label = .data$lab),
                       size = base_size * 0.352, hjust = 0.5,
                       family = CLINICAL_FONT_FAMILY) +
    ggplot2::geom_text(data = labs_df,
                       ggplot2::aes(.data$x, .data$y, label = .data$arm),
                       inherit.aes = FALSE, hjust = 1, fontface = "bold",
                       size = base_size * 0.352, family = CLINICAL_FONT_FAMILY) +
    ggplot2::scale_x_continuous(breaks = times, expand = RISK_X_EXPAND) +
    ggplot2::scale_y_continuous(limits = c(-2.7, -0.3), expand = c(0, 0)) +
    ggplot2::coord_cartesian(xlim = range(times), clip = "off") +
    ggplot2::labs(title = "No. at risk (in thousands)") +
    ggplot2::theme_classic(base_size = base_size, base_family = CLINICAL_FONT_FAMILY) +
    ggplot2::theme(
      text                = ggplot2::element_text(family = CLINICAL_FONT_FAMILY, size = base_size),
      plot.title.position = "plot",
      plot.title          = ggplot2::element_text(face = "bold", hjust = 0,
                                                  size = base_size,
                                                  margin = ggplot2::margin(b = 2)),
      axis.text           = ggplot2::element_blank(),
      axis.title          = ggplot2::element_blank(),
      axis.ticks          = ggplot2::element_blank(),
      axis.line           = ggplot2::element_blank(),
      panel.grid          = ggplot2::element_blank(),
      plot.margin         = ggplot2::margin(2, 10, 2, left_margin_pt))
}

# Themes and forest plots
theme_clinical <- function(base_size = 9) {
  ggplot2::theme_classic(base_size = base_size, base_family = CLINICAL_FONT_FAMILY) +
    ggplot2::theme(
      plot.title        = ggplot2::element_text(face = "bold", size = base_size),
      plot.subtitle     = ggplot2::element_text(color = "black", size = base_size),
      strip.text        = ggplot2::element_text(face = "bold", size = base_size),
      axis.title        = ggplot2::element_text(size = base_size, colour = "black"),
      axis.text         = ggplot2::element_text(size = base_size, colour = "black"),
      axis.text.x       = ggplot2::element_text(margin = ggplot2::margin(t = 6, unit = "pt")),
      axis.line         = ggplot2::element_line(colour = "black"),
      axis.ticks        = ggplot2::element_line(colour = "black"),
      axis.ticks.length = grid::unit(0.18, "cm"),
      legend.position   = "bottom",
      legend.key.size   = grid::unit(CLINICAL_PLOT_SIZES$legend_key_size, "lines"),
      legend.title      = ggplot2::element_text(size = base_size, face = "bold", colour = "black"),
      legend.text       = ggplot2::element_text(size = base_size, colour = "black"),
      panel.grid.major  = ggplot2::element_line(colour = "grey93"),
      plot.margin       = ggplot2::margin(3, 4, 3, 4),
      plot.tag          = ggplot2::element_text(face = "bold", size = CLINICAL_PLOT_SIZES$panel_tag)
    )
}

theme_grouped_forest <- function(base_size = 12) {
  theme_clinical(base_size = base_size) +
    ggplot2::theme(
      legend.position    = "top",
      legend.key.height  = ggplot2::unit(8, "pt"),
      legend.background  = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(color = "grey93", linewidth = 0.3),
      plot.margin        = ggplot2::margin(6, 12, 4, 4))
}

grouped_forest_plot <- function(df,
                                color_col,
                                palette,
                                axis_ticks,
                                x_lab     = "Hazard ratio (log scale)",
                                base_size = 12,
                                dodge_w   = 0.55,
                                pt_size   = 2.3,
                                y_col     = "outcome") {
  stopifnot(all(c("est", "lo", "hi", color_col, y_col) %in% names(df)))
  dodge <- ggplot2::position_dodge(width = dodge_w)
  x_lim <- c(min(c(df$lo, axis_ticks), na.rm = TRUE) * 0.95,
             max(c(df$hi, axis_ticks), na.rm = TRUE) * 1.05)
  ggplot2::ggplot(df, ggplot2::aes(x = .data$est, y = .data[[y_col]],
                                   color = .data[[color_col]])) +
    ggplot2::geom_vline(xintercept = 1, linetype = "22",
                        color = "black", linewidth = 0.3) +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = .data$lo, xmax = .data$hi),
                            height = 0, linewidth = 0.55, position = dodge) +
    ggplot2::geom_point(size = pt_size, shape = 15, position = dodge) +
    ggplot2::scale_color_manual(values = palette, name = NULL) +
    ggplot2::scale_x_log10(breaks = axis_ticks, labels = axis_ticks,
                           limits = x_lim, expand = c(0, 0)) +
    ggplot2::labs(x = x_lab, y = NULL) +
    theme_grouped_forest(base_size = base_size)
}

forest_table_plot <- function(df,
                              point_col  = FOREST_BLUE,
                              axis_ticks = c(0.3, 0.5, 1, 2, 4),
                              x_lab      = "Hazard ratio (95% CI)",
                              var_header = "Variable",
                              est_header = "HR (95% CI)",
                              base_size  = 12,
                              widths     = c(1.1, 1)) {
  stopifnot(all(c("section", "label", "est", "lo", "hi") %in% names(df)))
  df$est_label <- sprintf("%.2f (%.2f\u2013%.2f)", df$est, df$lo, df$hi)

  sections <- unique(df$section)
  section_blocks <- vector("list", length(sections)); line <- 0L
  for (i in seq_along(sections)) {
    sec <- sections[i]; rows <- df[df$section == sec, , drop = FALSE]
    line <- line + 1L
    hdr <- data.frame(line = line, kind = "header", section = sec,
                      label = sec, est = NA_real_, lo = NA_real_, hi = NA_real_,
                      est_label = NA_character_, stringsAsFactors = FALSE)
    dat <- rows; dat$kind <- "data"
    dat$line <- line + seq_len(nrow(rows)); line <- max(dat$line)
    section_blocks[[i]] <- rbind(hdr, dat[, names(hdr), drop = FALSE])
  }
  layout_df <- do.call(rbind, section_blocks); layout_df$y <- -layout_df$line

  dat <- layout_df[layout_df$kind == "data",   , drop = FALSE]
  hdr <- layout_df[layout_df$kind == "header", , drop = FALSE]
  y_head <- 0.6
  y_rule <- -0.1
  y_bot  <- -(max(layout_df$line) + 0.6)

  p_table <- ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = y_head, label = var_header,
                      hjust = 0, vjust = 0.5, fontface = "bold", size = base_size / ggplot2::.pt) +
    ggplot2::annotate("text", x = 1, y = y_head, label = est_header,
                      hjust = 1, vjust = 0.5, fontface = "bold", size = base_size / ggplot2::.pt) +
    ggplot2::annotate("segment", x = 0, xend = 1.02, y = y_rule, yend = y_rule,
                      linewidth = 0.5, colour = "black") +
    ggplot2::geom_text(data = hdr,
                       ggplot2::aes(x = 0, y = .data$y, label = .data$label),
                       hjust = 0, vjust = 0.5, fontface = "bold",
                       size = base_size / ggplot2::.pt) +
    ggplot2::geom_text(data = dat,
                       ggplot2::aes(x = 0.04, y = .data$y, label = .data$label),
                       hjust = 0, vjust = 0.5,
                       size = base_size / ggplot2::.pt) +
    ggplot2::geom_text(data = dat,
                       ggplot2::aes(x = 1, y = .data$y, label = .data$est_label),
                       hjust = 1, vjust = 0.5,
                       size = base_size / ggplot2::.pt) +
    ggplot2::scale_x_continuous(limits = c(0, 1.02), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(y_bot, y_head + 0.4), expand = c(0, 0)) +
    ggplot2::theme_void(base_family = CLINICAL_FONT_FAMILY) +
    ggplot2::theme(plot.margin = ggplot2::margin(6, 4, 6, 6))

  xb    <- axis_ticks
  x_lim <- c(min(c(xb, dat$lo), na.rm = TRUE) * 0.95,
             max(c(xb, dat$hi), na.rm = TRUE) * 1.05)
  p_forest <- ggplot2::ggplot(dat, ggplot2::aes(y = .data$y)) +
    ggplot2::annotate("segment",
                      x = x_lim[1], xend = x_lim[2],
                      y = y_rule,   yend = y_rule,
                      linewidth = 0.5, colour = "black") +
    ggplot2::geom_vline(xintercept = 1, linetype = "dotted", linewidth = 0.5) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$lo, xend = .data$hi,
                                       yend = .data$y),
                          linewidth = 0.6, colour = point_col) +
    ggplot2::geom_point(ggplot2::aes(x = .data$est),
                        shape = 22, size = 3.6,
                        fill = point_col, colour = point_col) +
    ggplot2::scale_x_log10(breaks = xb, labels = xb,
                           limits = x_lim, expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(y_bot, y_head + 0.4), expand = c(0, 0)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = x_lab) +
    ggplot2::theme_classic(base_size = base_size, base_family = CLINICAL_FONT_FAMILY) +
    ggplot2::theme(
      axis.line.y  = ggplot2::element_blank(),
      axis.text.y  = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      axis.line.x  = ggplot2::element_line(colour = "black", linewidth = 0.5),
      axis.title.x = ggplot2::element_text(size = base_size, colour = "black",
                                           margin = ggplot2::margin(t = 8)),
      axis.text.x  = ggplot2::element_text(size = base_size, colour = "black",
                                           margin = ggplot2::margin(t = 6)),
      plot.margin  = ggplot2::margin(6, 12, 6, 4))

  patchwork::wrap_plots(p_table, p_forest, widths = widths)
}
