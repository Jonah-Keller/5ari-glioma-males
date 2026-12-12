# Shared survival forest-plot builder for Figure 2e and Extended Data Fig. 10.
# Orders cohorts using FOREST_COHORT_ORDER and optionally omits pooled rows
# when fewer than three cohorts contribute.

FOREST_COHORT_ORDER <- c(
  "META (REML+HKSJ)",
  "GLASS", "REMBRANDT", "CGGA_microarray", "CGGA_325", "CGGA_693",
  "TCGA")

forest_panel <- function(fdf, predictor_color, xlab, show_pooled = TRUE) {
  stopifnot(all(c("cohort", "HR", "lo", "hi") %in% names(fdf)))
  fdf <- fdf[is.finite(fdf$HR), , drop = FALSE]
  is_pooled <- grepl("^META", fdf$cohort)
  if (!show_pooled) fdf <- fdf[!is_pooled, , drop = FALSE]
  if (nrow(fdf) == 0L) return(NULL)

  extra <- setdiff(fdf$cohort, FOREST_COHORT_ORDER)
  ord <- c(intersect(FOREST_COHORT_ORDER, fdf$cohort), extra)
  fdf$cohort <- factor(fdf$cohort, levels = rev(ord))
  stopifnot(!any(is.na(fdf$cohort)))
  fdf$is_meta <- grepl("^META", as.character(fdf$cohort))

  x_lo <- min(0.5, min(fdf$lo, na.rm = TRUE))
  x_hi <- max(2.0, max(fdf$hi, na.rm = TRUE))

  ggplot2::ggplot(fdf, ggplot2::aes(HR, cohort)) +
    ggplot2::geom_vline(xintercept = 1, linetype = 2, color = "grey50",
                        linewidth = 0.4) +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = lo, xmax = hi), height = 0.22,
                            color = predictor_color, linewidth = 0.6) +
    ggplot2::geom_point(ggplot2::aes(shape = is_meta, size = is_meta),
                        color = predictor_color, fill = predictor_color) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 19, `TRUE` = 23),
                                guide = "none") +
    ggplot2::scale_size_manual(values = c(`FALSE` = 2.6, `TRUE` = 4.2),
                               guide = "none") +
    ggplot2::scale_x_log10(breaks = c(0.5, 0.75, 1, 1.25, 1.5, 2),
                           limits = c(x_lo, x_hi)) +
    ggplot2::labs(x = xlab, y = NULL) +
    theme_nm(base_size = 8) +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8))
}
