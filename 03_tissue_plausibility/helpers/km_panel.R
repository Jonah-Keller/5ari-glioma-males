# Shared Kaplan-Meier panel builder and quartile aggregate loader for
# Figure 2e, Extended Data Fig. 10, and Supplementary Fig. 4.
# Requires fig2_style.R to be sourced first.

km_palette <- function(predictor, lvls) {
  ramp <- gene_ramp(predictor, 100)
  pal <- ramp[round(seq(20, 90, length.out = length(lvls)))]
  names(pal) <- lvls
  pal
}

km_panel_draw <- function(fit, pal, legend_title, legend_labs,
                          xlab = "Months from diagnosis",
                          ylab = "Overall survival probability",
                          xlim = c(0, 120), break_time_by = 24,
                          conf_int = TRUE) {
  p <- survminer::ggsurvplot(fit,
                             palette = unname(pal),
                             conf.int = conf_int, conf.int.alpha = 0.12,
                             risk.table = FALSE,
                             censor = FALSE,
                             legend.title = legend_title, legend.labs = legend_labs,
                             xlab = xlab,
                             ylab = ylab,
                             xlim = xlim, break.time.by = break_time_by,
                             ggtheme = theme_nm())
  if (inherits(p, "ggsurvplot")) p$plot else p
}

load_km_quartiles <- function(km_dir = here::here("03_tissue_plausibility", "data_aggregates", "survival_km_quartiles")) {
  manifest <- jsonlite::fromJSON(file.path(km_dir, "manifest.json"))
  stopifnot(is.list(manifest$files), length(manifest$files) > 0L)
  for (f in names(manifest$files)) {
    h <- digest::digest(file = file.path(km_dir, f), algo = "sha256")
    if (!identical(h, manifest$files[[f]]))
      stop("sha256 mismatch vs manifest.json: ", f, call. = FALSE)
  }
  list(
    dir = km_dir,
    manifest = manifest,
    summary = readr::read_csv(file.path(km_dir, "summary.csv"), show_col_types = FALSE)
  )
}

km_panel <- function(st, gene, km_dir, summ, title_extra = NULL) {
  stratum_label <- c(GBM = "Grade IV", HGG = "Grades III\u2013IV")
  stem <- paste(st, gene, sep = "_")
  cur <- readr::read_csv(file.path(km_dir, paste0(stem, "_curve.csv")), show_col_types = FALSE)
  cnt <- readr::read_csv(file.path(km_dir, paste0(stem, "_counts.csv")), show_col_types = FALSE)
  r <- dplyr::filter(summ, stratum == st, gene == !!gene)
  stopifnot(nrow(r) == 1L, sum(cnt$n) == r$n)
  n_q <- cnt |> dplyr::group_by(quartile) |>
    dplyr::summarise(n = sum(n), .groups = "drop")
  lvls <- c("Q1 (low)", "Q4 (high)")
  labs_q <- sprintf("%s (n=%d)", lvls, n_q$n[match(c("Q1", "Q4"), n_q$quartile)])

  d <- dplyr::mutate(cur, q = sub("quartile=", "", group))
  d0 <- d |> dplyr::distinct(q) |> dplyr::mutate(time = 0, surv = 1, lo = 1, hi = 1)
  d <- dplyr::bind_rows(d0, d) |> dplyr::arrange(q, time) |>
    dplyr::transmute(time, surv, upper = hi, lower = lo, n.censor = 0,
                     strata = factor(ifelse(q == "Q1", lvls[1], lvls[2]), levels = lvls)) |>
    as.data.frame()

  pal <- km_palette(gene, c("Q1", "Q4"))
  gg <- km_panel_draw(d, pal = pal, legend_title = paste(gene, "quartile"),
                      legend_labs = labs_q, xlim = c(0, 60), break_time_by = 12) +
    ggplot2::labs(title = sprintf("%s; both sexes", stratum_label[[st]]))
  if (!is.null(title_extra)) gg <- gg + ggplot2::labs(subtitle = title_extra)
  list(plot = gg, stats = r)
}
