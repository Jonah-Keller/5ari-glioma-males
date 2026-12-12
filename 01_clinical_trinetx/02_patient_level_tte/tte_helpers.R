# Shared matching, Cox estimation, and small-cell suppression helpers for
# 06_psm_cox.R through 09_target_trial_balance.R.

tte_out_dir <- function() {
  out <- Sys.getenv("TNX_TTE_OUT", unset = "")
  if (!nzchar(out)) out <- RES
  dir.create(file.path(out, "shareable"), showWarnings = FALSE, recursive = TRUE)
  out
}

tte_cox <- function(md, weighted = FALSE) {
  fit <- if (weighted) survival::coxph(survival::Surv(t_days, event) ~ exposed, data = md, weights = weights, cluster = subclass)
         else survival::coxph(survival::Surv(t_days, event) ~ exposed, data = md, cluster = subclass)
  s <- summary(fit)
  ph <- tryCatch(survival::cox.zph(fit)$table["GLOBAL", "p"], error = function(e) NA_real_)
  data.table::data.table(
    hr = s$conf.int["exposed", "exp(coef)"], lo = s$conf.int["exposed", "lower .95"],
    hi = s$conf.int["exposed", "upper .95"], p = s$coefficients["exposed", "Pr(>|z|)"],
    ph_p = ph)
}

tte_counts <- function(md) data.table::data.table(
  n_exp = sum(md$exposed == 1L), n_ref = sum(md$exposed == 0L),
  ev_exp = sum(md$event[md$exposed == 1L]), ev_ref = sum(md$event[md$exposed == 0L]))

tte_row <- function() data.table::data.table(
  n_exp = NA_integer_, n_ref = NA_integer_, ev_exp = NA_integer_, ev_ref = NA_integer_,
  hr = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, ph_p = NA_real_)

tte_fit <- function(d, cv, post_match_fn = NULL, ratio = 1L) {
  weighted <- ratio > 1L
  cv <- intersect(BASELINE_COVS, cv)
  use <- if (length(cv) && nrow(d)) setdiff(cv, separating_covariates(d, cv)) else character(0)
  row <- tte_row()
  if (!nrow(d) || data.table::uniqueN(d$exposed) < 2L) return(row)
  if (!length(use)) return(row)
  md <- tnx_attempt({
    m <- tnx_match(as.formula(paste("exposed ~", paste(use, collapse = " + "))), data = as.data.frame(d),
                   method = "nearest", distance = "glm", link = "linear.logit", caliper = 0.1, std.caliper = TRUE,
                   ratio = ratio, replace = FALSE, m.order = "random")
    data.table::as.data.table(MatchIt::match.data(m))
  })
  if (is.null(md)) return(row)
  if (!is.null(post_match_fn)) md <- post_match_fn(md)
  cnt <- tte_counts(md)
  row[, names(cnt) := cnt]
  if (row$ev_exp == 0L || row$ev_ref == 0L) return(row)
  est <- tnx_attempt(tte_cox(md[t_days > 0], weighted = weighted))
  if (is.null(est)) return(row)
  row[, names(est) := est]
  row
}

# TriNetX small-cell suppression (counts 1-9 -> "<10")
TTE_COUNT_COLS <- c("n", "n_exp", "n_ref", "ev_exp", "ev_ref",
                    "n_eligible", "n_two_dates", "n_matched",
                    "n_deviators")

tte_suppress <- function(dt) {
  x <- data.table::copy(dt)
  for (cc in intersect(TTE_COUNT_COLS, names(x))) {
    raw <- as.character(x[[cc]])
    v <- suppressWarnings(as.numeric(raw))
    small <- !is.na(v) & v >= 1 & v <= 9
    out <- ifelse(is.na(v), raw, format(v, scientific = FALSE, trim = TRUE, drop0trailing = TRUE))
    out[small] <- "<10"
    data.table::set(x, j = cc, value = out)
  }
  x
}

tte_write <- function(dt, name, out = tte_out_dir()) {
  data.table::fwrite(dt, file.path(out, name))
  data.table::fwrite(tte_suppress(dt), file.path(out, "shareable", name))
  invisible(dt)
}
