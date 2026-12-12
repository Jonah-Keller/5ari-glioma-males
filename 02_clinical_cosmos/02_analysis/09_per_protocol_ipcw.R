# 09_per_protocol_ipcw.R
# Per-protocol sensitivity analysis on the 1:20 matched cohort (censored at switch to the
# comparator 5-ARI): data assembly, per-arm stabilized IPCW (30-day updates, 1%/99% trim),
# unweighted counting-process rows, and cluster-robust Cox estimation.
# Time scale: risk days from the day-183 landmark (day 1 = landmark day).
# An outcome occurring on the switch day is counted and not censored as a switch.

.datatable.aware <- TRUE

# Assemble per-protocol analysis data (one row per matched patient).
# matched_df: matched rows (patient_id, exposed, subclass, weight, risk_days, event);
# pp_outcomes / itt_outcomes: horizon outcome rows in the order of matched_df with and without switch censoring;
# baseline_X: baseline covariate matrix/data.frame in the order of matched_df.
cosmos_pp_assemble_data <- function(matched_df, pp_outcomes, itt_outcomes, baseline_X) {
  stopifnot(
    nrow(matched_df) == nrow(pp_outcomes), nrow(matched_df) == nrow(itt_outcomes), nrow(matched_df) == nrow(baseline_X),
    identical(as.character(matched_df$patient_id), as.character(pp_outcomes$patient_id)),
    identical(as.character(matched_df$patient_id), as.character(itt_outcomes$patient_id)),
    all(pp_outcomes$endpoint_followup_eligible %in% TRUE),
    all(itt_outcomes$endpoint_followup_eligible %in% TRUE),
    all(pp_outcomes$risk_days == matched_df$risk_days), all(pp_outcomes$event == matched_df$event),
    all(itt_outcomes$risk_days >= pp_outcomes$risk_days), !anyNA(baseline_X)
  )
  # Follow-up ended by switching rather than by event, death, last activity, or 3-year cap.
  switched <- pp_outcomes$exit_day < itt_outcomes$exit_day
  stopifnot(!any(switched & pp_outcomes$event == 1L))
  x <- data.table::data.table(
    patient_id = matched_df$patient_id,
    exposed = as.integer(matched_df$exposed),
    subclass = matched_df$subclass,
    weights = as.numeric(matched_df$weight),
    t_days = as.numeric(pp_outcomes$risk_days),
    event = as.integer(pp_outcomes$event),
    orig_t = as.numeric(itt_outcomes$risk_days),
    switched = switched,
    switch_day = ifelse(switched, as.numeric(pp_outcomes$risk_days), NA_real_)
  )
  cbind(x, data.table::as.data.table(baseline_X))
}

# Select numeric, non-constant, full-rank covariates for one arm's switching model.
cosmos_pp_select_terms <- function(x, covariates) {
  covariates <- covariates[vapply(covariates, function(v) {
    is.numeric(x[[v]]) && data.table::uniqueN(x[[v]]) > 1L
  }, logical(1))]
  if (!length(covariates)) return(covariates)
  q <- qr(cbind(1, as.matrix(as.data.frame(x)[covariates])), tol = 1e-9)
  covariates[sort(q$pivot[seq_len(q$rank)])[-1L] - 1L]
}

# Compute stabilized IPCW for switching via per-arm Cox models updated every `width` days
# (default 30 days) and truncated at the `trunc` quantiles (default 1%/99%).
# Returns counting-process rows with final weight `w = ipcw * matching_weight`.
cosmos_pp_ipcw_weights <- function(x, covariates, width = 30L, trunc = c(0.01, 0.99)) {
  x <- data.table::copy(x)
  x[, `:=`(
    switch_time = data.table::fifelse(switched, switch_day, orig_t),
    switch_event = as.integer(switched),
    row_idx_ = .I,
    linpred_ = 0
  )]
  used <- list()
  fits <- list()
  for (a in 0:1) {
    arm_dt <- x[exposed == a]
    if (!nrow(arm_dt) || sum(arm_dt$switch_event) == 0L) {
      used[[as.character(a)]] <- character()
      next
    }
    arm_covs <- cosmos_pp_select_terms(arm_dt, covariates)
    used[[as.character(a)]] <- arm_covs
    den <- survival::coxph(
      stats::reformulate(if (length(arm_covs)) arm_covs else "1", "survival::Surv(switch_time, switch_event)"),
      data = arm_dt, weights = weights, ties = "efron"
    )
    num <- survival::coxph(survival::Surv(switch_time, switch_event) ~ 1, data = arm_dt, weights = weights, ties = "efron")
    if (length(arm_covs)) {
      data.table::set(x, arm_dt$row_idx_, "linpred_", unname(stats::predict(den, newdata = arm_dt, type = "lp", reference = "zero")))
    }
    fits[[as.character(a)]] <- list(
      den = survival::basehaz(den, centered = FALSE),
      num = survival::basehaz(num, centered = FALSE)
    )
  }
  keep <- c("patient_id", "exposed", "subclass", "weights", "t_days", "event", "linpred_")
  cuts <- if (max(x$t_days) > width) seq(width, max(x$t_days), by = width) else numeric()
  Surv <- survival::Surv
  s <- data.table::as.data.table(
    survival::survSplit(
      Surv(t_days, event) ~ .,
      data = as.data.frame(x[, ..keep]),
      cut = cuts, start = "tstart", end = "tstop"
    )
  )
  s[, ipcw := 1]
  lookup_cumhaz <- function(h, at) c(0, h$hazard)[findInterval(at, h$time) + 1L]
  for (a in names(fits)) {
    i <- which(s$exposed == as.integer(a))
    f <- fits[[a]]
    data.table::set(s, i, "ipcw", exp(-lookup_cumhaz(f$num, s$tstart[i])) / exp(-lookup_cumhaz(f$den, s$tstart[i]) * exp(s$linpred_[i])))
  }
  s[, linpred_ := NULL]
  if (anyNA(s$ipcw) || any(!is.finite(s$ipcw))) {
    stop("Non-finite inverse probability of censoring weights encountered.", call. = FALSE)
  }
  weight_bounds <- stats::quantile(s$ipcw, trunc, names = FALSE)
  n_truncated <- sum(s$ipcw < weight_bounds[1] | s$ipcw > weight_bounds[2])
  s[, ipcw := pmin(pmax(ipcw, weight_bounds[1]), weight_bounds[2])]
  s[, w := ipcw * weights]
  list(rows = s, n_truncated = n_truncated, terms = used)
}

# Build unweighted per-protocol counting-process rows (IPCW = 1, matching weights only).
cosmos_pp_unweighted_rows <- function(x, width = 30L) {
  y <- data.table::copy(x)
  y[, switched := FALSE]
  cosmos_pp_ipcw_weights(y, character(), width, c(0, 1))$rows
}

# Fit counting-process cluster-robust Cox model on per-protocol rows.
cosmos_fit_per_protocol_cox <- function(rows) {
  fit <- survival::coxph(
    survival::Surv(tstart, tstop, event) ~ exposed,
    data = rows, weights = w, cluster = subclass, robust = TRUE, ties = "efron"
  )
  beta <- unname(stats::coef(fit)["exposed"])
  se <- unname(summary(fit)$coefficients["exposed", "robust se"])
  list(
    status = "COMPLETE",
    log_hr = beta,
    robust_se = se,
    hr = exp(beta),
    ci95 = exp(beta + c(-1, 1) * stats::qnorm(0.975) * se)
  )
}
