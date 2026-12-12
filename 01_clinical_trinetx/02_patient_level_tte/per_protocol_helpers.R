# Per-protocol censoring, stabilized IPCW, and switching summary helpers for
# the target-trial emulation analysis (sourced after analysis_helpers.R).

# Day from index of the first record of the opposite 5-ARI (NA if never recorded).
pp_deviation_day <- function(d) {
  stopifnot(all(d$cohort %in% c("dutasteride", "finasteride")))
  opp <- as.Date(ifelse(d$cohort == "dutasteride", as.numeric(as.Date(d$finasteride_first)),
                        as.numeric(as.Date(d$dutasteride_first))), origin = "1970-01-01")
  dev <- as.integer(opp - as.Date(d$index))
  stopifnot(all(is.na(dev) | dev > 0L))
  dev
}

# PP-naive: censor follow-up at treatment switch when it precedes original exit.
pp_censor <- function(d, lag = 183L) {
  x <- data.table::copy(d)
  x[, `:=`(orig_t = t_days, deviated = !is.na(dev_day) & dev_day < t_days)]
  x[deviated == TRUE, `:=`(event = 0L, t_days = dev_day)]
  x[, risk_days := landmark_days(t_days, lag)]
  x[]
}

# Stabilized baseline-covariate IPCW for censoring at treatment switch (1st/99th truncation).
pp_ipcw <- function(x, cv, width = 365L, trunc = c(0.01, 0.99)) {
  x <- data.table::copy(x)
  x[, `:=`(sw_t = data.table::fifelse(deviated, dev_day, orig_t), sw = as.integer(deviated))]
  cuts <- seq(width, max(x$t_days), by = width)
  Surv <- survival::Surv
  s <- data.table::as.data.table(survival::survSplit(Surv(t_days, event) ~ ., data = as.data.frame(x),
                                                     cut = cuts, start = "tstart", end = "tstop"))
  if (sum(x$sw) == 0L) {
    s[, `:=`(ipcw = 1, w = weights)]
    return(s)
  }
  cumhaz_at <- function(fit, at, arm, lp = 0) {
    H <- data.table::as.data.table(survival::basehaz(fit, centered = FALSE))
    H[, arm := as.integer(sub(".*=", "", strata))]
    out <- numeric(length(at))
    for (a in unique(arm)) {
      h <- H[arm == a]; i <- arm == a
      out[i] <- if (nrow(h)) c(0, h$hazard)[findInterval(at[i], h$time) + 1L] else 0
    }
    out * exp(lp)
  }
  den <- survival::coxph(stats::as.formula(paste("survival::Surv(sw_t, sw) ~ strata(exposed) +", paste(cv, collapse = " + "))),
                         data = x, weights = weights)
  num <- survival::coxph(survival::Surv(sw_t, sw) ~ strata(exposed), data = x, weights = weights)
  lp <- stats::predict(den, newdata = s, type = "lp", reference = "zero")
  s[, ipcw := exp(-cumhaz_at(num, tstart, exposed)) / exp(-cumhaz_at(den, tstart, exposed, lp))]
  b <- stats::quantile(s$ipcw, trunc, names = FALSE)
  s[, ipcw := pmin(pmax(ipcw, b[1]), b[2])]
  s[, w := ipcw * weights]
  s
}

# Counting-process Cox regression on IPCW rows, clustered on matched sets.
pp_cox_ipcw <- function(s) {
  fit <- survival::coxph(survival::Surv(tstart, tstop, event) ~ exposed, data = s, weights = w, cluster = subclass)
  sm <- summary(fit)
  ph <- tryCatch(survival::cox.zph(fit)$table["GLOBAL", "p"], error = function(e) NA_real_)
  data.table::data.table(
    hr = sm$conf.int["exposed", "exp(coef)"], lo = sm$conf.int["exposed", "lower .95"],
    hi = sm$conf.int["exposed", "upper .95"], p = sm$coefficients["exposed", "Pr(>|z|)"],
    ph_p = ph)
}

# Per-arm switching and person-time summary for one matched set.
pp_describe <- function(itt, pp) {
  m <- merge(itt[, .(ds, patient_id, exposed, py_itt = risk_days / 365.25, w0 = weights)],
             pp[, .(ds, patient_id, py_pp = risk_days / 365.25, deviated)], by = c("ds", "patient_id"))
  m[, .(n = .N, n_deviators = sum(deviated),
        py_itt = round(sum(py_itt * w0), 1), py_pp = round(sum(py_pp * w0), 1)), by = exposed][order(-exposed)]
}

# Split follow-up into 180-day intervals for time-varying pooled-logistic IPCW.
pp_intervals <- function(x, width = 180L) {
  interval_grid <- x[, .(tstart = seq(0L, t_days - 1L, by = width)), by = .(ds, patient_id)]
  intervals <- merge(interval_grid, x[, .(ds, patient_id, t_days, ev_pat = event, deviated)], by = c("ds", "patient_id"))
  intervals[, tstop := pmin(tstart + width, t_days)]
  intervals[, `:=`(event = as.integer(ev_pat == 1L & tstop == t_days), sw_i = as.integer(deviated & tstop == t_days))]
  intervals[, c("ev_pat", "deviated") := NULL]
  data.table::setorder(intervals, ds, patient_id, tstart)[]
}

# Pooled-logistic IPCW with time-varying covariates, fitted by treatment arm.
pp_ipcw_tv <- function(intervals, base_cv, tv_cv, trunc = c(0.01, 0.99)) {
  intervals <- data.table::copy(intervals); data.table::setorder(intervals, ds, patient_id, tstart)
  intervals[, `:=`(p_num = 0, p_den = 0)]
  for (a in 0:1) {
    i <- which(intervals$exposed == a); d <- intervals[i]
    if (!length(i) || sum(d$sw_i) == 0L) next
    keep <- function(v) v[vapply(v, function(z) data.table::uniqueN(d[[z]]) > 1L, logical(1))]
    time_spline_term <- if (data.table::uniqueN(d$tstart) > 4L) "splines::ns(tstart, df = 3)" else "tstart"
    fit_num <- stats::glm(stats::reformulate(c(time_spline_term, keep(base_cv)), "sw_i"), family = stats::quasibinomial(), data = d, weights = weights)
    fit_den <- stats::glm(stats::reformulate(c(time_spline_term, keep(c(base_cv, tv_cv))), "sw_i"), family = stats::quasibinomial(), data = d, weights = weights)
    data.table::set(intervals, i, "p_num", stats::fitted(fit_num)); data.table::set(intervals, i, "p_den", stats::fitted(fit_den))
  }
  intervals[, ipcw := { r <- (1 - p_num) / (1 - p_den); c(1, cumprod(r))[seq_len(.N)] }, by = .(ds, patient_id)]
  b <- stats::quantile(intervals$ipcw, trunc, names = FALSE)
  intervals[, ipcw := pmin(pmax(ipcw, b[1]), b[2])]
  intervals[, w := ipcw * weights]
  intervals
}
