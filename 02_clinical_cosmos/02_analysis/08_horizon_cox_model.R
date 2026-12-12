# 08_horizon_cox_model.R
# Matching-weighted cluster-robust Cox proportional hazards models on 1:20 matched sets
# with a day-183 landmark and 3-year (1,095.75-day) follow-up cap from index.

cosmos_validate_horizon_model_input <- function(d, cap_days_from_index = 1095.75, landmark_day = 183) {
  stopifnot(
    length(cap_days_from_index) == 1L, is.finite(cap_days_from_index),
    length(landmark_day) == 1L, is.finite(landmark_day),
    landmark_day >= 0, cap_days_from_index >= landmark_day
  )
  stopifnot(
    is.data.frame(d),
    all(c("patient_id", "exposed", "subclass", "weight", "risk_days", "event") %in% names(d)),
    !anyDuplicated(d$patient_id),
    !anyNA(d[c("patient_id", "exposed", "subclass", "weight", "risk_days", "event")]),
    all(d$exposed %in% 0:1), all(d$event %in% 0:1),
    all(is.finite(d$weight) & d$weight > 0),
    all(is.finite(d$risk_days) & d$risk_days >= 1 & d$risk_days <= cap_days_from_index - landmark_day + 1),
    all(nzchar(as.character(d$subclass)))
  )
  sets <- split(d$exposed, d$subclass)
  stopifnot(
    length(sets) > 1,
    all(vapply(sets, function(z) sum(z == 1) == 1 && sum(z == 0) >= 1 && sum(z == 0) <= 20, logical(1)))
  )
  mass <- tapply(d$weight, list(d$subclass, d$exposed), sum)
  stopifnot(
    all(is.finite(mass)),
    all(apply(mass, 2, function(z) max(abs(z / z[1] - 1)) < 1e-8))
  )
  invisible(TRUE)
}

cosmos_fit_itt_cox <- function(d, cap_days_from_index = 1095.75, landmark_day = 183) {
  cosmos_validate_horizon_model_input(d, cap_days_from_index, landmark_day)
  counts <- stats::setNames(
    vapply(0:1, function(g) sum(d$event[d$exposed == g]), numeric(1)),
    c("fin", "dut")
  )
  non_events <- stats::setNames(
    vapply(0:1, function(g) sum(d$event[d$exposed == g] == 0), numeric(1)),
    c("fin", "dut")
  )
  if (any(counts == 0)) {
    return(list(status = "NO_EVENTS_IN_ARM", event_counts = counts, non_event_counts = non_events))
  }
  fit <- survival::coxph(
    survival::Surv(risk_days, event) ~ exposed,
    data = d,
    weights = weight,
    cluster = subclass,
    robust = TRUE,
    ties = "efron",
    control = survival::coxph.control(iter.max = 50)
  )
  stopifnot(
    length(stats::coef(fit)) == 1,
    all(is.finite(stats::coef(fit))),
    all(is.finite(fit$var)),
    fit$var[1, 1] > 0,
    fit$n == nrow(d)
  )
  beta <- unname(stats::coef(fit))
  se <- sqrt(fit$var[1, 1])
  list(
    status = "COMPLETE",
    contrast = "dutasteride_vs_finasteride",
    log_hr = beta,
    robust_se = se,
    hr = exp(beta),
    ci95 = exp(beta + c(-1, 1) * stats::qnorm(0.975) * se),
    event_counts = counts,
    non_event_counts = non_events
  )
}

# Time-varying Cox model splitting post-landmark follow-up at 1 year from index
# (cut = 183.25 risk days after the day-183 landmark: days 183-365 vs >1 to 3 years).
cosmos_timevarying_cox <- function(d, cut = 183.25, cap_days_from_index = 1095.75, landmark_day = 183) {
  cosmos_validate_horizon_model_input(d, cap_days_from_index, landmark_day)
  stopifnot(
    length(cut) == 1L, is.finite(cut),
    cut > 0, cut < cap_days_from_index - landmark_day + 1
  )
  Surv <- survival::Surv
  sp <- survival::survSplit(
    Surv(risk_days, event) ~ .,
    data = d[c("patient_id", "exposed", "subclass", "weight", "risk_days", "event")],
    cut = cut, episode = "period", start = "tstart", end = "tstop"
  )
  sp$exposed_after <- as.integer(sp$exposed == 1L & sp$period == 2L)
  counts <- matrix(
    vapply(1:2, function(p) {
      vapply(0:1, function(g) sum(sp$event[sp$period == p & sp$exposed == g]), numeric(1))
    }, numeric(2)),
    nrow = 2, dimnames = list(c("fin", "dut"), c("year1", "after"))
  )
  non_events <- matrix(
    vapply(1:2, function(p) {
      vapply(0:1, function(g) sum(sp$event[sp$period == p & sp$exposed == g] == 0), numeric(1))
    }, numeric(2)),
    nrow = 2, dimnames = list(c("fin", "dut"), c("year1", "after"))
  )
  if (any(counts == 0)) {
    return(list(status = "NO_EVENTS_IN_ARM", event_counts = counts, non_event_counts = non_events))
  }
  fit <- survival::coxph(
    survival::Surv(tstart, tstop, event) ~ exposed + exposed_after,
    data = sp,
    weights = weight,
    cluster = subclass,
    robust = TRUE,
    ties = "efron",
    control = survival::coxph.control(iter.max = 50)
  )
  b <- stats::coef(fit)
  V <- fit$var
  stopifnot(length(b) == 2L, all(is.finite(b)), all(is.finite(V)), V[1, 1] > 0, V[2, 2] > 0)
  b_y1 <- unname(b["exposed"])
  se_y1 <- sqrt(V[1, 1])
  b_after <- unname(b["exposed"] + b["exposed_after"])
  se_after <- sqrt(V[1, 1] + V[2, 2] + 2 * V[1, 2])
  list(
    status = "COMPLETE",
    contrast = "dutasteride_vs_finasteride",
    cut_days_from_landmark = cut,
    year1 = list(
      log_hr = b_y1,
      robust_se = se_y1,
      hr = exp(b_y1),
      ci95 = exp(b_y1 + c(-1, 1) * stats::qnorm(0.975) * se_y1)
    ),
    after_year1 = list(
      log_hr = b_after,
      robust_se = se_after,
      hr = exp(b_after),
      ci95 = exp(b_after + c(-1, 1) * stats::qnorm(0.975) * se_after)
    ),
    event_counts = counts,
    non_event_counts = non_events
  )
}
