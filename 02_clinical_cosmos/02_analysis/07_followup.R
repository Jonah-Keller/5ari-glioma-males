# 07_followup.R
# Compute outcome and censoring days from index across study endpoints
# (tmz, c71, nc_c67, nc_crc, nc_c43), censoring at death, last qualifying
# clinical activity, or administrative study end.
#
# Follow-up horizon convention (applied by cosmos_apply_horizon below):
#   - Day-183 landmark: patients remain outcome-free and under observation to
#     index + 183 days (outcome_day >= 183 or NA, and censor_day >= 183).
#   - 3-year (1,095.75-day) cap from index: exit_day = pmin(outcome_day, censor_day, 1095.75),
#     with inclusive post-landmark risk_days = exit_day - 183 + 1 (max 913.75 days).
cosmos_normalize_followup <- function(d, outcome_col = "tmz") {
  stopifnot(
    is.character(outcome_col), length(outcome_col) == 1L, nzchar(outcome_col)
  )
  required <- c("patient_id", "exposed", "selected_index", outcome_col, "death", "last_fact", "administrative_end")
  stopifnot(
    all(required %in% names(d)),
    is.character(d$patient_id), !anyNA(d$patient_id),
    all(nzchar(trimws(d$patient_id))), !anyDuplicated(d$patient_id),
    all(d$exposed %in% 0:1)
  )
  dates <- c("selected_index", outcome_col, "death", "last_fact", "administrative_end")
  stopifnot(
    all(vapply(d[dates], inherits, logical(1), "Date")),
    !anyNA(d$selected_index), !anyNA(d$last_fact), !anyNA(d$administrative_end)
  )
  end <- pmin(d$last_fact, d$administrative_end)
  known_death <- !is.na(d$death)
  end[known_death] <- pmin(end[known_death], d$death[known_death])
  d$outcome_day <- as.numeric(d[[outcome_col]] - d$selected_index)
  d$censor_day <- as.numeric(end - d$selected_index)
  stopifnot(
    all(is.finite(d$censor_day)),
    all(is.na(d$outcome_day) | is.finite(d$outcome_day))
  )
  d
}

cosmos_apply_horizon <- function(d, landmark_day = 183, cap_days = 1095.75) {
  stopifnot(
    is.data.frame(d),
    all(c("outcome_day", "censor_day") %in% names(d)),
    is.numeric(d$outcome_day), is.numeric(d$censor_day),
    all(is.finite(d$censor_day)),
    all(is.na(d$outcome_day) | is.finite(d$outcome_day)),
    length(landmark_day) == 1L, is.numeric(landmark_day), is.finite(landmark_day), landmark_day >= 0,
    length(cap_days) == 1L, is.numeric(cap_days), is.finite(cap_days), cap_days >= landmark_day
  )
  eligible <- d$censor_day >= landmark_day & (is.na(d$outcome_day) | d$outcome_day >= landmark_day)
  has_outcome <- !is.na(d$outcome_day)
  exit_day <- pmin(d$censor_day, cap_days)
  exit_day[has_outcome] <- pmin(exit_day[has_outcome], d$outcome_day[has_outcome])
  event <- as.integer(has_outcome & d$outcome_day <= d$censor_day & d$outcome_day <= cap_days)
  risk_days <- exit_day - landmark_day + 1
  exit_day[!eligible] <- NA_real_
  risk_days[!eligible] <- NA_real_
  event[!eligible] <- NA_integer_
  d$endpoint_followup_eligible <- eligible
  d$exit_day <- exit_day
  d$risk_days <- risk_days
  d$event <- event
  d
}
