# 04_problem_baseline_update.R
# Supplement binary baseline covariates with pre-index problem-list diagnoses.
# Confirmed pre-index diagnoses flip zeros to ones and clear the corresponding
# *_timing_unknown indicator to 0L; unconfirmed rows preserve their timing-unknown
# state (and set *_timing_unknown to 1L when an unusable-date supplement record exists).
cosmos_problem_baseline_update <- function(d, evidence, terms) {
  stopifnot(
    is.data.frame(d), is.data.frame(evidence),
    is.character(terms), !anyNA(terms), !anyDuplicated(terms),
    all(c("patient_id", "selected_index", terms) %in% names(d)),
    all(c("patient_id", "term", "first_day") %in% names(evidence)),
    !anyDuplicated(d$patient_id), !anyNA(d$patient_id),
    inherits(d$selected_index, "Date"), !anyNA(d$selected_index),
    !anyDuplicated(evidence[c("patient_id", "term")]),
    all(evidence$term %in% terms)
  )
  has_unusable <- "unusable_date" %in% names(evidence)
  if (has_unusable) {
    stopifnot(is.logical(evidence$unusable_date) || all(evidence$unusable_date %in% 0:1))
  }
  out <- d
  for (term in terms) {
    stopifnot(all(d[[term]] %in% 0:1))
    timing_unknown_col <- paste0(term, "_timing_unknown")
    has_tu <- timing_unknown_col %in% names(out)
    if (has_tu) {
      stopifnot(all(out[[timing_unknown_col]] %in% 0:1))
    }
    ev_all <- evidence[evidence$term == term, , drop = FALSE]
    ev <- ev_all[!is.na(ev_all$first_day), , drop = FALSE]
    j <- match(d$patient_id, ev$patient_id)
    dt <- if (inherits(ev$first_day, "Date")) {
      ev$first_day[j]
    } else {
      as.Date(ev$first_day[j], origin = "1970-01-01")
    }
    hit <- !is.na(j) & !is.na(dt) & dt < d$selected_index
    out[[term]][hit & out[[term]] == 0L] <- 1L
    if (has_tu) {
      out[[timing_unknown_col]][hit] <- 0L
      if (has_unusable && nrow(ev_all)) {
        unusable_idx <- match(d$patient_id, ev_all$patient_id)
        unusable_hit <- !is.na(unusable_idx) & (as.logical(ev_all$unusable_date[unusable_idx]) %in% TRUE)
        out[[timing_unknown_col]][out[[term]] == 0L & unusable_hit] <- 1L
      }
      stopifnot(!any(out[[term]] == 1L & out[[timing_unknown_col]] == 1L))
    }
  }
  out
}
