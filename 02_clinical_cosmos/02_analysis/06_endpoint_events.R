# 06_endpoint_events.R
# Resolve the first qualifying endpoint date per patient from clinical event records.
cosmos_first_endpoint <- function(candidates, evidence, endpoint_id) {
  stopifnot(
    is.data.frame(candidates),
    all(c("patient_id", "coverage_verified") %in% names(candidates)),
    !anyDuplicated(candidates$patient_id), !anyNA(candidates$patient_id),
    is.logical(candidates$coverage_verified),
    is.character(endpoint_id), length(endpoint_id) == 1L, nzchar(endpoint_id),
    all(c("patient_id", "qualifies", "event_date") %in% names(evidence)),
    is.logical(evidence$qualifies), inherits(evidence$event_date, "Date"),
    all(evidence$patient_id %in% candidates$patient_id)
  )
  out <- data.frame(
    patient_id = candidates$patient_id,
    endpoint_id = endpoint_id,
    event_date = as.Date(NA),
    state = "unknown",
    stringsAsFactors = FALSE
  )
  groups <- split(seq_len(nrow(evidence)), as.character(evidence$patient_id))
  for (i in seq_len(nrow(out))) {
    patient_ev <- evidence[groups[[as.character(out$patient_id[i])]], , drop = FALSE]
    dates <- patient_ev$event_date[patient_ev$qualifies %in% TRUE & !is.na(patient_ev$event_date)]
    first <- if (length(dates)) min(dates) else as.Date(NA)
    # Records with unknown qualification or missing dates hold incidence if they could precede first.
    uncertain <- is.na(patient_ev$qualifies) | (patient_ev$qualifies %in% TRUE & is.na(patient_ev$event_date))
    earlier_unknown <- any(uncertain & (is.na(patient_ev$event_date) | is.na(first) | patient_ev$event_date < first))
    if (!isTRUE(candidates$coverage_verified[i]) || earlier_unknown) next
    if (length(dates)) {
      out$event_date[i] <- first
      out$state[i] <- "observed"
    } else {
      out$state[i] <- "no_qualifying_record"
    }
  }
  out
}
