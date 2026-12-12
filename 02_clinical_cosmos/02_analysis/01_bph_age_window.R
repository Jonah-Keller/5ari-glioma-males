# 01_bph_age_window.R
# Verify prior BPH diagnosis within the 40-80 year age window before the index prescription.
cosmos_apply_prior_bph <- function(candidates, patients, events) {
  stopifnot(
    all(c("patient_id", "selected_index", "age_window_component_pass") %in% names(candidates)),
    all(c("patient_id", "birth_date", "bph_history_verified") %in% names(patients)),
    all(c("patient_id", "bph_date", "qualifying") %in% names(events)),
    is.character(candidates$patient_id), is.character(patients$patient_id), is.character(events$patient_id),
    !anyNA(candidates$patient_id), !anyNA(patients$patient_id),
    !anyDuplicated(patients$patient_id),
    is.logical(candidates$age_window_component_pass),
    is.logical(patients$bph_history_verified),
    inherits(events$bph_date, "Date"), inherits(patients$birth_date, "Date"),
    inherits(candidates$selected_index, "Date"),
    is.logical(events$qualifying)
  )
  result <- candidates
  result$bph_policy_pass <- NA
  groups <- split(seq_len(nrow(events)), events$patient_id)
  for (i in seq_len(nrow(result))) {
    j <- match(result$patient_id[i], patients$patient_id)
    index <- result$selected_index[i]
    if (is.na(j) || is.na(index)) next
    patient_events <- events[groups[[result$patient_id[i]]], , drop = FALSE]
    birth <- patients$birth_date[j]
    prior <- !is.na(patient_events$bph_date) & patient_events$bph_date < index
    age <- as.integer(format(patient_events$bph_date, "%Y")) - as.integer(format(birth, "%Y")) -
      as.integer(format(patient_events$bph_date, "%m%d") < format(birth, "%m%d"))
    prior <- prior & !is.na(age) & age >= 40 & age <= 80
    if (any(prior & patient_events$qualifying %in% TRUE)) {
      result$bph_policy_pass[i] <- TRUE
    } else {
      unknown <- any((is.na(patient_events$bph_date) | prior) & (is.na(patient_events$qualifying) | (patient_events$qualifying %in% TRUE & is.na(patient_events$bph_date)))) ||
        !isTRUE(patients$bph_history_verified[j]) ||
        is.na(birth)
      result$bph_policy_pass[i] <- if (unknown) NA else FALSE
    }
  }
  result$index_bph_component_pass <- result$age_window_component_pass & result$bph_policy_pass
  result
}
