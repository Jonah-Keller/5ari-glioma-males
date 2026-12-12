# 03_baseline_coding.R
# Baseline covariate definitions (all 36 matched covariates), documented-condition
# coding with timing-unknown indicators, pre-index BMI coding, and baseline matrix assembly.

.datatable.aware <- TRUE

# Complete set of 36 baseline covariates matched in the Epic Cosmos validation cohort.
cosmos_core_covariates <- function() {
  c(
    "age", "race_white", "race_black", "race_asian",
    "bmi_25_30", "bmi_30", "bmi_missing",
    "hypertension", "t2dm", "ckd", "depression", "nicotine", "alcohol",
    "allergic_rhin", "asthma", "atopic_derm", "prior_irrad", "hx_malignancy",
    "tamsulosin", "prazosin",
    "race_unknown", "bmi_unknown",
    "hypertension_timing_unknown", "t2dm_timing_unknown", "ckd_timing_unknown",
    "depression_timing_unknown", "nicotine_timing_unknown", "alcohol_timing_unknown",
    "allergic_rhin_timing_unknown", "asthma_timing_unknown", "atopic_derm_timing_unknown",
    "prior_irrad_timing_unknown", "hx_malignancy_timing_unknown",
    "tamsulosin_timing_unknown", "prazosin_timing_unknown",
    "prior_finasteride"
  )
}

# Code documented pre-index presence and unresolved timing as complete 0L/1L indicators.
# value = 0L paired with timing_unknown = 1L encodes unresolved timing (never confirmed absence).
cosmos_code_documented_condition <- function(documented, coverage_accepted, unresolved_record) {
  stopifnot(
    is.logical(documented), is.logical(coverage_accepted), is.logical(unresolved_record),
    length(documented) == length(coverage_accepted),
    length(documented) == length(unresolved_record)
  )
  raw <- rep(NA_integer_, length(documented))
  raw[coverage_accepted %in% TRUE & unresolved_record %in% FALSE] <- 0L
  raw[documented %in% TRUE] <- 1L
  timing_unknown <- as.integer(is.na(raw))
  value <- ifelse(is.na(raw), 0L, raw)
  data.frame(value = as.integer(value), timing_unknown = timing_unknown)
}

# Code latest valid pre-index BMI (10-80 kg/m^2); unresolved or discordant same-day
# measurements are encoded cleanly as bmi_unknown = 1L with category indicators set to 0L.
cosmos_code_bmi <- function(candidates, measurements) {
  stopifnot(
    requireNamespace("data.table", quietly = TRUE),
    all(c("patient_id", "selected_index", "history_accepted") %in% names(candidates)),
    all(c("patient_id", "date", "bmi", "valid") %in% names(measurements)),
    is.character(candidates$patient_id), !anyNA(candidates$patient_id), !anyDuplicated(candidates$patient_id),
    inherits(candidates$selected_index, "Date"), inherits(measurements$date, "Date"),
    is.logical(candidates$history_accepted), is.logical(measurements$valid), is.numeric(measurements$bmi),
    all(measurements$patient_id %in% candidates$patient_id)
  )
  result <- as.data.frame(candidates)
  result$bmi <- NA_real_
  result$bmi_date <- as.Date(NA)
  result$bmi_state <- "HISTORY_OR_INDEX_UNRESOLVED"
  eligible <- result$history_accepted %in% TRUE & !is.na(result$selected_index)
  result$bmi_state[eligible] <- "NO_VALID_PREINDEX_MEASUREMENT"
  m <- data.table::copy(data.table::as.data.table(measurements))
  m[, row_id := match(patient_id, result$patient_id)]
  m <- m[eligible[row_id] & is.finite(bmi) & bmi >= 10 & bmi <= 80]
  m[, index := result$selected_index[row_id]]
  bad <- unique(m[(is.na(date) & !valid %in% FALSE) | (!is.na(date) & date < index & is.na(valid)), row_id])
  result$bmi_state[bad] <- "MEASUREMENT_UNRESOLVED"
  m <- m[!row_id %in% bad & valid %in% TRUE & !is.na(date) & date < index]
  if (nrow(m)) {
    m[, latest := max(date), by = row_id]
    m <- m[date == latest]
    selected <- m[, list(date = date[1L], bmi = min(bmi), discordant = data.table::uniqueN(bmi) > 1L), by = row_id]
    held <- selected$discordant
    result$bmi_state[selected$row_id[held]] <- "DISCORDANT_LATEST_DAY"
    selected <- selected[!held]
    result$bmi[selected$row_id] <- selected$bmi
    result$bmi_date[selected$row_id] <- selected$date
    result$bmi_state[selected$row_id] <- "SELECTED"
  }
  result$bmi_25_30 <- as.integer(result$bmi >= 25 & result$bmi < 30)
  result$bmi_30 <- as.integer(result$bmi >= 30)
  result$bmi_missing <- ifelse(
    result$bmi_state == "SELECTED", 0L,
    ifelse(result$bmi_state == "NO_VALID_PREINDEX_MEASUREMENT", 1L, NA_integer_)
  )
  missing <- result$bmi_missing %in% 1L
  result$bmi_25_30[missing] <- 0L
  result$bmi_30[missing] <- 0L
  unknown <- is.na(result$bmi_25_30) | is.na(result$bmi_30) | is.na(result$bmi_missing)
  result$bmi_unknown <- as.integer(unknown)
  result$bmi_25_30[unknown] <- 0L
  result$bmi_30[unknown] <- 0L
  result$bmi_missing[unknown] <- 0L
  result
}

cosmos_baseline_matrix <- function(
  candidates,
  demographics,
  conditions,
  bmi,
  terms = c(
    "hypertension", "t2dm", "ckd", "depression", "nicotine", "alcohol",
    "allergic_rhin", "asthma", "atopic_derm", "prior_irrad", "hx_malignancy",
    "tamsulosin", "prazosin", "prior_finasteride"
  ),
  timing_unknown_terms = setdiff(terms, "prior_finasteride")
) {
  bmi_cols <- c("bmi_25_30", "bmi_30", "bmi_missing", "bmi_unknown")
  stopifnot(
    is.character(candidates$patient_id), !anyNA(candidates$patient_id), !anyDuplicated(candidates$patient_id),
    inherits(candidates$selected_index, "Date"),
    all(c("patient_id", "birth_year", "race") %in% names(demographics)),
    !anyDuplicated(demographics$patient_id), !anyDuplicated(bmi$patient_id),
    all(c("patient_id", "selected_index", bmi_cols) %in% names(bmi)),
    all(c("patient_id", "term", "selected_index", "documented", "coverage_accepted", "unresolved_record") %in% names(conditions)),
    !anyNA(terms), !anyDuplicated(terms), all(conditions$term %in% terms),
    all(timing_unknown_terms %in% terms),
    all(conditions$patient_id %in% candidates$patient_id), all(bmi$patient_id %in% candidates$patient_id),
    identical(conditions$selected_index, candidates$selected_index[match(conditions$patient_id, candidates$patient_id)]),
    identical(bmi$selected_index, candidates$selected_index[match(bmi$patient_id, candidates$patient_id)])
  )
  result <- candidates
  j <- match(result$patient_id, demographics$patient_id)
  year <- demographics$birth_year[j]
  stopifnot(is.numeric(year))
  result$age <- as.integer(format(result$selected_index, "%Y")) - year
  result$age[!is.finite(year) | year != floor(year) | result$age < 0] <- NA_real_
  race <- trimws(as.character(demographics$race[j]))
  race[!is.na(race) & (!nzchar(race) | tolower(race) %in% c("unknown", "unspecified", "declined", "patient refused"))] <- NA_character_
  result$race_unknown <- as.integer(is.na(race))
  result$race_white <- as.integer(!is.na(race) & race == "White")
  result$race_black <- as.integer(!is.na(race) & race == "Black or African American")
  result$race_asian <- as.integer(!is.na(race) & race == "Asian")
  for (term in terms) {
    d <- conditions[conditions$term == term, , drop = FALSE]
    stopifnot(!anyDuplicated(d$patient_id))
    coded <- cosmos_code_documented_condition(d$documented, d$coverage_accepted, d$unresolved_record)
    idx <- match(result$patient_id, d$patient_id)
    val <- coded$value[idx]
    unk <- coded$timing_unknown[idx]
    missing_row <- is.na(idx)
    val[missing_row] <- 0L
    unk[missing_row] <- 1L
    result[[term]] <- as.integer(val)
    if (term %in% timing_unknown_terms) {
      result[[paste0(term, "_timing_unknown")]] <- as.integer(unk)
    }
  }
  bmi_idx <- match(result$patient_id, bmi$patient_id)
  stopifnot(!anyNA(bmi_idx))
  for (term in bmi_cols) {
    v <- as.integer(bmi[[term]][bmi_idx])
    stopifnot(all(v %in% 0:1))
    result[[term]] <- v
  }
  result
}
