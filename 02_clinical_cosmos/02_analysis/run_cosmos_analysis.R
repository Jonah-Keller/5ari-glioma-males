#!/usr/bin/env Rscript
# run_cosmos_analysis.R
# End-to-end Epic Cosmos external validation pipeline executing modules 01-09.
#
# Required environment variable:
#   COSMOS_DATA_DIR  Directory containing standardized Cosmos Caboodle CSV extracts:
#     - cohort_candidates.csv  (patient_id, exposed, selected_index, birth_date, race,
#                               age_window_component_pass, bph_history_verified,
#                               history_accepted, coverage_verified)
#     - exclusions.csv         (patient_id, concept, event_date, qualified)
#     - baseline_events.csv    (patient_id, term, event_date, qualifying, coverage_accepted)
#     - problem_list.csv       (patient_id, term, first_day[, unusable_date])
#     - bmi_records.csv        (patient_id, date, bmi, valid)
#     - endpoint_events.csv    (patient_id, endpoint_id, event_date, qualifies)
#     - followup.csv           (patient_id, death, last_fact, administrative_end)
#     - switch_events.csv      (patient_id, switch_date; post-landmark switches >= day 183)
#
# Optional environment variable:
#   COSMOS_OUT_DIR   Directory for disclosure-screened aggregate CSVs
#                    (defaults to file.path(COSMOS_DATA_DIR, "outputs")).
#
# Outputs written to COSMOS_OUT_DIR (with Epic Cosmos 1-10 small-cell masking):
#   - cosmos_estimates.csv
#   - cosmos_per_protocol_tmz.csv
#   - cosmos_cohort_flow.csv
#   - cosmos_matched_counts.csv
#   - cosmos_baseline_balance.csv

suppressPackageStartupMessages({
  library(data.table)
})

cosmos_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 1L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)))
  }
  stop("Unable to determine script directory; invoke with Rscript.", call. = FALSE)
}

cosmos_require_env_dir <- function(var_name) {
  val <- Sys.getenv(var_name, unset = "")
  if (!nzchar(val)) {
    stop(sprintf("Required environment variable %s is not set.", var_name), call. = FALSE)
  }
  if (!dir.exists(val)) {
    stop(sprintf("%s directory does not exist: %s", var_name, val), call. = FALSE)
  }
  normalizePath(val, mustWork = TRUE)
}

cosmos_read_required_csv <- function(dir_path, filename, required_cols) {
  path <- file.path(dir_path, filename)
  if (!file.exists(path)) {
    stop(sprintf("Missing required Cosmos extract: %s", path), call. = FALSE)
  }
  hdr <- names(utils::read.csv(path, nrows = 0L, stringsAsFactors = FALSE))
  col_cls <- if ("patient_id" %in% hdr) c(patient_id = "character") else NA
  df <- utils::read.csv(path, stringsAsFactors = FALSE, na.strings = c("", "NA"), colClasses = col_cls)
  missing_cols <- setdiff(required_cols, names(df))
  if (length(missing_cols)) {
    stop(
      sprintf("File %s is missing required columns: %s", filename, paste(missing_cols, collapse = ", ")),
      call. = FALSE
    )
  }
  df
}

cosmos_parse_date <- function(x) {
  if (inherits(x, "Date")) return(x)
  out <- rep(as.Date(NA), length(x))
  nz <- !is.na(x) & nzchar(trimws(as.character(x)))
  if (any(nz)) {
    parsed <- as.Date(trimws(as.character(x[nz])), format = "%Y-%m-%d")
    if (anyNA(parsed)) {
      stop("Unparseable date value encountered; expected YYYY-MM-DD.", call. = FALSE)
    }
    out[nz] <- parsed
  }
  out
}

cosmos_parse_logical <- function(x) {
  if (is.logical(x)) return(x)
  s <- toupper(trimws(as.character(x)))
  out <- rep(NA, length(s))
  out[s %in% c("TRUE", "T", "1")] <- TRUE
  out[s %in% c("FALSE", "F", "0")] <- FALSE
  bad <- !is.na(s) & nzchar(s) & is.na(out)
  if (any(bad)) {
    stop("Unparseable logical value encountered.", call. = FALSE)
  }
  out
}

# Epic Cosmos small-cell suppression gate: counts 1-10 masked as "1-10".
cosmos_mask_count <- function(n) {
  if (is.na(n)) return("withheld")
  n_int <- as.integer(round(as.numeric(n)))
  if (n_int >= 1L && n_int <= 10L) return("1-10")
  as.character(n_int)
}

# Complementary disclosure gate for sub-counts derived from a parent count.
cosmos_mask_subcount <- function(sub_n, parent_n) {
  if (is.na(sub_n) || is.na(parent_n)) return("withheld")
  sub_i <- as.integer(round(as.numeric(sub_n)))
  par_i <- as.integer(round(as.numeric(parent_n)))
  diff_i <- abs(par_i - sub_i)
  if ((par_i >= 1L && par_i <= 10L) ||
      (sub_i >= 1L && sub_i <= 10L) ||
      (diff_i >= 1L && diff_i <= 10L)) {
    return("withheld")
  }
  as.character(sub_i)
}

cosmos_weighted_sd <- function(x, w) {
  sw <- sum(w)
  mu <- sum(w * x) / sw
  denom <- sw - sum(w^2) / sw
  if (!is.finite(denom) || denom <= 0) return(0)
  sqrt(sum(w * (x - mu)^2) / denom)
}

cosmos_format_binary_cell <- function(v, w = NULL) {
  k <- sum(v == 1L)
  comp <- length(v) - k
  if (k >= 1L && k <= 10L) return("1-10")
  if (comp >= 1L && comp <= 10L) return("withheld")
  pct <- if (is.null(w)) 100 * mean(v == 1L) else 100 * stats::weighted.mean(v == 1L, w)
  sprintf("%d:%.1f", as.integer(k), pct)
}

cosmos_mask_itt_event <- function(events, non_events) {
  if (is.na(events) || is.na(non_events)) return("withheld")
  ev_i <- as.integer(round(as.numeric(events)))
  ne_i <- as.integer(round(as.numeric(non_events)))
  if (ev_i >= 1L && ev_i <= 10L) return("1-10")
  if (ne_i >= 1L && ne_i <= 10L) return("withheld")
  as.character(ev_i)
}

cosmos_mask_flow_arm <- function(n_new, n_c61, n_z907, n_elig, n_match) {
  raw <- c(
    eligible_new_users = as.integer(n_new),
    excluded_prostate_cancer_c61 = as.integer(n_c61),
    excluded_genital_absence_z907_net = as.integer(n_z907),
    eligible_for_matching = as.integer(n_elig),
    matched_1to20 = as.integer(n_match)
  )
  out <- vapply(raw, cosmos_mask_count, character(1))
  is_small <- function(x) x >= 1L && x <= 10L
  # Complementary suppression if an exclusion small cell could be recovered by subtraction.
  if (is_small(raw[["excluded_prostate_cancer_c61"]]) && !is_small(raw[["excluded_genital_absence_z907_net"]])) {
    out[["excluded_genital_absence_z907_net"]] <- "withheld"
  } else if (is_small(raw[["excluded_genital_absence_z907_net"]]) && !is_small(raw[["excluded_prostate_cancer_c61"]])) {
    out[["excluded_prostate_cancer_c61"]] <- "withheld"
  }
  # Complementary suppression if unmatched count (eligible - matched) is 1-10.
  if (is_small(raw[["eligible_for_matching"]] - raw[["matched_1to20"]])) {
    out[["eligible_for_matching"]] <- "withheld"
  }
  out
}

cosmos_build_conditions_table <- function(candidates, events_df, terms) {
  dt_ev <- data.table::as.data.table(events_df)
  dt_ev <- dt_ev[patient_id %in% candidates$patient_id & term %in% terms]
  idx_map <- candidates$selected_index[match(dt_ev$patient_id, candidates$patient_id)]
  dt_ev[, selected_index := idx_map]
  dt_ev[, pre_dated := !is.na(event_date) & event_date < selected_index]
  dt_ev[, doc_row := pre_dated & (qualifying %in% TRUE)]
  dt_ev[, unres_row := (is.na(event_date) | pre_dated) &
          (is.na(qualifying) | (qualifying %in% TRUE & is.na(event_date)))]
  agg <- if (nrow(dt_ev)) {
    dt_ev[, list(
      documented = any(doc_row),
      unresolved_record = any(unres_row),
      ev_cov_ok = all(coverage_accepted %in% TRUE)
    ), by = list(patient_id, term)]
  } else {
    data.table::data.table(
      patient_id = character(), term = character(),
      documented = logical(), unresolved_record = logical(), ev_cov_ok = logical()
    )
  }
  grid <- data.table::CJ(patient_id = candidates$patient_id, term = terms, sorted = FALSE)
  grid <- agg[grid, on = list(patient_id, term)]
  grid[is.na(documented), documented := FALSE]
  grid[is.na(unresolved_record), unresolved_record := FALSE]
  grid[is.na(ev_cov_ok), ev_cov_ok := TRUE]
  cand_idx <- match(grid$patient_id, candidates$patient_id)
  grid[, selected_index := candidates$selected_index[cand_idx]]
  grid[, coverage_accepted := (candidates$history_accepted[cand_idx] %in% TRUE) & ev_cov_ok]
  as.data.frame(grid[, list(patient_id, term, selected_index, documented, coverage_accepted, unresolved_record)])
}

cosmos_run_pipeline <- function() {
  script_dir <- cosmos_script_dir()
  cosmos_root <- dirname(script_dir)
  data_dir <- cosmos_require_env_dir("COSMOS_DATA_DIR")
  out_dir <- Sys.getenv("COSMOS_OUT_DIR", unset = "")
  if (!nzchar(out_dir)) {
    out_dir <- file.path(data_dir, "outputs")
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  modules <- c(
    "01_bph_age_window.R",
    "02_preindex_exclusion_evidence.R",
    "03_baseline_coding.R",
    "04_problem_baseline_update.R",
    "05_propensity_matching.R",
    "06_endpoint_events.R",
    "07_followup.R",
    "08_horizon_cox_model.R",
    "09_per_protocol_ipcw.R"
  )
  for (m in modules) {
    source(file.path(script_dir, m), local = FALSE)
  }

  # Validate concept dictionary from 01_concepts/cohort_concept_spec.csv.
  concept_spec_path <- file.path(cosmos_root, "01_concepts", "cohort_concept_spec.csv")
  if (!file.exists(concept_spec_path)) {
    stop(sprintf("Missing concept specification: %s", concept_spec_path), call. = FALSE)
  }
  concept_spec <- utils::read.csv(concept_spec_path, stringsAsFactors = FALSE)
  stopifnot(all(c("concept", "role", "domain", "vocabulary", "match_type", "code") %in% names(concept_spec)))

  spec_exclusions <- unique(concept_spec$concept[concept_spec$role == "exclusion"])
  spec_covariates <- unique(concept_spec$concept[concept_spec$role == "covariate"])
  spec_dx_covariates <- unique(concept_spec$concept[concept_spec$role == "covariate" & concept_spec$domain == "diagnosis"])
  spec_outcomes <- unique(concept_spec$concept[concept_spec$role %in% c("primary_outcome", "secondary_outcome", "negative_control")])
  stopifnot("bph" %in% concept_spec$concept[concept_spec$role == "anchor"])

  all_covariates <- cosmos_core_covariates()
  stopifnot(length(all_covariates) == 36L)
  timing_base_terms <- sub("_timing_unknown$", "", grep("_timing_unknown$", all_covariates, value = TRUE))
  stopifnot(setequal(spec_covariates, timing_base_terms))

  endpoint_runs <- data.frame(
    run_label = c("primary_tmz", "secondary_c71", "negative_control_c67", "negative_control_crc", "negative_control_c43"),
    outcome = c("tmz", "c71", "nc_c67", "nc_crc", "nc_c43"),
    concept = c("temozolomide", "glioma_c71", "nc_c67", "nc_crc", "nc_c43"),
    stringsAsFactors = FALSE
  )
  stopifnot(all(endpoint_runs$concept %in% spec_outcomes))

  # Read standardized Cosmos Caboodle extracts.
  candidates_raw <- cosmos_read_required_csv(
    data_dir, "cohort_candidates.csv",
    c("patient_id", "exposed", "selected_index", "birth_date", "race",
      "age_window_component_pass", "bph_history_verified", "history_accepted", "coverage_verified")
  )
  candidates_raw$patient_id <- as.character(candidates_raw$patient_id)
  candidates_raw$exposed <- as.integer(candidates_raw$exposed)
  candidates_raw$selected_index <- cosmos_parse_date(candidates_raw$selected_index)
  candidates_raw$birth_date <- cosmos_parse_date(candidates_raw$birth_date)
  candidates_raw$race <- as.character(candidates_raw$race)
  candidates_raw$age_window_component_pass <- cosmos_parse_logical(candidates_raw$age_window_component_pass)
  candidates_raw$bph_history_verified <- cosmos_parse_logical(candidates_raw$bph_history_verified)
  candidates_raw$history_accepted <- cosmos_parse_logical(candidates_raw$history_accepted)
  candidates_raw$coverage_verified <- cosmos_parse_logical(candidates_raw$coverage_verified)
  candidates_raw <- candidates_raw[order(candidates_raw$patient_id), , drop = FALSE]
  rownames(candidates_raw) <- NULL

  exclusions_raw <- cosmos_read_required_csv(
    data_dir, "exclusions.csv",
    c("patient_id", "concept", "event_date", "qualified")
  )
  exclusions_raw$patient_id <- as.character(exclusions_raw$patient_id)
  exclusions_raw$concept <- as.character(exclusions_raw$concept)
  exclusions_raw$event_date <- cosmos_parse_date(exclusions_raw$event_date)
  exclusions_raw$qualified <- cosmos_parse_logical(exclusions_raw$qualified)
  stopifnot(all(exclusions_raw$concept %in% spec_exclusions))

  baseline_terms <- c(spec_covariates, "prior_finasteride")
  baseline_events_raw <- cosmos_read_required_csv(
    data_dir, "baseline_events.csv",
    c("patient_id", "term", "event_date", "qualifying", "coverage_accepted")
  )
  baseline_events_raw$patient_id <- as.character(baseline_events_raw$patient_id)
  baseline_events_raw$term <- as.character(baseline_events_raw$term)
  baseline_events_raw$event_date <- cosmos_parse_date(baseline_events_raw$event_date)
  baseline_events_raw$qualifying <- cosmos_parse_logical(baseline_events_raw$qualifying)
  baseline_events_raw$coverage_accepted <- cosmos_parse_logical(baseline_events_raw$coverage_accepted)
  stopifnot(all(baseline_events_raw$term %in% c("bph", baseline_terms)))

  problem_list_raw <- cosmos_read_required_csv(
    data_dir, "problem_list.csv",
    c("patient_id", "term", "first_day")
  )
  problem_list_raw$patient_id <- as.character(problem_list_raw$patient_id)
  problem_list_raw$term <- as.character(problem_list_raw$term)
  problem_list_raw$first_day <- cosmos_parse_date(problem_list_raw$first_day)
  if ("unusable_date" %in% names(problem_list_raw)) {
    problem_list_raw$unusable_date <- cosmos_parse_logical(problem_list_raw$unusable_date)
  }
  stopifnot(all(problem_list_raw$term %in% spec_dx_covariates))

  bmi_raw <- cosmos_read_required_csv(
    data_dir, "bmi_records.csv",
    c("patient_id", "date", "bmi", "valid")
  )
  bmi_raw$patient_id <- as.character(bmi_raw$patient_id)
  bmi_raw$date <- cosmos_parse_date(bmi_raw$date)
  bmi_raw$bmi <- as.numeric(bmi_raw$bmi)
  bmi_raw$valid <- cosmos_parse_logical(bmi_raw$valid)

  endpoint_events_raw <- cosmos_read_required_csv(
    data_dir, "endpoint_events.csv",
    c("patient_id", "endpoint_id", "event_date", "qualifies")
  )
  endpoint_events_raw$patient_id <- as.character(endpoint_events_raw$patient_id)
  endpoint_events_raw$endpoint_id <- as.character(endpoint_events_raw$endpoint_id)
  endpoint_events_raw$event_date <- cosmos_parse_date(endpoint_events_raw$event_date)
  endpoint_events_raw$qualifies <- cosmos_parse_logical(endpoint_events_raw$qualifies)
  stopifnot(all(endpoint_events_raw$endpoint_id %in% endpoint_runs$outcome))

  followup_raw <- cosmos_read_required_csv(
    data_dir, "followup.csv",
    c("patient_id", "death", "last_fact", "administrative_end")
  )
  followup_raw$patient_id <- as.character(followup_raw$patient_id)
  followup_raw$death <- cosmos_parse_date(followup_raw$death)
  followup_raw$last_fact <- cosmos_parse_date(followup_raw$last_fact)
  followup_raw$administrative_end <- cosmos_parse_date(followup_raw$administrative_end)
  stopifnot(!anyDuplicated(followup_raw$patient_id))

  switch_raw <- cosmos_read_required_csv(
    data_dir, "switch_events.csv",
    c("patient_id", "switch_date")
  )
  switch_raw$patient_id <- as.character(switch_raw$patient_id)
  switch_raw$switch_date <- cosmos_parse_date(switch_raw$switch_date)
  stopifnot(!anyDuplicated(switch_raw$patient_id))

  # Step 1: Prior BPH diagnosis within the 40-80 age window (Module 01).
  patients_bph <- candidates_raw[, c("patient_id", "birth_date", "bph_history_verified"), drop = FALSE]
  bph_events <- baseline_events_raw[baseline_events_raw$term == "bph", c("patient_id", "event_date", "qualifying"), drop = FALSE]
  names(bph_events) <- c("patient_id", "bph_date", "qualifying")
  cand_bph <- cosmos_apply_prior_bph(candidates_raw, patients_bph, bph_events)
  cohort <- cand_bph[cand_bph$index_bph_component_pass %in% TRUE, , drop = FALSE]
  rownames(cohort) <- NULL

  # Step 2: Pre-index exclusion classification (Module 02).
  exclusions_sub <- exclusions_raw[exclusions_raw$patient_id %in% cohort$patient_id, , drop = FALSE]
  if (nrow(exclusions_sub)) {
    ex_idx <- cohort$selected_index[match(exclusions_sub$patient_id, cohort$patient_id)]
    ev_class <- cosmos_preindex_exclusion_evidence(exclusions_sub$event_date, ex_idx, exclusions_sub$qualified)
    exclusions_sub$flagged <- ev_class$positive | ev_class$uncertain
  } else {
    exclusions_sub$flagged <- logical(0)
  }
  flagged_ids <- function(concepts) {
    unique(exclusions_sub$patient_id[exclusions_sub$flagged & exclusions_sub$concept %in% concepts])
  }
  base_excl_concepts <- setdiff(spec_exclusions, c("excl_c61", "excl_z907"))
  cohort <- cohort[!cohort$patient_id %in% flagged_ids(base_excl_concepts), , drop = FALSE]
  rownames(cohort) <- NULL

  cohort$excl_c61 <- cohort$patient_id %in% flagged_ids("excl_c61")
  cohort$excl_z907 <- cohort$patient_id %in% flagged_ids("excl_z907")

  # Step 3: Build complete 36-covariate baseline matrix (Module 03).
  bmi_sub <- bmi_raw[bmi_raw$patient_id %in% cohort$patient_id, , drop = FALSE]
  bmi_coded <- cosmos_code_bmi(cohort[, c("patient_id", "selected_index", "history_accepted"), drop = FALSE], bmi_sub)
  demographics <- data.frame(
    patient_id = cohort$patient_id,
    birth_year = as.integer(format(cohort$birth_date, "%Y")),
    race = cohort$race,
    stringsAsFactors = FALSE
  )
  cond_df <- cosmos_build_conditions_table(cohort, baseline_events_raw, baseline_terms)
  baseline_df <- cosmos_baseline_matrix(
    candidates = cohort,
    demographics = demographics,
    conditions = cond_df,
    bmi = bmi_coded,
    terms = baseline_terms,
    timing_unknown_terms = spec_covariates
  )

  # Step 4: Problem-list baseline update (Module 04).
  problem_list_sub <- problem_list_raw[problem_list_raw$patient_id %in% baseline_df$patient_id, , drop = FALSE]
  baseline_df <- cosmos_problem_baseline_update(baseline_df, problem_list_sub, spec_dx_covariates)
  stopifnot(all(all_covariates %in% names(baseline_df)))
  stopifnot(all(stats::complete.cases(baseline_df[, all_covariates, drop = FALSE])))

  # Step 5: Endpoint-specific follow-up, matching, and Cox modeling (Modules 05-09).
  estimates_rows <- list()
  pp_rows_out <- list()
  flow_rows <- list()
  matched_count_rows <- list()
  balance_rows <- list()

  landmark_day <- 183
  cap_days <- 1095.75
  tv_cut <- 183.25

  for (r_idx in seq_len(nrow(endpoint_runs))) {
    run_label <- endpoint_runs$run_label[r_idx]
    outcome <- endpoint_runs$outcome[r_idx]

    # First qualifying endpoint date (Module 06).
    endpoint_events_sub <- endpoint_events_raw[
      endpoint_events_raw$endpoint_id == outcome & endpoint_events_raw$patient_id %in% baseline_df$patient_id,
      c("patient_id", "qualifies", "event_date"),
      drop = FALSE
    ]
    first_ep <- cosmos_first_endpoint(
      candidates = baseline_df[, c("patient_id", "coverage_verified"), drop = FALSE],
      evidence = endpoint_events_sub,
      endpoint_id = outcome
    )

    ep_pool <- baseline_df[first_ep$state != "unknown", , drop = FALSE]
    ep_dates <- first_ep$event_date[match(ep_pool$patient_id, first_ep$patient_id)]
    ep_pool[[outcome]] <- ep_dates

    followup_idx <- match(ep_pool$patient_id, followup_raw$patient_id)
    stopifnot(!anyNA(followup_idx))
    ep_pool$death <- followup_raw$death[followup_idx]
    ep_pool$last_fact <- followup_raw$last_fact[followup_idx]
    ep_pool$administrative_end <- followup_raw$administrative_end[followup_idx]

    # Normalize follow-up and apply day-183 landmark & 3-year cap (Module 07).
    ep_pool <- cosmos_normalize_followup(ep_pool, outcome_col = outcome)
    ep_pool <- cosmos_apply_horizon(ep_pool, landmark_day = landmark_day, cap_days = cap_days)
    ep_pool <- ep_pool[ep_pool$endpoint_followup_eligible %in% TRUE, , drop = FALSE]
    rownames(ep_pool) <- NULL

    primary_flow_counts <- NULL
    if (run_label == "primary_tmz") {
      c61_flag <- ep_pool$excl_c61
      z907_net_flag <- !c61_flag & ep_pool$excl_z907
      elig_flag <- !c61_flag & !z907_net_flag
      primary_flow_counts <- list(
        fin = c(
          new = sum(ep_pool$exposed == 0L),
          c61 = sum(c61_flag & ep_pool$exposed == 0L),
          z907 = sum(z907_net_flag & ep_pool$exposed == 0L),
          elig = sum(elig_flag & ep_pool$exposed == 0L)
        ),
        dut = c(
          new = sum(ep_pool$exposed == 1L),
          c61 = sum(c61_flag & ep_pool$exposed == 1L),
          z907 = sum(z907_net_flag & ep_pool$exposed == 1L),
          elig = sum(elig_flag & ep_pool$exposed == 1L)
        )
      )
    }

    ep_elig <- ep_pool[!ep_pool$excl_c61 & !ep_pool$excl_z907, , drop = FALSE]
    ep_elig <- ep_elig[order(ep_elig$patient_id), , drop = FALSE]
    rownames(ep_elig) <- NULL

    # Propensity-score estimation and 1:20 matching (Module 05).
    match_covs <- all_covariates[vapply(all_covariates, function(v) length(unique(ep_elig[[v]])) > 1L, logical(1))]
    ps <- cosmos_estimate_propensity(ep_elig, match_covs)
    matched <- cosmos_match_1to20(ep_elig, match_covs, ps, caliper_sd = 0.1, seed = 20260919L)

    matched_assign <- matched$assignment
    n_dut_matched <- sum(matched_assign$exposed == 1L)
    n_fin_matched <- sum(matched_assign$exposed == 0L)
    matched_count_rows[[length(matched_count_rows) + 1L]] <- data.frame(
      run_label = run_label,
      n_dut = cosmos_mask_count(n_dut_matched),
      n_fin = cosmos_mask_count(n_fin_matched),
      achieved_ratio = round(matched$achieved_ratio, 3),
      stringsAsFactors = FALSE
    )

    if (run_label == "primary_tmz") {
      fin_flow <- cosmos_mask_flow_arm(
        primary_flow_counts$fin[["new"]], primary_flow_counts$fin[["c61"]],
        primary_flow_counts$fin[["z907"]], primary_flow_counts$fin[["elig"]], n_fin_matched
      )
      dut_flow <- cosmos_mask_flow_arm(
        primary_flow_counts$dut[["new"]], primary_flow_counts$dut[["c61"]],
        primary_flow_counts$dut[["z907"]], primary_flow_counts$dut[["elig"]], n_dut_matched
      )
      for (step_name in names(fin_flow)) {
        flow_rows[[length(flow_rows) + 1L]] <- data.frame(
          step = step_name,
          fin = fin_flow[[step_name]],
          dut = dut_flow[[step_name]],
          stringsAsFactors = FALSE
        )
      }

      match_idx <- match(matched_assign$patient_id, ep_elig$patient_id)
      matched_covs_df <- ep_elig[match_idx, , drop = FALSE]
      matched_covs_df$weight <- matched_assign$weight
      bal <- matched$balance
      fin_idx <- matched_assign$exposed == 0L
      dut_idx <- matched_assign$exposed == 1L
      for (v in all_covariates) {
        smd_un <- if (v %in% rownames(bal)) round(as.numeric(bal[v, "Diff.Un"]), 3) else 0
        smd_adj <- if (v %in% rownames(bal)) round(as.numeric(bal[v, "Diff.Adj"]), 3) else 0
        if (v == "age") {
          fin_cell <- sprintf("%.2f~%.2f", stats::weighted.mean(matched_covs_df$age[fin_idx], matched_covs_df$weight[fin_idx]),
                              cosmos_weighted_sd(matched_covs_df$age[fin_idx], matched_covs_df$weight[fin_idx]))
          dut_cell <- sprintf("%.2f~%.2f", mean(matched_covs_df$age[dut_idx]), stats::sd(matched_covs_df$age[dut_idx]))
          v_type <- "continuous"
        } else {
          fin_cell <- cosmos_format_binary_cell(matched_covs_df[[v]][fin_idx], matched_covs_df$weight[fin_idx])
          dut_cell <- cosmos_format_binary_cell(matched_covs_df[[v]][dut_idx])
          v_type <- "binary"
        }
        balance_rows[[length(balance_rows) + 1L]] <- data.frame(
          variable = v,
          type = v_type,
          fin = fin_cell,
          dut = dut_cell,
          smd_before = smd_un,
          smd_after = smd_adj,
          stringsAsFactors = FALSE
        )
      }
    }

    # ITT cluster-robust Cox model (Module 08).
    outcome_idx <- match(matched_assign$patient_id, ep_elig$patient_id)
    d_matched <- data.frame(
      patient_id = matched_assign$patient_id,
      exposed = as.integer(matched_assign$exposed),
      subclass = matched_assign$subclass,
      weight = as.numeric(matched_assign$weight),
      risk_days = as.numeric(ep_elig$risk_days[outcome_idx]),
      event = as.integer(ep_elig$event[outcome_idx]),
      stringsAsFactors = FALSE
    )
    itt_fit <- cosmos_fit_itt_cox(d_matched, cap_days_from_index = cap_days, landmark_day = landmark_day)
    itt_ev_dut <- as.numeric(itt_fit$event_counts[["dut"]])
    itt_ev_fin <- as.numeric(itt_fit$event_counts[["fin"]])
    itt_ne_dut <- as.numeric(itt_fit$non_event_counts[["dut"]])
    itt_ne_fin <- as.numeric(itt_fit$non_event_counts[["fin"]])

    estimates_rows[[length(estimates_rows) + 1L]] <- data.frame(
      run_label = run_label,
      outcome = outcome,
      model = "itt_cox",
      estimate = if (identical(itt_fit$status, "COMPLETE")) round(itt_fit$hr, 3) else NA_real_,
      lcl = if (identical(itt_fit$status, "COMPLETE")) round(itt_fit$ci95[1], 3) else NA_real_,
      ucl = if (identical(itt_fit$status, "COMPLETE")) round(itt_fit$ci95[2], 3) else NA_real_,
      events_dut = cosmos_mask_itt_event(itt_ev_dut, itt_ne_dut),
      events_fin = cosmos_mask_itt_event(itt_ev_fin, itt_ne_fin),
      stringsAsFactors = FALSE
    )

    # Time-varying year-1 Cox and per-protocol IPCW/unweighted sensitivities for primary_tmz.
    if (run_label == "primary_tmz") {
      tv_fit <- cosmos_timevarying_cox(d_matched, cut = tv_cut, cap_days_from_index = cap_days, landmark_day = landmark_day)
      tv_specs <- list(
        list(model = "itt_cox_days183_365", slot = "year1", col = "year1"),
        list(model = "itt_cox_after_year1", slot = "after_year1", col = "after")
      )
      for (sp in tv_specs) {
        sub_dut <- as.numeric(tv_fit$event_counts["dut", sp$col])
        sub_fin <- as.numeric(tv_fit$event_counts["fin", sp$col])
        ok <- identical(tv_fit$status, "COMPLETE")
        estimates_rows[[length(estimates_rows) + 1L]] <- data.frame(
          run_label = run_label,
          outcome = outcome,
          model = sp$model,
          estimate = if (ok) round(tv_fit[[sp$slot]]$hr, 3) else NA_real_,
          lcl = if (ok) round(tv_fit[[sp$slot]]$ci95[1], 3) else NA_real_,
          ucl = if (ok) round(tv_fit[[sp$slot]]$ci95[2], 3) else NA_real_,
          events_dut = cosmos_mask_subcount(sub_dut, itt_ev_dut),
          events_fin = cosmos_mask_subcount(sub_fin, itt_ev_fin),
          stringsAsFactors = FALSE
        )
      }

      # Per-protocol switch-censored follow-up on the primary matched cohort (Modules 07 & 09).
      itt_outcomes <- ep_elig[outcome_idx, c("patient_id", "exposed", "selected_index", outcome, "death", "last_fact", "administrative_end",
                                             "outcome_day", "censor_day", "endpoint_followup_eligible", "exit_day", "risk_days", "event"), drop = FALSE]
      rownames(itt_outcomes) <- NULL

      pp_base <- itt_outcomes[, c("patient_id", "exposed", "selected_index", outcome, "death", "last_fact", "administrative_end"), drop = FALSE]
      switch_dates <- switch_raw$switch_date[match(pp_base$patient_id, switch_raw$patient_id)]
      pre_landmark_switch <- !is.na(switch_dates) & switch_dates > pp_base$selected_index & switch_dates < (pp_base$selected_index + as.integer(landmark_day))
      stopifnot(!any(pre_landmark_switch))
      post_landmark_switch <- !is.na(switch_dates) & switch_dates >= (pp_base$selected_index + as.integer(landmark_day))
      pp_base$last_fact[post_landmark_switch] <- pmin(pp_base$last_fact[post_landmark_switch], switch_dates[post_landmark_switch])

      pp_outcomes <- cosmos_normalize_followup(pp_base, outcome_col = outcome)
      pp_outcomes <- cosmos_apply_horizon(pp_outcomes, landmark_day = landmark_day, cap_days = cap_days)

      pp_matched_df <- data.frame(
        patient_id = matched_assign$patient_id,
        exposed = as.integer(matched_assign$exposed),
        subclass = matched_assign$subclass,
        weight = as.numeric(matched_assign$weight),
        risk_days = as.numeric(pp_outcomes$risk_days),
        event = as.integer(pp_outcomes$event),
        stringsAsFactors = FALSE
      )
      baseline_cov_mat <- ep_elig[outcome_idx, all_covariates, drop = FALSE]
      rownames(baseline_cov_mat) <- NULL

      pp_data <- cosmos_pp_assemble_data(pp_matched_df, pp_outcomes, itt_outcomes, baseline_cov_mat)
      pp_ev_dut <- sum(pp_data$event[pp_data$exposed == 1L])
      pp_ev_fin <- sum(pp_data$event[pp_data$exposed == 0L])
      pp_has_events <- (pp_ev_dut > 0L) && (pp_ev_fin > 0L)

      pp_unweighted_rows <- cosmos_pp_unweighted_rows(pp_data, width = 30L)
      pp_unweighted_fit <- if (pp_has_events) cosmos_fit_per_protocol_cox(pp_unweighted_rows) else list(status = "NO_EVENTS_IN_ARM")

      ipcw_res <- cosmos_pp_ipcw_weights(pp_data, covariates = match_covs, width = 30L, trunc = c(0.01, 0.99))
      pp_ipcw_fit <- if (pp_has_events) cosmos_fit_per_protocol_cox(ipcw_res$rows) else list(status = "NO_EVENTS_IN_ARM")

      for (pp_spec in list(
        list(model = "pp_unweighted", fit = pp_unweighted_fit),
        list(model = "pp_ipcw", fit = pp_ipcw_fit)
      )) {
        ok <- identical(pp_spec$fit$status, "COMPLETE")
        pp_rows_out[[length(pp_rows_out) + 1L]] <- data.frame(
          model = pp_spec$model,
          estimate = if (ok) round(pp_spec$fit$hr, 3) else NA_real_,
          lcl = if (ok) round(pp_spec$fit$ci95[1], 3) else NA_real_,
          ucl = if (ok) round(pp_spec$fit$ci95[2], 3) else NA_real_,
          events_dut = cosmos_mask_subcount(pp_ev_dut, itt_ev_dut),
          events_fin = cosmos_mask_subcount(pp_ev_fin, itt_ev_fin),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  # Write all 5 disclosure-screened aggregate CSVs.
  utils::write.csv(do.call(rbind, estimates_rows), file.path(out_dir, "cosmos_estimates.csv"), row.names = FALSE, quote = FALSE)
  utils::write.csv(do.call(rbind, pp_rows_out), file.path(out_dir, "cosmos_per_protocol_tmz.csv"), row.names = FALSE, quote = FALSE)
  utils::write.csv(do.call(rbind, flow_rows), file.path(out_dir, "cosmos_cohort_flow.csv"), row.names = FALSE, quote = FALSE)
  utils::write.csv(do.call(rbind, matched_count_rows), file.path(out_dir, "cosmos_matched_counts.csv"), row.names = FALSE, quote = FALSE)
  utils::write.csv(do.call(rbind, balance_rows), file.path(out_dir, "cosmos_baseline_balance.csv"), row.names = FALSE, quote = FALSE)

  message(sprintf("Cosmos analysis complete. Aggregate CSVs written to: %s", out_dir))
  invisible(out_dir)
}

if (sys.nframe() == 0L) {
  cosmos_run_pipeline()
}
