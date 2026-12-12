# Shared matching, landmark, and covariate-assembly helpers for the target-trial pipeline.

tnx_match <- function(formula, data, ...) {
  data <- data[order(data$ds, data$patient_id), , drop = FALSE]
  old <- if (exists(".Random.seed", .GlobalEnv)) get(".Random.seed", .GlobalEnv) else NULL
  on.exit(if (is.null(old)) rm(".Random.seed", envir = .GlobalEnv) else
            assign(".Random.seed", old, .GlobalEnv))
  set.seed(20260919L)
  MatchIt::matchit(formula, data = data, ...)
}

landmark_days <- function(exit_days, landmark = 183L) {
  pmax(0, exit_days - landmark + 1L)
}

tnx_attempt <- function(expr) {
  value <- tryCatch(
    suppressWarnings(eval(substitute(expr), parent.frame())),
    error = function(e) structure(list(), class = "tnx_failure")
  )
  if (inherits(value, "tnx_failure")) return(NULL)
  if (is.list(value) && "hr" %in% names(value) &&
      any(!is.finite(unlist(as.list(value)[intersect(c("hr", "lo", "hi"), names(value))])))) {
    return(NULL)
  }
  value
}

dated_concept_sql <- function(volume, dictionary_table = "window_dictionary") {
  stopifnot(grepl("^[a-z_]+$", dictionary_table))
  volume <- gsub("'", "''", volume, fixed = TRUE)
  sprintf(
    "SELECT 'bph_5ari' AS ds, t.patient_id, c.concept, try_strptime(NULLIF(t.date,''),'%%Y%%m%%d')::DATE AS d FROM read_parquet('%s/parquet/bph_5ari/diagnosis.parquet') t JOIN (SELECT DISTINCT concept, system, match, pattern FROM %s WHERE tbl='diagnosis') c ON t.code_system=c.system AND ((c.match='exact' AND t.code=c.pattern) OR (c.match='prefix' AND starts_with(t.code,c.pattern)))",
    volume, dictionary_table)
}

CLINICAL_COVS <- c("hypertension", "t2dm", "ckd", "depression", "nicotine", "alcohol", "allergic_rhin",
                   "asthma", "atopic_derm", "prior_irrad", "hx_malignancy", "tamsulosin", "prazosin")
BASELINE_COVS <- c("age", "race_white", "race_black", "race_asian", "bmi_25_30", "bmi_30", "bmi_missing", CLINICAL_COVS)

separating_covariates <- function(d, cv) cv[vapply(cv, function(v) {
  x <- d[[v]]; if (length(unique(x)) < 2L) return(TRUE)
  e <- x[d$exposed == 1L]; r <- x[d$exposed == 0L]
  if (!length(e) || !length(r)) return(TRUE)
  min(e) > max(r) || max(e) < min(r)
}, logical(1))]

assemble_covariates <- function(outcomes, clinical_covs = CLINICAL_COVS) {
  tnx_register("cov_idx", unique(outcomes[, .(ds, patient_id, cohort, design, index = as.character(index))]))
  cov_events <- tnx_query("SELECT i.ds, i.patient_id, i.cohort, i.design, c.concept FROM cov_idx i JOIN %s c
                           ON c.ds = i.ds AND c.patient_id = i.patient_id WHERE c.first_date < CAST(i.index AS DATE) AND c.concept IN (%s)",
                          tnx_mart_sql("mart_concept"), paste(sprintf("'%s'", clinical_covs), collapse = ","))
  cov_events[, v := 1L]
  cov_wide <- dcast(cov_events, ds + patient_id + cohort + design ~ concept, value.var = "v", fill = 0L)
  for (v in clinical_covs) if (!v %in% names(cov_wide)) cov_wide[, (v) := 0L]
  BMI <- tnx_query("SELECT i.ds, i.patient_id, i.cohort, i.design,
                           arg_max(b.bmi, struct_pack(d := b.d, bmi := b.bmi)) AS bmi
                    FROM cov_idx i JOIN %s b
                      ON b.ds = i.ds AND b.patient_id = i.patient_id
                    WHERE b.d < CAST(i.index AS DATE)
                    GROUP BY 1,2,3,4",
                   tnx_mart_sql("mart_bmi"))
  patient_race <- tnx_query("SELECT ds, patient_id, race FROM %s", tnx_mart_sql("mart_patient"))
  merged <- merge(outcomes, cov_wide[, c("ds", "patient_id", "cohort", "design", clinical_covs), with = FALSE],
                  by = c("ds", "patient_id", "cohort", "design"), all.x = TRUE)
  merged <- merge(merged, BMI, by = c("ds", "patient_id", "cohort", "design"), all.x = TRUE)
  merged <- merge(merged, patient_race, by = c("ds", "patient_id"), all.x = TRUE)
  for (v in clinical_covs) merged[is.na(get(v)), (v) := 0L]
  merged[, `:=`(race_white  = as.integer(!is.na(race) & race == "White"),
                race_black  = as.integer(!is.na(race) & race == "Black or African American"),
                race_asian  = as.integer(!is.na(race) & race == "Asian"),
                bmi_25_30   = as.integer(!is.na(bmi) & bmi >= 25 & bmi < 30),
                bmi_30      = as.integer(!is.na(bmi) & bmi >= 30),
                bmi_missing = as.integer(is.na(bmi)))]
  merged[]
}
