# Ascertain temozolomide (primary) and temozolomide-or-C71 (sensitivity) outcomes
# over the day 183-5,475 landmark window -> marts/outcome.parquet.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)[1])), "tnx_paths.R"))
tee <- report("05_outcome")

cohorts <- tnx_query("SELECT * FROM read_parquet('%s/cohorts.parquet')", MART)
for (v in c("index", "last_fact", "dataset_created")) set(cohorts, j = v, value = as.Date(cohorts[[v]]))
cohorts[, death := as.Date(NA)]
cohorts[!is.na(death_yyyymm), death := {
  dy <- as.integer(death_yyyymm)
  yr <- dy %/% 100L
  mo <- dy %% 100L
  ny <- yr + as.integer(mo == 12L)
  nm <- ifelse(mo == 12L, 1L, mo + 1L)
  as.Date(sprintf("%04d%02d01", ny, nm), "%Y%m%d") - 1L
}]

outcome_concepts <- tnx_query("SELECT ds, patient_id, concept, first_date FROM %s
                               WHERE concept IN ('temozolomide','tmz_hcpcs','glioma_malig')", tnx_mart_sql("mart_concept"))
outcome_concepts[, first_date := as.Date(first_date)]
first_concept_date <- function(concepts) outcome_concepts[concept %chin% concepts, .(d = min(first_date)), by = .(ds, patient_id)]
TMZ <- first_concept_date(c("temozolomide", "tmz_hcpcs")); setnames(TMZ, "d", "tmz")
C71 <- first_concept_date("glioma_malig");                 setnames(C71, "d", "c71")
for (x in list(TMZ, C71)) cohorts <- merge(cohorts, x, by = c("ds", "patient_id"), all.x = TRUE)

OUTCOME_DEFS <- c("tmz", "tmz_or_c71")
event_date <- function(dt, def) switch(def,
  tmz = dt$tmz,
  tmz_or_c71 = pmin(dt$c71, dt$tmz, na.rm = TRUE))

d <- copy(cohorts)
d[, cens := pmin(last_fact, index + CAP, dataset_created, na.rm = TRUE)]
d[!is.na(death) & death < cens, cens := death]
d[, fu_all := as.integer(cens - index)]
d <- d[fu_all >= LAG]

out <- list()
for (def in OUTCOME_DEFS) {
  d_def <- if (def == "tmz_or_c71") d[design == "principal"] else d
  ev <- event_date(d_def, def)
  keep <- is.na(ev) | ev >= d_def$index + LAG
  dd <- d_def[keep]; ev <- ev[keep]
  inwin <- !is.na(ev) & ev <= dd$cens
  dd[, `:=`(event     = as.integer(inwin),
            t_days    = fifelse(inwin, as.integer(ev - dd$index), fu_all),
            def       = def,
            cens_days = fu_all)]
  dd[, risk_days := landmark_days(t_days, LAG)]
  out[[def]] <- dd[t_days > 0, .(ds, patient_id, cohort, design, def, index, age,
                                 t_days, risk_days, cens_days, event)]
}
outcomes <- rbindlist(out)

incidence_rates <- outcomes[, .(n = .N, events = sum(event), person_years = sum(risk_days) / 365.25,
                                median_fu_yr = round(median(risk_days) / 365.25, 2),
                                mean_fu_yr = round(mean(risk_days) / 365.25, 2)), by = .(design, cohort, def)]
incidence_rates[, rate_per_100k := round(1e5 * events / person_years, 1)]
setorder(incidence_rates, design, def, cohort)
tee("INCIDENCE RATES (last-recorded-fact censoring)")
tee(paste(capture.output(print(incidence_rates, nrows = 40)), collapse = "\n"))

tnx_register("outcomes_out", outcomes[, lapply(.SD, function(x) if (inherits(x, "Date")) as.character(x) else x)])
dbExecute(.con, sprintf("COPY (SELECT * FROM outcomes_out) TO '%s' (FORMAT PARQUET, COMPRESSION ZSTD)",
                        file.path(MART, "outcome.parquet")))
tee(""); tee("wrote marts/outcome.parquet: ", format(nrow(outcomes), big.mark = ","), " rows")
