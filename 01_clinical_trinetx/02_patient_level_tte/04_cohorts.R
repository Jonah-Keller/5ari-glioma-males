# Construct principal active-comparator and new-user target-trial cohorts
# (dutasteride vs finasteride) from TriNetX analysis marts -> marts/cohorts.parquet.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)[1])), "tnx_paths.R"))
tee <- report("04_cohorts")

patients <- tnx_query("SELECT ds, patient_id, yob, death_yyyymm, last_fact, dataset_created FROM %s
                       WHERE ds = 'bph_5ari'", tnx_mart_sql("mart_patient"))
concepts <- tnx_query("SELECT ds, patient_id, concept, first_date FROM %s
                       WHERE ds = 'bph_5ari' AND concept IN ('bph','dutasteride','finasteride','testosterone')", tnx_mart_sql("mart_concept"))
concepts_wide <- dcast(concepts, ds + patient_id ~ concept, value.var = "first_date")
for (v in c("bph", "dutasteride", "finasteride", "testosterone")) {
  if (!v %in% names(concepts_wide)) concepts_wide[, (v) := as.Date(NA)]
}
patient_records <- merge(patients, concepts_wide, by = c("ds", "patient_id"), all.x = TRUE)
for (v in c("bph", "dutasteride", "finasteride", "testosterone", "last_fact", "dataset_created")) {
  set(patient_records, j = v, value = as.Date(patient_records[[v]]))
}

tee("patients: ", format(nrow(patient_records), big.mark = ","), " in bph_5ari")
tee("patients with any testosterone record: ", sum(!is.na(patient_records$testosterone)))
tee("patients without BPH date: ", sum(is.na(patient_records$bph)))
tee("patients missing year of birth: ", sum(is.na(patient_records$yob)))

has_enc_between <- function(dt, lo_days, hi_days) {
  tnx_register("tmp_idx", dt[, .(ds, patient_id, index = as.character(index))])
  hit <- tnx_query("SELECT DISTINCT t.ds, t.patient_id FROM tmp_idx t
                    JOIN %s e ON e.ds = t.ds AND e.patient_id = t.patient_id
                    WHERE e.d BETWEEN CAST(t.index AS DATE) + INTERVAL (%d) DAY AND CAST(t.index AS DATE) + INTERVAL (%d) DAY",
                   tnx_mart_sql("mart_encounter"), lo_days, hi_days)
  paste(dt$ds, dt$patient_id) %chin% paste(hit$ds, hit$patient_id)
}

build_cohort_arm <- function(id, design, base, index_expr, keep_expr) {
  d <- base[eval(keep_expr)]
  d[, index := eval(index_expr)]
  d <- d[!is.na(index)]
  n_pre_testo <- sum(!is.na(d$testosterone) & d$testosterone < d$index)
  d <- d[is.na(testosterone) | testosterone >= index]
  tee(sprintf("  [%s/%s] pre-index testosterone removed: %d", design, id, n_pre_testo))
  d[, `:=`(cohort = id, design = design)]
  d[]
}

# Principal active-comparator cohorts (opposite 5-ARI absent; index = later of BPH and 5-ARI)
cohorts <- rbindlist(list(
  build_cohort_arm("dutasteride", "principal", patient_records, quote(pmax(bph, dutasteride)), quote(!is.na(dutasteride) & is.na(finasteride))),
  build_cohort_arm("finasteride", "principal", patient_records, quote(pmax(bph, finasteride)), quote(!is.na(finasteride) & is.na(dutasteride)))
), use.names = TRUE, fill = TRUE)

# Target-trial emulation cohort (first 5-ARI after prior BPH, prior encounter 365-730 d, age 40-80)
tt_arms <- list()
for (arm in c("dutasteride", "finasteride")) {
  x <- if (arm == "dutasteride") {
    build_cohort_arm(arm, "target_trial", copy(patient_records), quote(dutasteride), quote(!is.na(dutasteride) & (is.na(finasteride) | dutasteride < finasteride)))
  } else {
    build_cohort_arm(arm, "target_trial", copy(patient_records), quote(finasteride), quote(!is.na(finasteride) & (is.na(dutasteride) | finasteride < dutasteride)))
  }
  x <- x[!is.na(bph) & bph < index]
  x <- x[has_enc_between(x, -730L, -365L)]
  x <- x[!is.na(yob) & between(as.integer(format(index, "%Y")) - yob, 40L, 80L)]
  tt_arms[[arm]] <- x
}
cohorts <- rbind(cohorts, rbindlist(tt_arms, fill = TRUE), fill = TRUE)

# Exclude index dates more than 20 years before dataset creation and missing birth years
n0 <- nrow(cohorts)
cohorts <- cohorts[index >= dataset_created - 20 * 365.25]
tee("index >20 y before dataset creation, removed: ", n0 - nrow(cohorts))
cohorts <- cohorts[!is.na(yob)]
cohorts[, age := as.integer(format(index, "%Y")) - yob]

cohort_summary <- cohorts[, .(n = .N, age_mean = round(mean(age), 1)), by = .(design, cohort)]
setorder(cohort_summary, design, cohort)
tee(""); tee("COHORTS")
tee(paste(capture.output(print(cohort_summary, nrows = 20)), collapse = "\n"))

out <- cohorts[, .(ds, patient_id, cohort, design, index, age, death_yyyymm,
                   last_fact, dataset_created, dutasteride, finasteride)]
tnx_register("cohorts_out", out[, lapply(.SD, function(x) if (inherits(x, "Date")) as.character(x) else x)])
dbExecute(.con, sprintf("COPY (SELECT * FROM cohorts_out) TO '%s' (FORMAT PARQUET, COMPRESSION ZSTD)",
                        file.path(MART, "cohorts.parquet")))
tee(""); tee("wrote marts/cohorts.parquet: ", format(nrow(out), big.mark = ","), " rows")
