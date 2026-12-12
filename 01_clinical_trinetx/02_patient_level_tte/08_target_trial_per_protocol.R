# Target-trial emulation ITT and per-protocol IPCW contrasts at 1:1, 1:2, and 1:4
# matching ratios (Supplementary Table 8 Panels B & D; Figure 1b).
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)[1]))
source(file.path(here, "tnx_paths.R"))
source(file.path(here, "tte_helpers.R"))
source(file.path(here, "per_protocol_helpers.R"))

OUT <- tte_out_dir()

RATIOS <- c(1L, 2L, 4L)
TARGET_COMPARISON <- list(id = "dut_vs_fin", design = "target_trial", exp = "dutasteride", ref = "finasteride")

outcomes <- tnx_query("SELECT * FROM read_parquet('%s/outcome.parquet') WHERE def = 'tmz' AND design = 'target_trial'", MART)
outcomes[, index := as.Date(index)]
analysis_data <- assemble_covariates(outcomes)
switch_dates <- tnx_query("SELECT ds, patient_id, cohort, index, dutasteride AS dutasteride_first, finasteride AS finasteride_first
                           FROM read_parquet('%s/cohorts.parquet') WHERE design = 'target_trial'", MART)
switch_dates[, `:=`(index = as.Date(index), dutasteride_first = as.Date(dutasteride_first), finasteride_first = as.Date(finasteride_first))]
stopifnot(!anyDuplicated(switch_dates[, .(ds, patient_id)]))

d <- analysis_data[cohort %chin% c(TARGET_COMPARISON$exp, TARGET_COMPARISON$ref)]
n0 <- nrow(d)
d <- merge(d, switch_dates, by = c("ds", "patient_id", "cohort", "index"), all.x = TRUE)
stopifnot(nrow(d) == n0, all(!is.na(d[cohort == TARGET_COMPARISON$exp, dutasteride_first])),
          all(!is.na(d[cohort == TARGET_COMPARISON$ref, finasteride_first])))
d[, `:=`(exposed = as.integer(cohort == TARGET_COMPARISON$exp), dev_day = pp_deviation_day(d))]

# 180-day intervals to per-protocol exit with time-varying conditions and 365-day encounter count
tv_intervals <- tnx_attempt({
  iv_all <- pp_intervals(pp_censor(d))
  iv_all <- merge(iv_all, d[, .(ds, patient_id, index)], by = c("ds", "patient_id"))
  tnx_register("pp_iv", unique(iv_all[, .(ds, patient_id, at = as.character(index + tstart))]))
  cv_t <- tnx_query("SELECT DISTINCT i.ds, i.patient_id, i.at, c.concept FROM pp_iv i JOIN %s c
                     ON c.ds = i.ds AND c.patient_id = i.patient_id
                     WHERE c.first_date <= CAST(i.at AS DATE) AND c.concept IN (%s)",
                    tnx_mart_sql("mart_concept"), paste(sprintf("'%s'", CLINICAL_COVS), collapse = ","))
  enc <- tnx_query("SELECT i.ds, i.patient_id, i.at, count(DISTINCT e.d) AS n_enc FROM pp_iv i JOIN %s e
                    ON e.ds = i.ds AND e.patient_id = i.patient_id
                   AND e.d > CAST(i.at AS DATE) - 365 AND e.d <= CAST(i.at AS DATE) GROUP BY 1, 2, 3",
                   tnx_mart_sql("mart_encounter"))
  iv_all[, at := as.character(index + tstart)]
  if (nrow(cv_t)) {
    cv_t[, v := 1L]
    tv_cov_wide <- dcast(cv_t, ds + patient_id + at ~ concept, value.var = "v", fill = 0L)
    setnames(tv_cov_wide, setdiff(names(tv_cov_wide), c("ds", "patient_id", "at")), paste0("tv_", setdiff(names(tv_cov_wide), c("ds", "patient_id", "at"))))
    iv_all <- merge(iv_all, tv_cov_wide, by = c("ds", "patient_id", "at"), all.x = TRUE)
  }
  iv_all <- merge(iv_all, enc, by = c("ds", "patient_id", "at"), all.x = TRUE)
  for (v in c(paste0("tv_", CLINICAL_COVS), "n_enc")) {
    if (!v %in% names(iv_all)) iv_all[, (v) := 0L]
    iv_all[is.na(get(v)), (v) := 0L]
  }
  iv_all[, log_enc365 := log1p(n_enc)][, c("at", "n_enc", "index") := NULL]
  iv_all
})
TV_COVS <- c(paste0("tv_", CLINICAL_COVS), "log_enc365")

est <- list(); desc <- list()
for (k in RATIOS) {
  cat(sprintf("%s 1:%d\n", TARGET_COMPARISON$id, k))
  md <- NULL
  itt <- tte_fit(copy(d), BASELINE_COVS, ratio = k, post_match_fn = function(m) { md <<- m; m })
  itt[, contrast := "ITT"]
  rows <- list(itt)
  if (!is.null(md) && nrow(md)) {
    pp <- pp_censor(md)
    cnt <- tte_counts(pp)
    pp_naive_row <- tte_row(); pp_naive_row[, names(cnt) := cnt]; pp_naive_row[, contrast := "PP-naive"]
    pp_naive_est <- tnx_attempt(tte_cox(pp[t_days > 0], weighted = k > 1L))
    if (!is.null(pp_naive_est)) pp_naive_row[, names(pp_naive_est) := pp_naive_est]

    pp_ipcw_row <- copy(pp_naive_row)[, contrast := "PP-IPCW"]
    cv <- setdiff(BASELINE_COVS, separating_covariates(pp, BASELINE_COVS))
    ipcw_rows <- tnx_attempt(pp_ipcw(pp, cv))
    pp_ipcw_est <- if (!is.null(ipcw_rows)) tnx_attempt(pp_cox_ipcw(ipcw_rows)) else NULL
    if (!is.null(pp_ipcw_est)) pp_ipcw_row[, names(pp_ipcw_est) := pp_ipcw_est] else pp_ipcw_row[, `:=`(
      hr = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, ph_p = NA_real_)]

    pp_ipcw_tv_row <- copy(pp_naive_row)[, contrast := "PP-IPCW-TV"]
    ipcw_tv_rows <- if (!is.null(tv_intervals)) tnx_attempt(
      pp_ipcw_tv(merge(tv_intervals, md[, c("ds", "patient_id", "exposed", "subclass", "weights", cv), with = FALSE],
                       by = c("ds", "patient_id")), cv, TV_COVS)) else NULL
    pp_ipcw_tv_est <- if (!is.null(ipcw_tv_rows)) tnx_attempt(pp_cox_ipcw(ipcw_tv_rows)) else NULL
    if (!is.null(pp_ipcw_tv_est)) pp_ipcw_tv_row[, names(pp_ipcw_tv_est) := pp_ipcw_tv_est] else pp_ipcw_tv_row[, `:=`(
      hr = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, ph_p = NA_real_)]

    rows <- c(rows, list(pp_naive_row, pp_ipcw_row, pp_ipcw_tv_row))
    if (k %in% c(1L, 4L)) desc[[length(desc) + 1L]] <- pp_describe(md, pp)[, ratio_target := k]
  }
  for (r in rows) r[, ratio_target := k]
  est <- c(est, rows)
}

pp_results <- rbindlist(est, fill = TRUE)
pp_results[, contrast := factor(contrast, c("PP-IPCW", "PP-IPCW-TV", "PP-naive", "ITT"))]
setorder(pp_results, ratio_target, contrast); pp_results[, contrast := as.character(contrast)]
pp_results <- pp_results[, c("contrast", "ratio_target", "n_exp", "n_ref", "ev_exp", "ev_ref",
                             "hr", "lo", "hi", "p", "ph_p"), with = FALSE]

pp_results[, `:=`(ev_exp_chr = as.character(ev_exp), ev_ref_chr = as.character(ev_ref))]
for (k in unique(pp_results$ratio_target)) {
  itt_row <- pp_results[ratio_target == k & contrast == "ITT"]
  if (nrow(itt_row) != 1L) next
  itt_exp <- as.integer(itt_row$ev_exp); itt_ref <- as.integer(itt_row$ev_ref)
  for (i in which(pp_results$ratio_target == k & pp_results$contrast != "ITT")) {
    d_exp <- abs(itt_exp - as.integer(pp_results$ev_exp[i]))
    d_ref <- abs(itt_ref - as.integer(pp_results$ev_ref[i]))
    if (!is.na(d_exp) && d_exp >= 1L && d_exp <= 9L) pp_results[i, ev_exp_chr := "<10 fewer than ITT"]
    if (!is.na(d_ref) && d_ref >= 1L && d_ref <= 9L) pp_results[i, ev_ref_chr := "<10 fewer than ITT"]
  }
}
pp_results[, `:=`(ev_exp = ev_exp_chr, ev_ref = ev_ref_chr)][, c("ev_exp_chr", "ev_ref_chr") := NULL]
tte_write(pp_results, "per_protocol.csv", OUT)

switching_summary <- rbindlist(desc)[, arm := fifelse(exposed == 1L, "dutasteride initiators", "finasteride initiators")]
tte_write(switching_summary[, .(ratio_target, arm, n, n_deviators, py_itt, py_pp)],
          "per_protocol_switching.csv", OUT)
cat(sprintf("08 done: %d estimate rows written\n", nrow(pp_results)))
