# Patient-level sensitivity analyses (ST3 D-E and ST8 E): empirical calibration,
# calendar era, delayed landmarks, >=2 BPH dates, and 1:4 negative-control cancers.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)[1])), "tnx_paths.R"))
source(file.path(.tnx_dir, "tte_helpers.R"))
suppressPackageStartupMessages({ library(survival); library(MatchIt); library(EmpiricalCalibration) })
tee <- report("07_sensitivities")
set.seed(20260919L)

outcomes <- tnx_query("SELECT * FROM read_parquet('%s/outcome.parquet') WHERE def = 'tmz'", MART)
outcomes[, index := as.Date(index)]
analysis_data <- assemble_covariates(outcomes)
analysis_data[, index_year := as.integer(format(index, "%Y"))]

match_pair_raw <- function(design_name, exp, ref, extra = character(0), sub = NULL, ratio = 1L) {
  d <- analysis_data[design == design_name & cohort %chin% c(exp, ref)]
  if (!is.null(sub)) d <- d[eval(sub)]
  d[, exposed := as.integer(cohort == exp)]
  cv <- setdiff(c(BASELINE_COVS, extra), separating_covariates(d, c(BASELINE_COVS, extra)))
  m <- tnx_match(as.formula(paste("exposed ~", paste(cv, collapse = " + "))), data = as.data.frame(d),
                 method = "nearest", distance = "glm", link = "linear.logit", caliper = 0.1, std.caliper = TRUE,
                 ratio = ratio, replace = FALSE, m.order = "random")
  as.data.table(match.data(m))
}

match_pair <- function(design_name, exp, ref, extra = character(0), sub = NULL, ratio = 1L) {
  value <- tnx_attempt(match_pair_raw(design_name, exp, ref, extra, sub, ratio))
  if (!is.null(value)) return(value)
  empty <- copy(analysis_data[0]); empty[, `:=`(exposed = integer(), subclass = character(), weights = numeric())]; empty
}

cox_hr <- function(md, t = "t_days", e = "event", weighted = FALSE) {
  empty <- list(hr = NA_real_, lo = NA_real_, hi = NA_real_, se = NA_real_, p = NA_real_, ph_p = NA_real_,
                ev_exp = sum(md[[e]][md$exposed == 1L]), ev_ref = sum(md[[e]][md$exposed == 0L]))
  if (nrow(md) < 4 || uniqueN(md$exposed) < 2 || sum(md[[e]], na.rm = TRUE) == 0) return(empty)
  value <- tnx_attempt({
    fml <- as.formula(sprintf("Surv(%s, %s) ~ exposed", t, e))
    fit <- if (weighted) coxph(fml, data = md, weights = weights, cluster = subclass)
           else coxph(fml, data = md, cluster = subclass)
    s <- summary(fit)
    ph <- tryCatch(cox.zph(fit)$table["GLOBAL", "p"], error = function(err) NA_real_)
    list(hr = s$conf.int["exposed", "exp(coef)"], lo = s$conf.int["exposed", "lower .95"],
         hi = s$conf.int["exposed", "upper .95"], se = s$coefficients["exposed", "robust se"],
         p = s$coefficients["exposed", "Pr(>|z|)"], ph_p = ph,
         ev_exp = sum(md[[e]][md$exposed == 1L]), ev_ref = sum(md[[e]][md$exposed == 0L]))
  })
  if (is.null(value) || any(!is.finite(unlist(value[c("hr", "lo", "hi", "se")])))) return(empty)
  value
}

outcome_on <- function(md, concepts) {
  tnx_register("md_ids", md[, .(ds, patient_id, cohort, design, index = as.character(index), cens_days)])
  ev <- tnx_query("SELECT m.ds, m.patient_id, m.cohort, m.design, min(c.first_date) AS ev FROM md_ids m JOIN %s c
                   ON c.ds = m.ds AND c.patient_id = m.patient_id WHERE c.concept IN (%s) GROUP BY 1,2,3,4",
                  tnx_mart_sql("mart_concept"), paste(sprintf("'%s'", concepts), collapse = ","))
  ev[, ev := as.Date(ev)]
  x <- merge(md, ev, by = c("ds", "patient_id", "cohort", "design"), all.x = TRUE)
  x <- x[is.na(ev) | ev >= index + LAG]
  x[, `:=`(event2 = as.integer(!is.na(ev) & as.integer(ev - index) <= cens_days),
           t2 = fifelse(!is.na(ev) & as.integer(ev - index) <= cens_days, as.integer(ev - index), cens_days))]
  x
}

load_matched <- function(design_id) {
  path <- file.path(MART, paste0("matched_", design_id, "_tmz.rds"))
  if (!file.exists(path)) {
    x <- copy(analysis_data[0]); x[, `:=`(exposed = integer(), subclass = character())]; return(x)
  }
  saved <- as.data.table(readRDS(path))
  merge(analysis_data[design == design_id & cohort %chin% c("dutasteride", "finasteride")],
        saved[, .(ds, patient_id, exposed, subclass, weights, distance)], by = c("ds", "patient_id"))
}

MD_PRINCIPAL <- load_matched("principal")
MD_TARGET_1TO1 <- load_matched("target_trial")

# A. Empirical calibration on principal_design_tmz_base (ST3 E)
dictionary <- fread(file.path(.tnx_dir, "concepts.csv"))
neg_control_concepts <- unique(dictionary[grepl("^nc_", concept), concept])
nc_rows <- list()
for (cn in neg_control_concepts) {
  x <- outcome_on(copy(MD_PRINCIPAL), cn)
  if (is.null(x) || !nrow(x) || uniqueN(x$exposed) < 2L) next
  if (sum(x$event2) < 10) next
  h <- cox_hr(x, "t2", "event2")
  nc_rows[[length(nc_rows) + 1L]] <- data.table(
    outcome = cn, ev_exp = h$ev_exp, ev_ref = h$ev_ref,
    hr = round(h$hr, 3), lo = round(h$lo, 3), hi = round(h$hi, 3), log_hr = log(h$hr), se = h$se)
}
nc_results <- if (length(nc_rows)) rbindlist(nc_rows) else data.table(
  outcome = character(), ev_exp = integer(), ev_ref = integer(),
  hr = double(), lo = double(), hi = double(), log_hr = double(), se = double())

tee("A. Empirical calibration (principal_design_tmz_base)")
cal_dt <- data.table()
n_est <- nc_results[is.finite(log_hr) & is.finite(se) & se > 0]
if (nrow(n_est) >= 10L) {
  primary <- cox_hr(MD_PRINCIPAL)
  if (is.finite(primary$se)) {
    calibrated <- tnx_attempt({
      null <- fitNull(n_est$log_hr, n_est$se)
      err  <- convertNullToErrorModel(null)
      cp   <- calibrateP(null, log(primary$hr), primary$se)
      ci   <- calibrateConfidenceInterval(log(primary$hr), primary$se, err)
      data.table(n_controls = nrow(n_est), null_mean = round(null[1], 3), null_sd = round(null[2], 3),
                 hr = round(primary$hr, 3), lo = round(primary$lo, 3), hi = round(primary$hi, 3), p = signif(primary$p, 3),
                 cal_hr = round(exp(ci$logRr), 3), cal_lo = round(exp(ci$logLb95Rr), 3), cal_hi = round(exp(ci$logUb95Rr), 3),
                 cal_p = signif(cp, 3), controls_below_1 = sum(n_est$hr < 1))
    })
    if (!is.null(calibrated)) cal_dt <- calibrated
  }
}
tte_write(cal_dt, "empirical_calibration.csv")
tee(paste(capture.output(print(cal_dt)), collapse = "\n"))

# B. Calendar-era sensitivity on principal cohort (ST3 D)
epoch_rows <- list()
md_2016 <- match_pair("principal", "dutasteride", "finasteride", sub = quote(index_year >= 2016L))
h_2016 <- cox_hr(md_2016)
epoch_rows[[1L]] <- data.table(epoch = "2016+",
                               n_exp = sum(md_2016$exposed), ev_exp = h_2016$ev_exp, ev_ref = h_2016$ev_ref,
                               hr = round(h_2016$hr, 3), lo = round(h_2016$lo, 3), hi = round(h_2016$hi, 3))

md_iy <- match_pair("principal", "dutasteride", "finasteride", extra = "index_year")
h_iy <- cox_hr(md_iy)
epoch_rows[[2L]] <- data.table(epoch = "all, index year in PS",
                               n_exp = sum(md_iy$exposed), ev_exp = h_iy$ev_exp, ev_ref = h_iy$ev_ref,
                               hr = round(h_iy$hr, 3), lo = round(h_iy$lo, 3), hi = round(h_iy$hi, 3))

calendar_epochs <- rbindlist(epoch_rows, fill = TRUE)
calendar_epochs[, `:=`(ev_exp_chr = as.character(ev_exp), ev_ref_chr = as.character(ev_ref))]
all_idx <- which(calendar_epochs$epoch == "all, index year in PS")
sub_idx <- which(calendar_epochs$epoch == "2016+")
if (length(all_idx) == 1L && length(sub_idx) == 1L) {
  d_exp <- abs(as.integer(calendar_epochs$ev_exp[all_idx]) - as.integer(calendar_epochs$ev_exp[sub_idx]))
  d_ref <- abs(as.integer(calendar_epochs$ev_ref[all_idx]) - as.integer(calendar_epochs$ev_ref[sub_idx]))
  if (!is.na(d_exp) && d_exp >= 1L && d_exp <= 9L) calendar_epochs[sub_idx, ev_exp_chr := "<10 fewer than all"]
  if (!is.na(d_ref) && d_ref >= 1L && d_ref <= 9L) calendar_epochs[sub_idx, ev_ref_chr := "<10 fewer than all"]
}
calendar_epochs[, `:=`(ev_exp = ev_exp_chr, ev_ref = ev_ref_chr)][, c("ev_exp_chr", "ev_ref_chr") := NULL]
tte_write(calendar_epochs, "calendar_epochs.csv")
tee(""); tee("B. Calendar-era sensitivity (principal cohort)")
tee(paste(capture.output(print(calendar_epochs)), collapse = "\n"))

# C. Delayed landmark sensitivity on target-trial cohort (ST3 E)
delayed_rows <- list()
for (landmark_day in c(183L, 730L)) {
  md <- copy(MD_TARGET_1TO1[t_days >= landmark_day])
  md[, `:=`(landmark_t = landmark_days(t_days, landmark_day), landmark_event = event)]
  h <- cox_hr(md, "landmark_t", "landmark_event")
  delayed_rows[[length(delayed_rows) + 1L]] <- data.table(
    window_opens_day = landmark_day, n = nrow(md),
    ev_exp = h$ev_exp, ev_ref = h$ev_ref,
    hr = round(h$hr, 3), lo = round(h$lo, 3), hi = round(h$hi, 3))
}
delayed_landmark <- rbindlist(delayed_rows)
delayed_landmark[, `:=`(ev_exp_chr = as.character(ev_exp), ev_ref_chr = as.character(ev_ref))]
d183_idx <- which(delayed_landmark$window_opens_day == 183L)
d730_idx <- which(delayed_landmark$window_opens_day == 730L)
if (length(d183_idx) == 1L && length(d730_idx) == 1L) {
  d_exp <- abs(as.integer(delayed_landmark$ev_exp[d183_idx]) - as.integer(delayed_landmark$ev_exp[d730_idx]))
  d_ref <- abs(as.integer(delayed_landmark$ev_ref[d183_idx]) - as.integer(delayed_landmark$ev_ref[d730_idx]))
  if (!is.na(d_exp) && d_exp >= 1L && d_exp <= 9L) delayed_landmark[d730_idx, ev_exp_chr := "<10 fewer than day 183"]
  if (!is.na(d_ref) && d_ref >= 1L && d_ref <= 9L) delayed_landmark[d730_idx, ev_ref_chr := "<10 fewer than day 183"]
}
delayed_landmark[, `:=`(ev_exp = ev_exp_chr, ev_ref = ev_ref_chr)][, c("ev_exp_chr", "ev_ref_chr") := NULL]
tte_write(delayed_landmark, "delayed_landmark.csv")
tee(""); tee("C. Delayed landmark sensitivity (target-trial cohort)")
tee(paste(capture.output(print(delayed_landmark)), collapse = "\n"))

# D. BPH >= 2 distinct pre-index diagnosis dates on target-trial cohort (ST3 E)
bph_concepts <- dictionary[concept == "bph"]
setnames(bph_concepts, "table", "tbl"); tnx_register("window_dictionary", bph_concepts)
dbExecute(.con, paste("CREATE OR REPLACE VIEW dated_windows AS", dated_concept_sql(VOL)))
target_cohort <- copy(analysis_data[design == "target_trial" & cohort %chin% c("dutasteride", "finasteride")])
tnx_register("window_ids", target_cohort[, .(ds, patient_id, index = as.character(index))])
bph_date_counts <- tnx_query("SELECT i.ds, i.patient_id, count(DISTINCT c.d) AS n_bph FROM window_ids i
                              JOIN dated_windows c USING(ds, patient_id)
                              WHERE c.concept = 'bph' AND c.d < CAST(i.index AS DATE) GROUP BY 1,2")
target_cohort <- merge(target_cohort, bph_date_counts, by = c("ds", "patient_id"), all.x = TRUE); target_cohort[is.na(n_bph), n_bph := 0L]
eligible_ids <- target_cohort[n_bph >= 2, paste(ds, patient_id)]
md <- match_pair("target_trial", "dutasteride", "finasteride", sub = quote(paste(ds, patient_id) %chin% eligible_ids))
h <- cox_hr(md)
bph_two_dates <- data.table(n_eligible = nrow(target_cohort), n_two_dates = sum(target_cohort$n_bph >= 2), n_matched = nrow(md),
                            hr = h$hr, lo = h$lo, hi = h$hi)
tte_write(bph_two_dates, "bph_two_dates.csv")
tee(""); tee("D. BPH >= 2 distinct pre-index dates (target-trial cohort)")
tee(paste(capture.output(print(bph_two_dates)), collapse = "\n"))

# E. 1:4 matched target-trial negative-control cancers (ST8 E)
MD_TARGET_1TO4 <- match_pair("target_trial", "dutasteride", "finasteride", ratio = 4L)
NC_CANCERS <- list(
  list(outcome = "bladder",    concept = "bladder_ca"),
  list(outcome = "colorectal", concept = "colorectal_ca"),
  list(outcome = "melanoma",   concept = "melanoma")
)
nc_cancer_rows <- list()
for (nc in NC_CANCERS) {
  x <- outcome_on(copy(MD_TARGET_1TO4), nc$concept)
  x <- x[t2 > 0]
  h <- cox_hr(x, "t2", "event2", weighted = TRUE)
  nc_cancer_rows[[length(nc_cancer_rows) + 1L]] <- data.table(
    outcome = nc$outcome,
    n_exp = sum(x$exposed == 1L), n_ref = sum(x$exposed == 0L),
    ev_exp = h$ev_exp, ev_ref = h$ev_ref,
    hr = round(h$hr, 3), lo = round(h$lo, 3), hi = round(h$hi, 3),
    p = round(h$p, 3), ph_p = round(h$ph_p, 3))
}
nc_cancer_results <- rbindlist(nc_cancer_rows)
tte_write(nc_cancer_results, "negative_control_cancers.csv")
tee(""); tee("E. Negative-control cancers (1:4 target-trial ITT)")
tee(paste(capture.output(print(nc_cancer_results)), collapse = "\n"))
tee(""); tee("done")
