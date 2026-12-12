# Fit 1:1 propensity-score matched Cox models for the target-trial and
# principal active-comparator cohorts (ST3 E and ST8 B) -> psm_1to1.csv.
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)[1])), "tnx_paths.R"))
source(file.path(.tnx_dir, "tte_helpers.R"))
suppressPackageStartupMessages({ library(survival); library(MatchIt) })
tee <- report("06_psm_cox")
set.seed(20260919L)

outcomes <- tnx_query("SELECT * FROM read_parquet('%s/outcome.parquet')", MART)
outcomes[, index := as.Date(index)]
analysis_data <- assemble_covariates(outcomes)

MODELS <- list(
  list(model_name = "target_trial_1to1_tmz",
       design = "target_trial", exp = "dutasteride", ref = "finasteride", def = "tmz",
       report_row = TRUE),
  list(model_name = "principal_design_tmz_base",
       design = "principal", exp = "dutasteride", ref = "finasteride", def = "tmz",
       report_row = FALSE),
  list(model_name = "principal_design_tmz_or_c71",
       design = "principal", exp = "dutasteride", ref = "finasteride", def = "tmz_or_c71",
       report_row = TRUE)
)

fit_model <- function(d, spec) {
  d[, exposed := as.integer(cohort == spec$exp)]
  if (uniqueN(d$exposed) < 2L) return(NULL)
  separating_covs <- separating_covariates(d, BASELINE_COVS); cv <- setdiff(BASELINE_COVS, separating_covs)
  fml <- as.formula(paste("exposed ~", paste(cv, collapse = " + ")))
  m <- tryCatch(tnx_match(fml, data = as.data.frame(d), method = "nearest", distance = "glm", link = "linear.logit",
                          caliper = 0.1, std.caliper = TRUE, ratio = 1, replace = FALSE, m.order = "random"),
                error = function(e) { tee("** ", spec$model_name, ": matchit: ", conditionMessage(e)); NULL })
  if (is.null(m)) return(NULL)
  md <- as.data.table(match.data(m))
  if (spec$def == "tmz") {
    saveRDS(md, file.path(MART, paste0("matched_", spec$design, "_tmz.rds")))
  }
  if (!isTRUE(spec$report_row)) return(invisible(NULL))
  if (nrow(md) < 4) { tee("** ", spec$model_name, ": nothing matched"); return(NULL) }
  fit <- coxph(Surv(t_days, event) ~ exposed, data = md, cluster = subclass)
  s <- summary(fit); ph <- tryCatch(cox.zph(fit)$table["GLOBAL", "p"], error = function(e) NA_real_)
  ev <- md[, .(n = .N, events = sum(event)), by = exposed]
  hr <- s$conf.int["exposed", "exp(coef)"]; lo <- s$conf.int["exposed", "lower .95"]; hi <- s$conf.int["exposed", "upper .95"]
  data.table(
    design = spec$design, outcome_def = spec$def,
    n_exp = ev[exposed == 1L, n],
    ev_exp = ev[exposed == 1L, events], ev_ref = ev[exposed == 0L, events],
    hr = round(hr, 3), lo = round(lo, 3), hi = round(hi, 3),
    p = signif(s$coefficients["exposed", "Pr(>|z|)"], 3), ph_p = signif(ph, 3))
}

res <- list()
for (spec in MODELS) {
  d <- analysis_data[def == spec$def & design == spec$design & cohort %chin% c(spec$exp, spec$ref)]
  if (!nrow(d)) {
    if (isTRUE(spec$report_row)) {
      res[[length(res) + 1L]] <- data.table(design = spec$design, outcome_def = spec$def,
                                            n_exp = NA_integer_, ev_exp = NA_integer_, ev_ref = NA_integer_,
                                            hr = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, ph_p = NA_real_)
    }
    next
  }
  out <- tnx_attempt(fit_model(copy(d), spec))
  if (!isTRUE(spec$report_row)) next
  if (!is.null(out)) {
    res[[length(res) + 1L]] <- out
  } else {
    res[[length(res) + 1L]] <- data.table(design = spec$design, outcome_def = spec$def,
                                          n_exp = NA_integer_, ev_exp = NA_integer_, ev_ref = NA_integer_,
                                          hr = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, ph_p = NA_real_)
  }
}
psm_results <- rbindlist(res, fill = TRUE)
tte_write(psm_results, "psm_1to1.csv")

tee("MATCHED 1:1 COX MODELS")
tee(paste(capture.output(print(psm_results, nrows = 10)), collapse = "\n"))
