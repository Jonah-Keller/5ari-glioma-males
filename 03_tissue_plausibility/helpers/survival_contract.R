# Patient-level Cox modeling, common-cohort meta-analytic pooling, and GLASS
# technical-aliquot collapsing for multi-cohort glioma survival analyses.

fit_patient_cox <- function(d, cohort_lab, base_covars = c("sex", "age", "idh", "mgmt")) {
  d <- as.data.frame(d)
  stopifnot(all(c("patient", "os_mo", "os_event", "predictor_z", base_covars) %in% names(d)))
  if (anyNA(d$patient) || any(!nzchar(as.character(d$patient))) || anyDuplicated(d$patient))
    stop("Missing or repeated patient ID within cohort: ", cohort_lab)
  if (any(!is.na(d$os_event) & !d$os_event %in% c(0, 1)) ||
      any(!is.na(d$os_mo) & (!is.finite(d$os_mo) | d$os_mo <= 0))) stop("Invalid survival outcome")
  varying <- function(x) length(unique(x[!is.na(x)])) > 1L
  keep <- base_covars[vapply(d[base_covars], varying, logical(1))]
  required <- c("os_mo", "os_event", "predictor_z", keep)
  cc <- complete.cases(d[required]) & is.finite(d$predictor_z)
  d <- droplevels(d[cc, , drop = FALSE])
  constant <- keep[!vapply(d[keep], varying, logical(1))]
  keep <- setdiff(keep, constant)
  row <- data.frame(
    cohort = cohort_lab, n = nrow(d), events = sum(d$os_event),
    covars = paste(keep, collapse = "+"),
    HR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_,
    se_logHR = NA_real_, logHR = NA_real_)
  if (nrow(d) < 25 || row$events < 10) return(row)
  if (!varying(d$predictor_z)) return(row)
  warnings <- character()
  f <- as.formula(paste("survival::Surv(os_mo, os_event) ~", paste(c("predictor_z", keep), collapse = "+")))
  fit <- tryCatch(withCallingHandlers(survival::coxph(f, data = d, x = TRUE),
    warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") }),
    error = function(e) e)
  if (inherits(fit, "error")) return(row)
  s <- summary(fit)$coef; b <- s["predictor_z", "coef"]; se <- s["predictor_z", "se(coef)"]
  if (length(warnings) || any(!is.finite(coef(fit))) || !is.finite(se) || se <= 0) return(row)
  row$logHR <- b; row$se_logHR <- se; row$HR <- exp(b)
  row$lo <- exp(b - 1.96 * se); row$hi <- exp(b + 1.96 * se)
  row$p <- s["predictor_z", "Pr(>|z|)"]
  row
}

pool_cohort_effects <- function(d) {
  z <- d[is.finite(d$logHR) & is.finite(d$se_logHR) & d$se_logHR > 0, , drop = FALSE]
  if (anyDuplicated(z$cohort)) stop("Repeated cohort within model specification")
  row <- data.frame(
    k = nrow(z),
    n = sum(z$n), events = sum(z$events),
    HR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_,
    tau2 = NA_real_, status = "insufficient_cohorts", diagnostic = "")
  if (nrow(z) < 3) return(row)
  m <- tryCatch(metafor::rma(yi = z$logHR, sei = z$se_logHR, method = "REML", test = "knha"), error = function(e) e)
  if (inherits(m, "error")) { row$status <- "meta_error"; row$diagnostic <- conditionMessage(m); return(row) }
  row$HR <- exp(as.numeric(m$b)); row$lo <- exp(m$ci.lb); row$hi <- exp(m$ci.ub)
  row$p <- as.numeric(m$pval); row$tau2 <- m$tau2; row$status <- "estimable"
  row
}

collapse_glass_aliquots <- function(g) {
  expr <- intersect(c("SRD5A1", "AR"), names(g))
  clinical <- c("sample_barcode", "case_project", "case_sex", "case_age_diagnosis_years",
    "case_overall_survival_mo", "os_event", "grade", "histology", "idh_status",
    "codel_status", "mgmt_methylation")
  stopifnot(all(c("case_barcode", clinical) %in% names(g)))
  if (anyNA(g$case_barcode) || any(!nzchar(g$case_barcode))) stop("Missing GLASS patient identity")
  groups <- split(seq_len(nrow(g)), g$case_barcode)
  out <- lapply(groups, function(ii) {
    z <- g[ii, , drop = FALSE]
    if (nrow(z) > 1) {
      if (any(vapply(z[clinical], function(x) length(unique(x)) != 1L, logical(1))))
        stop("GLASS repeated patient has conflicting sample or clinical fields")
      if (anyNA(z$sample_barcode) || any(!nzchar(z$sample_barcode))) stop("Missing repeated GLASS sample identity")
    }
    a <- z[1, , drop = FALSE]
    for (v in expr) a[[v]] <- if (all(is.na(z[[v]]))) NA_real_ else mean(z[[v]], na.rm = TRUE)
    a
  })
  ans <- do.call(rbind, out); rownames(ans) <- NULL
  ans
}
