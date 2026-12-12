# Male-vs-female SRD5A1 survival interaction in IDH-wild-type high-grade glioma
# across the five cohorts with both sexes estimable (Supplementary Table 17I).
# Output: 03_tissue_plausibility/outputs/meta_sensitivity/sex_interaction.csv
suppressPackageStartupMessages({ library(here); library(data.table) })
source(here::here("03_tissue_plausibility", "helpers", "survival_contract.R"))

ST17_DIR <- Sys.getenv("ST17_DIR", here::here("03_tissue_plausibility", "data_aggregates", "assembled_tissue"))
OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "meta_sensitivity"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

diag <- fread(file.path(ST17_DIR, "ST17_cohort_diagnostics.csv"))

pool_if_min_three_cohorts <- function(d) {
  p <- pool_cohort_effects(as.data.frame(d))
  if (p$k < 3) {
    p$HR <- p$lo <- p$hi <- p$p <- p$tau2 <- NA_real_
    p$status <- sprintf("cohort-level only (k=%d)", p$k)
  }
  p
}

m <- diag[stratum == "HGG_IDH_WT" & sex == "male"   & predictor == "SRD5A1"]
f <- diag[stratum == "HGG_IDH_WT" & sex == "female" & predictor == "SRD5A1"]
d <- merge(m[, .(cohort, n_m = n, ev_m = events, yi_m = logHR, se_m = se_logHR)],
           f[, .(cohort, n_f = n, ev_f = events, yi_f = logHR, se_f = se_logHR)],
           by = "cohort", all = TRUE)
d[, eligible := is.finite(yi_m) & is.finite(se_m) & is.finite(yi_f) & is.finite(se_f)]
d[, `:=`(logHR = yi_m - yi_f, se_logHR = sqrt(se_m^2 + se_f^2))]
d[!(eligible), `:=`(logHR = NA_real_, se_logHR = NA_real_)]

e <- d[(eligible)]
pe <- e[, .(cohort, logHR, se_logHR, n = n_m + n_f, events = ev_m + ev_f)]
pooled <- pool_if_min_three_cohorts(pe)

coh <- d[, .(row = "cohort", cohort,
             n_male = n_m, events_male = ev_m, n_female = n_f, events_female = ev_f,
             HR_male = exp(yi_m), HR_female = exp(yi_f),
             ratio = exp(logHR), lo = exp(logHR - 1.96 * se_logHR), hi = exp(logHR + 1.96 * se_logHR),
             p = 2 * pnorm(-abs(logHR / se_logHR)),
             k = NA_integer_)]
pool <- data.table(row = "pooled", cohort = paste(sort(e$cohort), collapse = ";"),
                   n_male = sum(e$n_m), events_male = sum(e$ev_m),
                   n_female = sum(e$n_f), events_female = sum(e$ev_f),
                   HR_male = NA_real_, HR_female = NA_real_,
                   ratio = pooled$HR, lo = pooled$lo, hi = pooled$hi, p = pooled$p,
                   k = pooled$k)
res <- rbind(coh[order(cohort)], pool)
stopifnot(nrow(res) == 6L)

fwrite(res, file.path(OUT, "sex_interaction.csv"))
cat(sprintf("[done] 03_sex_interaction.R (%d rows -> %s)\n", nrow(res), OUT))
