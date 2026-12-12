# Multi-cohort covariate-adjusted Cox meta-analysis (Fig. 2e, ED10, ST17).
# Model: Surv(os_mo, os_event) ~ scale(<predictor>) + sex + age + idh + mgmt;
# pooled via REML + HKSJ (metafor::rma).
# Output: 03_tissue_plausibility/outputs/survival_meta/survival_meta_<STRATUM>_<sex>_<PREDICTOR>_raw.csv
suppressPackageStartupMessages({
  library(here); library(dplyr); library(readr); library(metafor)
})
source(here::here("03_tissue_plausibility", "04_survival_and_icb", "01_survival_meta", "loaders.R"))

PREDICTOR  <- Sys.getenv("PREDICTOR",  unset = "SRD5A1")
STRATUM    <- Sys.getenv("STRATUM",    unset = "HGG_IDH_WT")
SEX_FILTER <- Sys.getenv("SEX_FILTER", unset = "ALL")
stopifnot(PREDICTOR %in% c("SRD5A1", "AR"))
stopifnot(STRATUM   %in% c("GBM", "GBM_IDH_WT", "HGG", "HGG_IDH_WT", "LGG"))
stopifnot(SEX_FILTER %in% c("ALL", "MALE", "FEMALE"))
SEX_TAG <- tolower(SEX_FILTER)

OUT_DIR <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "survival_meta"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

all <- load_all_cohorts(stratum = STRATUM, sex_filter = SEX_FILTER) %>%
  group_by(cohort) %>%
  mutate(predictor_z = as.numeric(scale(.data[[PREDICTOR]]))) %>%
  ungroup()

per_cohort <- bind_rows(lapply(unique(all$cohort),
                               function(L) fit_patient_cox(all %>% filter(cohort == L), L)))

valid <- per_cohort %>% filter(is.finite(logHR), is.finite(se_logHR))
if (nrow(valid) >= 3) {
  m <- rma(yi = valid$logHR, sei = valid$se_logHR,
           method = "REML", test = "knha", slab = valid$cohort)
  meta_row <- tibble(cohort = "META (REML+HKSJ)",
                     n = sum(valid$n), events = sum(valid$events),
                     covars = paste(unique(valid$covars), collapse = " / "),
                     HR = exp(as.numeric(m$b)),
                     lo = exp(as.numeric(m$ci.lb)),
                     hi = exp(as.numeric(m$ci.ub)),
                     p = as.numeric(m$pval),
                     se_logHR = as.numeric(m$se), logHR = as.numeric(m$b),
                     I2 = m$I2, tau2 = m$tau2, k = m$k)
} else {
  meta_row <- tibble(cohort = "META", n = NA, events = NA, covars = "",
                     HR = NA, lo = NA, hi = NA, p = NA, se_logHR = NA, logHR = NA)
}
out_csv <- file.path(OUT_DIR, sprintf("survival_meta_%s_%s_%s_raw.csv", STRATUM, SEX_TAG, PREDICTOR))
write_csv(bind_rows(per_cohort, meta_row), out_csv)
cat(sprintf("[done] 01_meta_cox.R (%s/%s/%s -> %s)\n", STRATUM, SEX_TAG, PREDICTOR, out_csv))
