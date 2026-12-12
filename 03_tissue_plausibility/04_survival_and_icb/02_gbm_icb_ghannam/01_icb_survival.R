# ICB-treated GBM cohort (Ghannam et al., Zenodo 20517473): multivariable Cox
# model, adjusted Q1/Q4 survival curves, and bulk gene TPM export for Figure 2b,
# Supplementary Table 18, and Supplementary Fig. 4 (endpoint: OS from ICB).
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(survival); library(readxl); library(here)
})

EXTRACT <- Sys.getenv("GHANNAM_EXTRACT", here("data", "reference", "gbm_icb_ghannam", "extract"))
OUT_DIR <- Sys.getenv("OUT_DIR", here("03_tissue_plausibility", "outputs", "gbm_icb_ghannam"))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

find_one <- function(pattern) {
  hits <- list.files(EXTRACT, pattern = pattern, recursive = TRUE, full.names = TRUE)
  hits <- hits[!grepl("/\\._", hits)]
  if (length(hits) != 1) stop(sprintf("expected one file for %s, found %d", pattern, length(hits)))
  hits
}
env_or_find <- function(var, pat) { v <- Sys.getenv(var, ""); if (nzchar(v)) v else find_one(pat) }
p_tpm  <- env_or_find("GHANNAM_TPM",  "^rnaseq_.*tpms\\.xlsx$")
p_samp <- env_or_find("GHANNAM_SAMP", "^sample_cohort_sheet\\.tsv$")
p_clin <- env_or_find("GHANNAM_CLIN", "^icb_cohort_unified\\.tsv$")

cache <- file.path(dirname(p_tpm), "tpm_symbol_matrix.rds")
if (file.exists(cache)) {
  tpm <- readRDS(cache)
} else {
  raw <- suppressMessages(read_excel(p_tpm, sheet = "sTable6b_rnaseq_tpms", skip = 1))
  stopifnot(all(c("Name", "Description") %in% names(raw)[1:2]))
  sym <- as.character(raw[["Description"]])
  mat <- as.matrix(raw[, -(1:2), drop = FALSE]); storage.mode(mat) <- "double"
  ord <- order(sym, -rowMeans(mat, na.rm = TRUE)); keep <- ord[!duplicated(sym[ord])]
  tpm <- mat[keep, , drop = FALSE]; rownames(tpm) <- sym[keep]
  saveRDS(tpm, cache)
}
stopifnot(all(c("SRD5A1", "AR", "SRD5A2") %in% rownames(tpm)))

resolve_column <- function(nms, pattern, what) {
  h <- grep(pattern, nms, ignore.case = TRUE, value = TRUE)
  if (length(h) != 1) stop(sprintf("could not resolve the %s column (pattern %s): %s",
                                   what, pattern, paste(h, collapse = ", ")))
  h
}
samp <- as.data.frame(read_tsv(p_samp, show_col_types = FALSE))
clin <- as.data.frame(read_tsv(p_clin, show_col_types = FALSE))
c_sample  <- resolve_column(names(samp), "^sample_id$", "sample id")
c_part_s  <- resolve_column(names(samp), "^participant_id$", "participant id (sample sheet)")
c_prepost <- resolve_column(names(samp), "post", "pre/post flag")
c_part_c  <- resolve_column(names(clin), "^participant_id$", "participant id (clinical)")
c_age     <- resolve_column(names(clin), "^age", "age")
c_sex     <- resolve_column(names(clin), "^sex$", "sex")
c_mgmt    <- resolve_column(names(clin), "^mgmt", "MGMT")
c_setting <- resolve_column(names(clin), "newly", "treatment setting")
c_subtype <- resolve_column(names(clin), "^verhaak_subtype_pre$", "Verhaak subtype (pre-ICB)")
c_time    <- resolve_column(names(clin), "^osicb$", "OS from ICB")
c_event   <- resolve_column(names(clin), "^deceased$", "vital status")

expr_all <- data.frame(
  sample = colnames(tpm),
  SRD5A1 = log2(as.numeric(tpm["SRD5A1", ]) + 1),
  SRD5A2 = log2(as.numeric(tpm["SRD5A2", ]) + 1),
  AR     = log2(as.numeric(tpm["AR", ]) + 1)
)
sm_long <- samp[, c(c_sample, c_part_s, c_prepost)]; names(sm_long) <- c("sample", "patient", "pre_post")
tpm_long <- expr_all %>%
  pivot_longer(c(SRD5A1, SRD5A2, AR), names_to = "gene", values_to = "log2tpm") %>%
  left_join(sm_long, by = "sample") %>%
  filter(grepl("^pre", pre_post, ignore.case = TRUE)) %>%
  select(gene, log2tpm, patient)
write_csv(tpm_long, file.path(OUT_DIR, "bulk_gene_tpm_long.csv"))

expr <- expr_all[, c("sample", "SRD5A1")]
sm <- samp[, c(c_sample, c_part_s, c_prepost)]; names(sm) <- c("sample", "patient", "prepost")
df <- inner_join(expr, sm, by = "sample") %>%
  filter(grepl("^pre", prepost, ignore.case = TRUE)) %>%
  group_by(patient) %>% summarise(SRD5A1 = mean(SRD5A1), .groups = "drop") %>%
  inner_join(clin, by = c("patient" = c_part_c))

d <- df %>% transmute(
  patient,
  time_mo = suppressWarnings(as.numeric(.data[[c_time]])) / 30.4375,
  event   = as.integer(grepl("^decease", tolower(as.character(.data[[c_event]])))),
  SRD5A1,
  mes     = as.character(.data[[c_subtype]]) == "MESENCHYMAL",
  setting = factor(as.character(.data[[c_setting]])),
  mgmt    = factor(as.character(.data[[c_mgmt]])),
  age     = suppressWarnings(as.numeric(.data[[c_age]])),
  sex     = factor(as.character(.data[[c_sex]]))
) %>% filter(!is.na(time_mo), time_mo > 0, !is.na(event), !is.na(SRD5A1))
d$SRD5A1_sd <- as.numeric(scale(d$SRD5A1))
d$quartile <- cut(d$SRD5A1, quantile(d$SRD5A1, 0:4 / 4), include.lowest = TRUE,
                  labels = c("Q1", "Q2", "Q3", "Q4"))
d_mv <- d[complete.cases(d[, c("mes", "setting", "mgmt", "age", "sex")]), ]

# Multivariable Cox model (ST18, Supplementary Fig. 4).
fit_mv <- coxph(Surv(time_mo, event) ~ SRD5A1_sd + mes + setting + mgmt + age + sex, data = d_mv)
s <- summary(fit_mv)
ph <- tryCatch(cox.zph(fit_mv)$table["GLOBAL", "p"], error = function(e) NA_real_)
cox_tab <- data.frame(
  term = "SRD5A1_sd",
  HR = round(s$conf.int["SRD5A1_sd", "exp(coef)"], 3),
  lo = round(s$conf.int["SRD5A1_sd", "lower .95"], 3),
  hi = round(s$conf.int["SRD5A1_sd", "upper .95"], 3),
  p = signif(s$coefficients["SRD5A1_sd", "Pr(>|z|)"], 4),
  n = s$n, nevent = s$nevent, ph_global_p = round(ph, 4), row.names = NULL
)
write_csv(cox_tab, file.path(OUT_DIR, "icb_multivariable_cox.csv"))

# Multivariable-adjusted curves (SRD5A1 Q1 vs Q4 median, reference covariates).
modal <- function(f) names(which.max(table(f)))
ref <- data.frame(
  SRD5A1_sd = c(median(d_mv$SRD5A1_sd[d_mv$quartile == "Q1"]),
                median(d_mv$SRD5A1_sd[d_mv$quartile == "Q4"])),
  mes = FALSE,
  setting = factor(modal(d_mv$setting), levels = levels(d_mv$setting)),
  mgmt = factor(modal(d_mv$mgmt), levels = levels(d_mv$mgmt)),
  age = median(d_mv$age),
  sex = factor(modal(d_mv$sex), levels = levels(d_mv$sex)))
sf <- survfit(fit_mv, newdata = ref)
curve <- do.call(rbind, lapply(1:2, function(i) data.frame(
  time = sf$time, surv = sf$surv[, i], upper = sf$upper[, i], lower = sf$lower[, i],
  n.censor = sf$n.censor, strata = c("Q1", "Q4")[i])))
write_csv(curve, file.path(OUT_DIR, "icb_adjusted_curves.csv"))
cat(sprintf("[done] 01_icb_survival.R (%d patients -> %s)\n", nrow(d_mv), OUT_DIR))
