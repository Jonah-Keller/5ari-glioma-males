# Collect the 20 pooled survival meta-analysis strata reported in Supplementary
# Table 17 (Section A: 20 pooled rows; Section B: 110 cohort-specific fits).
# Outputs: 03_tissue_plausibility/outputs/survival_meta/ST17_{pooled,cohort_diagnostics}.csv
suppressPackageStartupMessages({ library(here); library(dplyr); library(readr) })

OUT_DIR <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "survival_meta"))

# Exact 20 specifications reported in ST17 Section A
grid <- tibble::tribble(
  ~stratum,     ~sex,     ~predictor,
  "GBM",        "all",    "AR",
  "GBM_IDH_WT", "all",    "AR",
  "HGG",        "all",    "AR",
  "HGG_IDH_WT", "all",    "AR",
  "HGG_IDH_WT", "female", "AR",
  "GBM",        "male",   "AR",
  "GBM_IDH_WT", "male",   "AR",
  "HGG",        "male",   "AR",
  "HGG_IDH_WT", "male",   "AR",
  "GBM",        "all",    "SRD5A1",
  "GBM_IDH_WT", "all",    "SRD5A1",
  "HGG",        "all",    "SRD5A1",
  "HGG_IDH_WT", "all",    "SRD5A1",
  "LGG",        "all",    "SRD5A1",
  "HGG_IDH_WT", "female", "SRD5A1",
  "GBM",        "male",   "SRD5A1",
  "GBM_IDH_WT", "male",   "SRD5A1",
  "HGG",        "male",   "SRD5A1",
  "HGG_IDH_WT", "male",   "SRD5A1",
  "LGG",        "male",   "SRD5A1"
)
grid$file <- file.path(OUT_DIR, sprintf("survival_meta_%s_%s_%s_raw.csv",
                       grid$stratum, grid$sex, grid$predictor))

absent <- grid$file[!file.exists(grid$file)]
if (length(absent)) {
  stop(length(absent), " of ", nrow(grid),
       " grid cells have no meta output: ",
       paste(basename(absent), collapse = ", "), call. = FALSE)
}

META_COLS <- c("I2", "tau2", "k")

rows <- bind_rows(lapply(seq_len(nrow(grid)), function(i) {
  d <- suppressMessages(read_csv(grid$file[i], show_col_types = FALSE))
  for (cl in setdiff(META_COLS, names(d))) d[[cl]] <- NA_real_
  d$stratum   <- grid$stratum[i]
  d$sex       <- grid$sex[i]
  d$predictor <- grid$predictor[i]
  d
}))

is_meta <- grepl("^META", rows$cohort)

DIAG_COLS <- c(
  "stratum", "sex", "predictor", "cohort", "n", "events", "covars",
  "HR", "lo", "hi", "p", "se_logHR", "logHR"
)
per_cohort <- rows %>% filter(!is_meta, is.finite(HR)) %>% select(all_of(DIAG_COLS))

pooled <- rows %>% filter(is_meta) %>%
  select(stratum, sex, predictor, k, n, events, HR, lo, hi, p, I2, tau2)

KEYS <- c("stratum", "sex", "predictor")
pooled <- grid %>% select(all_of(KEYS)) %>%
  left_join(pooled, by = KEYS)

stopifnot(nrow(pooled) == 20L)

write_csv(per_cohort, file.path(OUT_DIR, "ST17_cohort_diagnostics.csv"))
write_csv(pooled,     file.path(OUT_DIR, "ST17_pooled.csv"))

cat(sprintf("[done] 02_collect_st17.R (%d pooled, %d cohort rows -> %s)\n",
            nrow(pooled), nrow(per_cohort), OUT_DIR))
