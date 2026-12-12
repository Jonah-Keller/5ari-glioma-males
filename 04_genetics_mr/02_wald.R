# 02_wald.R: Primary single-instrument Wald ratio estimates for cortical
# SRD5A1 cis-eQTL (rs824810) against MVP and FinnGen R13 brain-cancer and
# glioblastoma outcomes (Supplementary Table 24A).
#
# Scale is per 1 SD higher genetically predicted cortical SRD5A1 expression
# (lifelong genetic shift, not equivalent to pharmacologic inhibition).
# Outcome definitions are kept separate (no cross-endpoint pooling).
# Multi-instrument LD-aware sensitivity pooling is performed in 04_ld_ivw.R.
#
# Inputs : $MR_IN_DIR/harmonized_{MVP_brain,FinnGen_GBM,FinnGen_brain}.tsv
#          (default 04_genetics_mr/data_aggregates/mr)
# Outputs: 04_genetics_mr/outputs/wald_primary.csv
# Run    : Rscript 04_genetics_mr/02_wald.R
suppressPackageStartupMessages({
  library(data.table)
})

.script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(if (!is.na(.script) && nzchar(.script)) file.path(dirname(.script), "helpers", "mr_ld.R") else "04_genetics_mr/helpers/mr_ld.R")

IN_DIR <- Sys.getenv("MR_IN_DIR", repo_path("04_genetics_mr", "data_aggregates", "mr"))
OUT    <- repo_path("04_genetics_mr", "outputs")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

INSTRUMENT <- "rs824810"
OUTCOMES <- c(
  MVP_brain     = "MVP Phe_191_11 (C71 brain, 1451 ca)",
  FinnGen_GBM   = "FinnGen R13 C3_GBM (467 ca)",
  FinnGen_brain = "FinnGen R13 C3_BRAIN_WIDE (1987 ca)"
)

res <- rbindlist(lapply(names(OUTCOMES), function(o) {
  d <- fread(file.path(IN_DIR, paste0("harmonized_", o, ".tsv")))
  d <- d[rsid == INSTRUMENT]
  stopifnot(nrow(d) == 1L)
  wald <- d$beta_y / d$beta_x
  wald_se <- abs(d$se_y / d$beta_x)
  F_stat <- (d$beta_x / d$se_x)^2
  list(
    outcome = o,
    rsid    = d$rsid,
    F_stat  = round(F_stat),
    beta_y  = round(d$beta_y, 4),
    p_y     = d$p_y,
    OR      = round(exp(wald), 3),
    lo      = round(exp(wald - 1.96 * wald_se), 3),
    hi      = round(exp(wald + 1.96 * wald_se), 3),
    p       = 2 * pnorm(-abs(wald / wald_se))
  )
}))
for (i in seq_len(nrow(res))) {
  r <- res[i]
  cat(sprintf("%s: %s (F=%d) OR %.3f (%.3f-%.3f), p=%.3g [outcome beta %+.4f, p=%.3g]\n",
              OUTCOMES[[r$outcome]], r$rsid, r$F_stat, r$OR, r$lo, r$hi, r$p, r$beta_y, r$p_y))
}
fwrite(res[, .(outcome, rsid, F_stat, OR, lo, hi, p)], file.path(OUT, "wald_primary.csv"))
cat("\n[done] ", OUT, "\n")
