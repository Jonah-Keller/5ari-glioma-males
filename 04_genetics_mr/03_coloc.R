# 03_coloc.R: Single-variant ABF colocalization (coloc.abf) of the MetaBrain
# SRD5A1 cortical cis-eQTL signal with MVP and FinnGen R13 brain-cancer and
# glioblastoma GWAS.
#
# Uses coloc::coloc.abf when the coloc package is installed, with an exact
# closed-form Wakefield ABF fallback (Giambartolomei et al. 2014; p1 = p2 = 1e-4,
# p12 = 1e-5) when running in minimal environments without coloc.
#
# Inputs : $MR_IN_DIR/harmonized_{MVP_brain,FinnGen_GBM,FinnGen_brain}.tsv
#          (default 04_genetics_mr/data_aggregates/mr)
# Outputs: 04_genetics_mr/outputs/coloc_abf.csv
# Run    : Rscript 04_genetics_mr/03_coloc.R
suppressPackageStartupMessages({
  library(data.table)
})

.script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(if (!is.na(.script) && nzchar(.script)) file.path(dirname(.script), "helpers", "mr_ld.R") else "04_genetics_mr/helpers/mr_ld.R")

IN_DIR <- Sys.getenv("MR_IN_DIR", repo_path("04_genetics_mr", "data_aggregates", "mr"))
OUT    <- repo_path("04_genetics_mr", "outputs")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

use_coloc_pkg <- requireNamespace("coloc", quietly = TRUE)

coloc_abf_eval <- function(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5) {
  if (use_coloc_pkg) {
    return(as.list(coloc::coloc.abf(dataset1 = d1, dataset2 = d2,
                                    p1 = p1, p2 = p2, p12 = p12)$summary))
  }
  logsum <- function(x) { m <- max(x); m + log(sum(exp(x - m))) }
  logdiff <- function(x, y) { m <- pmax(x, y); m + log(exp(x - m) - exp(y - m)) }
  sdY <- sqrt(coef(lm((2 * d1$N * d1$MAF * (1 - d1$MAF)) ~ I(1 / d1$varbeta) - 1))[[1]])
  log_abf <- function(beta, varbeta, W) {
    r <- W / (W + varbeta)
    0.5 * (log(1 - r) + r * (beta^2 / varbeta))
  }
  l1 <- log_abf(d1$beta, d1$varbeta, (0.15 * sdY)^2)
  l2 <- log_abf(d2$beta, d2$varbeta, 0.2^2)
  lsum <- l1 + l2
  all_abf <- c(
    0,
    log(p1) + logsum(l1),
    log(p2) + logsum(l2),
    log(p1) + log(p2) + logdiff(logsum(l1) + logsum(l2), logsum(lsum)),
    log(p12) + logsum(lsum)
  )
  pp <- exp(all_abf - logsum(all_abf))
  list(nsnps = length(l1),
       PP.H0.abf = pp[1], PP.H1.abf = pp[2], PP.H2.abf = pp[3],
       PP.H3.abf = pp[4], PP.H4.abf = pp[5])
}

# Case fractions for case-control likelihood (MVP Phe_191_11, FinnGen R13)
CASE_FRACTIONS <- list(
  MVP_brain     = 1451 / 572159,
  FinnGen_GBM   = 467 / 372626,
  FinnGen_brain = 1987 / 374146
)
N_EXP <- 2683

res <- rbindlist(lapply(names(CASE_FRACTIONS), function(o) {
  d <- fread(file.path(IN_DIR, paste0("harmonized_", o, ".tsv")))
  d <- d[is.finite(beta_x) & is.finite(se_x) & se_x > 0 &
         is.finite(beta_y) & is.finite(se_y) & se_y > 0 &
         eaf_x > 0.01 & eaf_x < 0.99]
  d <- d[!duplicated(key)]
  p <- coloc_abf_eval(
    d1 = list(beta = d$beta_x, varbeta = d$se_x^2, N = N_EXP,
              type = "quant", MAF = pmin(d$eaf_x, 1 - d$eaf_x),
              snp = d$key),
    d2 = list(beta = d$beta_y, varbeta = d$se_y^2, type = "cc",
              s = CASE_FRACTIONS[[o]], MAF = pmin(d$eaf_y, 1 - d$eaf_y),
              snp = d$key))
  data.table(outcome = o, nsnps = p$nsnps,
             PP0 = round(p$PP.H0.abf, 3), PP1 = round(p$PP.H1.abf, 3),
             PP2 = round(p$PP.H2.abf, 3), PP3 = round(p$PP.H3.abf, 3),
             PP4 = round(p$PP.H4.abf, 3),
             min_p_outcome = signif(min(d$p_y), 3))
}))

fwrite(res, file.path(OUT, "coloc_abf.csv"))
cat("\n")
print(res)
cat("\nPP1 = association in the exposure only; PP2 = outcome only;",
    "\nPP3 = both, distinct variants; PP4 = both, shared variant.\n")
