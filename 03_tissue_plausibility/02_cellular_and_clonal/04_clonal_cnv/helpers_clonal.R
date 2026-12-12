# Shared constants and utility functions for the clonal-SRD5A1 inferCNV
# subclone analysis (Supplementary Table 13, Supplementary Fig. 3).
suppressPackageStartupMessages({library(here); library(data.table); library(Matrix)})

SEED            <- 20260930L
CAP_MALIGNANT   <- 6000L   # per donor, seeded SRS when exceeded
CAP_REFERENCE   <- 2000L

IC_CUTOFF       <- 0.1     # inferCNV mean-count floor (10x default)
MIN_ARM_GENES   <- 20L     # arms with fewer genes are not scored
CONFIRM_Q       <- 0.99    # candidate confirmed if projection > this ref quantile
GATE_M_FRAC     <- 0.50    # gate M: >= this fraction of candidates confirmed

K_RANGE         <- 2:8     # Ward cuts considered
MIN_SUBCLONE    <- 50L     # informative subclone
DELTA_FRAC      <- 0.5     # pairwise arm difference >= DELTA_FRAC * max|c_arm|

GATE_FRAC       <- 0.05    # SRD5A1 detected in >= 5% of confirmed malignant nuclei
GATE_N          <- 20L     # ... and in >= 20 nuclei
MIN_EXPECTED    <- 10      # subclone testable if n_s * D >= 10
NULL_BAND       <- 0.25    # +/- 25% of target D
MIN_BAND        <- 100L
ALPHA           <- 0.05    # Bonferroni within donor: P_s < ALPHA / K_t

TARGET            <- "SRD5A1"
CONTROLS          <- c("SRD5A3", "ACTB", "GAPDH", "EGFR", "AR", "SRD5A2")
NULL_POOL_EXCLUDE <- c(TARGET, CONTROLS)

INT <- Sys.getenv("CLONAL_INT", here::here("data", "interim", "clonal_srd5a1"))
OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "data_aggregates", "clonal_srd5a1"))
dir.create(INT, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

donor_file <- function(set, donor, what) file.path(INT, sprintf("%s__%s__%s", set, donor, what))

wilson_ci <- function(x, n, z = 1.96) {
  if (n == 0) return(c(NA_real_, NA_real_))
  p <- x / n; den <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / den
  hw  <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  c(max(0, ctr - hw), min(1, ctr + hw))
}
