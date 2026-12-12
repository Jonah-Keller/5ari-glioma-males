# 01_harmonize.R: Build harmonized SRD5A1 cis-eQTL MR datasets.
#
# Exposure : MetaBrain cortex-EUR SRD5A1 cis-eQTLs (N = 2,683), GRCh38.
# Outcomes : MVP Phe_191_11 (C71 malignant brain neoplasm, 1,451 cases)
#            FinnGen R13 C3_GBM (registry-confirmed glioblastoma, 467 cases)
#            FinnGen R13 C3_BRAIN_WIDE (broad brain tumor endpoint, 1,987 cases)
#
# Matching uses chr:pos plus the unordered allele pair (GRCh38) rather than rsID.
# Palindromic SNPs (A/T, C/G) are dropped when MAF > 0.42 in either dataset or
# |eaf_x - eaf_y| > 0.10. Exposure directionality is verified via the opposite
# MetaBrain slopes of rs824810 (+0.523) and rs11740537 (-0.431).
#
# Inputs (under MR_REF_DIR, default data/reference):
#   metabrain/SRD5A1__cortex-EUR.tsv
#   mvp_gwphewas/*Phe_191_11.META*.txt.gz
#   finngen/finngen_R13_{C3_GBM,C3_BRAIN_WIDE}.gz
#
# Outputs (04_genetics_mr/outputs/):
#   harmonized_{MVP_brain,FinnGen_GBM,FinnGen_brain}.tsv
#
# Run: Rscript 04_genetics_mr/01_harmonize.R
suppressPackageStartupMessages({
  library(data.table)
})

.script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(if (!is.na(.script) && nzchar(.script)) file.path(dirname(.script), "helpers", "mr_ld.R") else "04_genetics_mr/helpers/mr_ld.R")

OUT <- repo_path("04_genetics_mr", "outputs")
INT <- repo_path("04_genetics_mr", "outputs", "interim")
REF <- Sys.getenv("MR_REF_DIR", repo_path("data", "reference"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(INT, showWarnings = FALSE, recursive = TRUE)

# SRD5A1 gene body +/- 250 kb, GRCh38.
CHR <- "5"; CIS_START <- 6383290; CIS_END <- 6926539
say <- function(...) cat(..., "\n", sep = "")
say("harmonization: SRD5A1 cis window chr", CHR, ":", CIS_START, "-", CIS_END)

# Exposure
mb <- fread(file.path(REF, "metabrain", "SRD5A1__cortex-EUR.tsv"),
            sep = "\t", header = TRUE, select = 1:17)
mb <- mb[GeneSymbol == "SRD5A1"]
mb[, c("a1", "a2") := tstrsplit(SNPAlleles, "/", fixed = TRUE)]
mb[, other := fifelse(SNPEffectAllele == a1, a2, a1)]
mb[, key := paste(SNPChr, SNPPos, pmin(SNPEffectAllele, other), pmax(SNPEffectAllele, other), sep = ":")]
mb <- mb[!duplicated(key)]
exposure <- mb[, .(key, rsid = tstrsplit(SNP, ":")[[3]],
                   ea_x = SNPEffectAllele, oa_x = other, eaf_x = SNPEffectAlleleFreq,
                   beta_x = MetaBeta, se_x = MetaSE, p_x = MetaP, n_x = MetaPN)]
say("[exposure] MetaBrain cortex-EUR SRD5A1: ", nrow(exposure), " variants, ",
    "max N = ", max(exposure$n_x))

# Outcomes
slice_mvp <- function(tag) {
  f <- file.path(INT, paste0("mvp_", tag, ".tsv"))
  if (!file.exists(f)) {
    src <- Sys.glob(file.path(REF, "mvp_gwphewas", paste0("*", tag, ".META*.txt.gz")))
    stopifnot(length(src) == 1L)
    status <- system(sprintf("gzip -dc %s | awk -F'\t' 'NR==1 || ($2==\"%s\" && ($3+0)>=%d && ($3+0)<=%d)' > %s",
                             shQuote(src), CHR, CIS_START, CIS_END, shQuote(f)))
    if (status != 0L) {
      unlink(f, force = TRUE)
      stop("Failed to slice MVP summary statistics for ", tag, " (exit status ", status, ")")
    }
  }
  d <- fread(f)
  ci_lo <- as.numeric(sub(",.*", "", d$ci))
  ci_hi <- as.numeric(sub(".*,", "", d$ci))
  d[, `:=`(beta_y = log(or),
           se_y = (log(ci_hi) - log(ci_lo)) / (2 * qnorm(0.975)),
           ea_y = ea,
           oa_y = fifelse(ea == ref, alt, ref),
           eaf_y = af, p_y = pval)]
  d[, key := paste(chrom, pos, pmin(ref, alt), pmax(ref, alt), sep = ":")]
  d[is.finite(beta_y) & is.finite(se_y) & se_y > 0,
    .(key, ea_y, oa_y, eaf_y, beta_y, se_y, p_y)]
}

slice_finngen <- function(endpoint = "C3_GBM") {
  f <- file.path(INT, paste0("finngen_R13_", endpoint, ".tsv"))
  local <- file.path(REF, "finngen", paste0("finngen_R13_", endpoint, ".gz"))
  if (!file.exists(f)) {
    if (file.exists(local)) {
      src <- local
    } else {
      src <- sprintf("https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_%s.gz", endpoint)
      cache_dir <- file.path(REF, ".tabix_cache")
      dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
      idx <- file.path(cache_dir, basename(src))
      if (!file.exists(paste0(idx, ".tbi")))
        download.file(paste0(src, ".tbi"), paste0(idx, ".tbi"), quiet = TRUE)
      owd <- setwd(cache_dir); on.exit(setwd(owd), add = TRUE)
    }
    status <- system(sprintf("tabix -h %s %s:%d-%d > %s", shQuote(src), CHR, CIS_START, CIS_END, shQuote(f)))
    if (status != 0L) {
      unlink(f, force = TRUE)
      stop("Failed to slice FinnGen summary statistics for ", endpoint, " (exit status ", status, ")")
    }
  }
  d <- fread(f)
  setnames(d, "#chrom", "chrom", skip_absent = TRUE)
  # FinnGen R13 betas are always oriented to alt.
  d[, key := paste(chrom, pos, pmin(ref, alt), pmax(ref, alt), sep = ":")]
  d[is.finite(beta) & sebeta > 0,
    .(key, ea_y = alt, oa_y = ref, eaf_y = af_alt,
      beta_y = beta, se_y = sebeta, p_y = pval)]
}

# Align and write harmonized outcome files
harmonize_outcome <- function(out, label) {
  d <- merge(exposure, out, by = "key")
  n0 <- nrow(d)

  same <- (d$ea_x == d$ea_y & d$oa_x == d$oa_y) | (d$ea_x == d$oa_y & d$oa_x == d$ea_y)
  d <- d[same]

  d[, palindromic := (ea_x == "A" & oa_x == "T") | (ea_x == "T" & oa_x == "A") |
                     (ea_x == "C" & oa_x == "G") | (ea_x == "G" & oa_x == "C")]

  flip <- d$ea_x != d$ea_y
  d[flip, `:=`(beta_y = -beta_y, eaf_y = 1 - eaf_y,
               tmp = ea_y, ea_y = oa_y)][flip, oa_y := tmp][, tmp := NULL]

  d[, af_gap := abs(eaf_x - eaf_y)]
  ambiguous <- !is.finite(d$eaf_x) | !is.finite(d$eaf_y) |
    pmin(d$eaf_x, 1 - d$eaf_x) > 0.42 | pmin(d$eaf_y, 1 - d$eaf_y) > 0.42
  bad <- d$palindromic & (ambiguous | is.na(d$af_gap) | d$af_gap > 0.1)
  say("[", label, "] merged ", n0, " -> kept ", sum(same),
      " after allele-pair match; ", sum(d$palindromic), " palindromic, ",
      sum(bad), " dropped on frequency ambiguity/mismatch; ", sum(flip), " flipped")
  d <- d[!bad, .(key, rsid, ea_x, eaf_x, beta_x, se_x, p_x, eaf_y, beta_y, se_y, p_y)]
  fwrite(d, file.path(OUT, paste0("harmonized_", label, ".tsv")), sep = "\t")
  invisible(d)
}

outcomes <- list(
  MVP_brain     = slice_mvp("Phe_191_11"),
  FinnGen_GBM   = slice_finngen("C3_GBM"),
  FinnGen_brain = slice_finngen("C3_BRAIN_WIDE")
)

for (n in names(outcomes)) {
  harmonize_outcome(outcomes[[n]], n)
}

# Direction check
beta_rs824810   <- exposure[rsid == "rs824810",   beta_x]
beta_rs11740537 <- exposure[rsid == "rs11740537", beta_x]
say("\n[direction check] rs824810 beta = ", round(beta_rs824810, 4),
    " ; rs11740537 beta = ", round(beta_rs11740537, 4),
    " ; product = ", round(beta_rs824810 * beta_rs11740537, 4),
    if (beta_rs824810 * beta_rs11740537 < 0) "  OK (opposite signs confirmed)" else "  FAILED (signs agree)")
stopifnot(beta_rs824810 * beta_rs11740537 < 0)

say("\n[done] ", OUT)
