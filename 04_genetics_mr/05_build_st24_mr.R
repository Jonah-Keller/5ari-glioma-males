# 05_build_st24_mr.R: Assemble ST24_mendelian_randomization.csv (Supplementary
# Table 24: SRD5A1 drug-target Mendelian randomization) from MR aggregates.
#
# Sections assembled into ST24_mendelian_randomization.csv:
#   A : Primary rs824810 Wald ratio + 5-variant LD-aware IVW across
#       MVP Phe_191_11, FinnGen C3_GBM, and FinnGen C3_BRAIN_WIDE (kept separate)
#   B : Single-variant ABF colocalization (coloc.abf)
#   C : Returned SRD5A2 cis-eQTL signals and instrument eligibility
#
# Inputs : $MR_IN_DIR/{wald_primary,coloc_abf,ld_ivw,srd5a2_instrument_eligibility}.csv
#          (falls back per file to 04_genetics_mr/data_aggregates/mr)
# Outputs: $OUT_DIR/ST24_mendelian_randomization.csv
#          (default 05_displays/tables/ST24_mendelian_randomization.csv)
# Run    : Rscript 04_genetics_mr/05_build_st24_mr.R
suppressPackageStartupMessages({
  library(data.table)
})

.script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(if (!is.na(.script) && nzchar(.script)) file.path(dirname(.script), "helpers", "mr_ld.R") else "04_genetics_mr/helpers/mr_ld.R")

MR_DEFAULT <- repo_path("04_genetics_mr", "data_aggregates", "mr")
MR  <- Sys.getenv("MR_IN_DIR", MR_DEFAULT)
OUT <- Sys.getenv("OUT_DIR", unset = repo_path("05_displays", "tables"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

read_mr_csv <- function(f) {
  p <- file.path(MR, f)
  if (!file.exists(p)) p <- file.path(MR_DEFAULT, f)
  fread(p)
}

csv_escape <- function(x) {
  s <- as.character(x)
  needs_quote <- grepl("[\",\r\n]", s)
  s[needs_quote] <- paste0("\"", gsub("\"", "\"\"", s[needs_quote], fixed = TRUE), "\"")
  s
}

csv_row <- function(vals) paste(csv_escape(vals), collapse = ",")

fmt_int <- function(x) format(as.integer(x), big.mark = ",", trim = TRUE, scientific = FALSE)
fmt_p_sci <- function(x) ifelse(x < 1e-3, sprintf("%.2E", x), sprintf("%.4f", x))

PRIMARY_KEYS <- c("MVP_brain", "FinnGen_GBM", "FinnGen_brain")
OUTCOME_LABELS <- c(
  MVP_brain     = "MVP Phe_191_11",
  FinnGen_GBM   = "FinnGen C3_GBM",
  FinnGen_brain = "FinnGen C3_BRAIN_WIDE"
)
CASES <- c(
  MVP_brain     = 1451L,
  FinnGen_GBM   = 467L,
  FinnGen_brain = 1987L
)

# Section A: Primary Wald ratio (rs824810) and 5-variant LD-aware IVW
wald <- read_mr_csv("wald_primary.csv")[outcome %in% PRIMARY_KEYS & rsid == "rs824810"]
wald[, ord := match(outcome, PRIMARY_KEYS)]
setorder(wald, ord)
sec_a_wald <- wald[, .(
  outcome   = unname(OUTCOME_LABELS[outcome]),
  cases     = fmt_int(unname(CASES[outcome])),
  estimator = "Primary Wald ratio",
  variants  = "1",
  OR        = sprintf("%.3f", OR),
  ci_lo     = sprintf("%.3f", lo),
  ci_hi     = sprintf("%.3f", hi),
  p_value   = sprintf("%.3f", p)
)]

ldivw <- read_mr_csv("ld_ivw.csv")[outcome %in% PRIMARY_KEYS]
ldivw[, ord := match(outcome, PRIMARY_KEYS)]
setorder(ldivw, ord)
sec_a_ivw <- ldivw[, .(
  outcome   = unname(OUTCOME_LABELS[outcome]),
  cases     = fmt_int(unname(CASES[outcome])),
  estimator = "LD-aware IVW",
  variants  = as.character(as.integer(k)),
  OR        = sprintf("%.3f", OR),
  ci_lo     = sprintf("%.3f", lo),
  ci_hi     = sprintf("%.3f", hi),
  p_value   = sprintf("%.3f", p)
)]

sec_a <- rbind(sec_a_wald, sec_a_ivw)

# Section B: Single-variant ABF colocalization (coloc.abf)
coloc_abf <- read_mr_csv("coloc_abf.csv")[outcome %in% PRIMARY_KEYS]
coloc_abf[, ord := match(outcome, PRIMARY_KEYS)]
setorder(coloc_abf, ord)
sec_b <- coloc_abf[, .(
  outcome       = unname(OUTCOME_LABELS[outcome]),
  variants      = fmt_int(nsnps),
  PP0           = sprintf("%.3f", PP0),
  PP1           = sprintf("%.3f", PP1),
  PP2           = sprintf("%.3f", PP2),
  PP3           = sprintf("%.3f", PP3),
  PP4           = sprintf("%.3f", PP4),
  min_p_outcome = fmt_p_sci(min_p_outcome)
)]

# Section C: Returned SRD5A2 signals and instrument eligibility
srd5a2 <- read_mr_csv("srd5a2_instrument_eligibility.csv")
srd5a2_returned <- srd5a2[!is.na(rsid) & nzchar(rsid)]
sec_c <- srd5a2_returned[, .(
  tissue_dataset = gsub("_", " ", dataset, fixed = TRUE),
  lead_variant   = rsid,
  eqtl_p         = fmt_p_sci(p_x),
  F_stat         = sprintf("%.2f", F_stat),
  eligibility    = ifelse(as.logical(instrumentable), "Eligible instrument", "No eligible instrument")
)]

dt_to_csv_lines <- function(dt) {
  vapply(seq_len(nrow(dt)), function(i) csv_row(unlist(dt[i], use.names = FALSE)), character(1))
}

format_shrunk_or <- function(target_key) {
  r <- ldivw[outcome == target_key]
  stopifnot(nrow(r) == 1L)
  sprintf("%.3f (%.3f\u2013%.3f)", r$OR_shrunk, r$lo_shrunk, r$hi_shrunk)
}

notes <- c(
  sprintf(
    "Primary instrument: %s, MetaBrain cortical cis-eQTL, F = %d. Primary estimates use the Wald ratio and its first-order standard error. MVP Phe_191_11 is a C71 brain-cancer endpoint; FinnGen C3_GBM is glioblastoma; C3_BRAIN_WIDE is a broader endpoint. They are not three interchangeable GBM replications.",
    wald$rsid[1], as.integer(round(wald$F_stat[1]))
  ),
  "The five-variant sensitivity uses rs824810, rs11740537, rs508415, rs16877779 and rs116711598, selected from the conditional eQTL series. Marginal exposure and outcome effects are combined with generalized IVW using effect-allele-aligned signed LD from a 525-person 1000 Genomes European reference panel. These signals are not assumed to have zero pairwise LD.",
  sprintf(
    "With 50%% shrinkage of the LD matrix toward identity, the sensitivity ORs (95%% CIs) were %s for MVP, %s for FinnGen GBM and %s for FinnGen broad brain cancer.",
    format_shrunk_or("MVP_brain"), format_shrunk_or("FinnGen_GBM"), format_shrunk_or("FinnGen_brain")
  ),
  "Colocalization used coloc.abf with its single-causal-variant-per-trait assumption and default priors. PP0: neither trait associated; PP1: expression only; PP2: outcome only; PP3: distinct variants; PP4: shared variant. Low PP4 with predominant PP1 does not establish absence of a causal effect, particularly with limited outcome signal and multiple expression signals. Probabilities are rounded and may not sum exactly to one.",
  "SRD5A2 availability rows show the returned liver and prostate signals. Neither meets the declared P < 5 \u00d7 10\u207b\u2078 and F \u2265 10 criteria; the remaining inspected tissue datasets did not supply a usable SRD5A2 instrument. Missing signals are not evidence of zero expression or zero effect. The inspected resources cannot support a direct SRD5A1-versus-SRD5A2 genetic comparison.",
  "Transfer from cortical expression to pharmacological enzyme inhibition was not established.",
  "Source: cortical SRD5A1 cis-eQTL (MetaBrain) and glioma GWAS summary statistics (MVP, FinnGen R13).",
  "Exposure resource: de Klein et al. Nature Genetics 2023 (doi:10.1038/s41588-023-01300-6). Outcome GWAS summary statistics are sex-combined.",
  "Abbreviations: OR, odds ratio; CI, confidence interval; LD, linkage disequilibrium."
)

lines <- c(
  "Supplementary Table 24 | SRD5A1 drug-target Mendelian randomization",
  "Odds ratios per 1 SD higher genetically predicted cortical SRD5A1 expression. These estimates do not measure a pharmacological drug effect. Outcome definitions are kept separate.",
  "",
  "A Primary estimates and LD-aware sensitivity",
  "Outcome,Cases,Estimator,Variants,OR,95% CI lower,95% CI upper,P value",
  dt_to_csv_lines(sec_a),
  "",
  "B Colocalization of cortical SRD5A1 expression and outcome",
  "Outcome,Variants,PP0,PP1,PP2,PP3,PP4,Minimum outcome P",
  dt_to_csv_lines(sec_b),
  "",
  "C Returned SRD5A2 signals and instrument eligibility",
  "Tissue dataset,Lead variant,eQTL P value,F statistic,Eligibility",
  dt_to_csv_lines(sec_c),
  "",
  "Notes",
  csv_escape(notes)
)

out_path <- file.path(OUT, "ST24_mendelian_randomization.csv")
writeLines(enc2utf8(lines), out_path, useBytes = TRUE)

cat(sprintf("Wrote %d data rows across 3 sections to %s\n",
            nrow(sec_a) + nrow(sec_b) + nrow(sec_c), out_path))
