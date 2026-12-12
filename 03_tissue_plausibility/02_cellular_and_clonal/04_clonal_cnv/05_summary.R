# Donor-level SRD5A1 clonal-persistence summary with Clopper-Pearson 95% CIs
# across Wu 2025 Multiome and Oh 2026 primary GBM (ST13, Supplementary Fig. 3).
# Output: 03_tissue_plausibility/data_aggregates/clonal_srd5a1/donor_level_summary.csv
source(here::here("03_tissue_plausibility", "02_cellular_and_clonal", "04_clonal_cnv", "helpers_clonal.R"))

donor_gene_summary <- fread(file.path(OUT, "donor_gene_summary.csv"), colClasses = c(donor = "character"))
SETS <- c("wu_multiome", "oh_gbmp")

clopper_pearson_ci <- function(k, n) if (n == 0) c(NA, NA) else {
  b <- binom.test(k, n)$conf.int; round(c(b[1], b[2]), 3)
}

summarize_clonal_persistence <- function(s_list, label) {
  x <- donor_gene_summary[set %in% s_list]
  tested_dt <- x[tested == TRUE]
  k <- tested_dt[all_subclones == TRUE, .N]; n <- nrow(tested_dt)
  n_flagged <- tested_dt[all_subclones == FALSE, .N]
  reading <- if (n < 3) "not informative (< 3 tested donors)" else
    if (n_flagged <= 1) "maintained across subclones" else "restricted"
  ci <- clopper_pearson_ci(k, n)
  data.table(scope = label, tested = n,
             all_subclones = k, prop = if (n) round(k / n, 3) else NA,
             ci_lo = ci[1], ci_hi = ci[2],
             subclones_tested = sum(tested_dt$K_testable),
             subclones_below = sum(tested_dt$n_below),
             donors_enriched = tested_dt[n_enriched > 0, .N],
             reading = reading)
}

summary_tbl <- rbindlist(list(
  summarize_clonal_persistence("wu_multiome", "Wu 2025 Multiome"),
  summarize_clonal_persistence("oh_gbmp",     "Oh 2026 primary GBM"),
  summarize_clonal_persistence(SETS,          "Wu 2025 Multiome + Oh 2026")
))
fwrite(summary_tbl, file.path(OUT, "donor_level_summary.csv"))
cat(sprintf("[done] 05_summary.R (%d rows -> %s)\n", nrow(summary_tbl), OUT))
