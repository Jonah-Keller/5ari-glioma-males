# Baseline covariate balance of the 1:4 and 1:1 target-trial matched sets
# (Supplementary Table 8 Panel C) -> covariate_balance.csv.
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)[1]))
source(file.path(here, "tnx_paths.R"))
source(file.path(here, "tte_helpers.R"))

OUT <- tte_out_dir()
TARGET_COMPARISON <- list(exp = "dutasteride", ref = "finasteride")

outcomes <- tnx_query("SELECT * FROM read_parquet('%s/outcome.parquet') WHERE def = 'tmz' AND design = 'target_trial'", MART)
outcomes[, index := as.Date(index)]
d <- assemble_covariates(outcomes)[cohort %chin% c(TARGET_COMPARISON$exp, TARGET_COMPARISON$ref)]
d[, exposed := as.integer(cohort == TARGET_COMPARISON$exp)]

weighted_mean <- function(x, w) sum(x * w) / sum(w)
use <- setdiff(BASELINE_COVS, separating_covariates(d, BASELINE_COVS))
fml <- as.formula(paste("exposed ~", paste(use, collapse = " + ")))
rows <- list()
for (k in c(4L, 1L)) {
  m <- tnx_match(fml, data = as.data.frame(d), method = "nearest", distance = "glm",
                 link = "linear.logit", caliper = 0.1, std.caliper = TRUE,
                 ratio = k, replace = FALSE, m.order = "random")
  md <- as.data.table(MatchIt::match.data(m))
  cv <- setdiff(BASELINE_COVS, separating_covariates(md, BASELINE_COVS))
  bal_matched <- cobalt::bal.tab(as.data.frame(md)[, cv, drop = FALSE], treat = md$exposed, weights = md$weights,
                                 s.d.denom = "pooled", stats = "mean.diffs", un = FALSE, binary = "std", continuous = "std")$Balance
  bal_unmatched <- cobalt::bal.tab(as.data.frame(d)[, cv, drop = FALSE], treat = d$exposed,
                                   s.d.denom = "pooled", stats = "mean.diffs", binary = "std", continuous = "std")$Balance
  is_exposed <- md$exposed == 1L; is_ref <- !is_exposed
  for (v in cv) {
    bin <- all(d[[v]] %in% 0:1)
    f <- function(x) if (bin) 100 * x else x
    rows[[length(rows) + 1L]] <- data.table(
      ratio_target = k, covariate = v,
      dut_after = f(weighted_mean(md[[v]][is_exposed], md$weights[is_exposed])),
      fin_after = f(weighted_mean(md[[v]][is_ref], md$weights[is_ref])),
      smd_before = bal_unmatched[v, "Diff.Un"], smd_after = bal_matched[v, "Diff.Adj"])
  }
}
balance_tbl <- rbindlist(rows)
for (col_name in c("dut_after", "fin_after")) set(balance_tbl, j = col_name, value = round(balance_tbl[[col_name]], 2))
for (col_name in c("smd_before", "smd_after")) set(balance_tbl, j = col_name, value = round(balance_tbl[[col_name]], 3))
tte_write(balance_tbl, "covariate_balance.csv", OUT)
cat(sprintf("09 done: %d balance rows written\n", nrow(balance_tbl)))
