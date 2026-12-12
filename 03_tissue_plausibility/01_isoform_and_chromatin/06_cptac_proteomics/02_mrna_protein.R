# CPTAC glioblastoma androgen-pathway protein-transcript concordance
# (Extended Data Fig. 7c; Supplementary Table 11E).
# Output: 03_tissue_plausibility/data_aggregates/cptac/protein_vs_mrna.csv
suppressPackageStartupMessages({library(here); library(data.table)})

RAW <- Sys.getenv("CPTAC_RAW", here::here("data", "reference", "cptac"))
OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "data_aggregates", "cptac"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# Protein-transcript concordance across 99 CPTAC glioblastomas.
prot <- fread(file.path(RAW, "01_gbm_protein.csv"), colClasses = list(character = "value"))
rna  <- fread(file.path(RAW, "02_gbm_mrna.csv"),    colClasses = list(character = "value"))

compute_mrna_protein_concordance <- function(gene) {
  r <- rna[symbol == gene & !value %in% c("", "NA"),
           .(sampleId, mrna = as.numeric(value))]
  p <- prot[symbol == gene & !value %in% c("", "NA"),
            .(sampleId, prot = as.numeric(value))]
  dd <- merge(r, p, by = "sampleId")
  n1 <- nrow(dd)
  if (n1 < 5L) return(NULL)
  ct <- suppressWarnings(cor.test(dd$mrna, dd$prot, method = "spearman"))
  rho <- unname(ct$estimate)
  p_rho <- ct$p.value
  set.seed(1)
  bs <- replicate(2000, {
    i <- sample.int(n1, n1, replace = TRUE)
    if (length(unique(dd$mrna[i])) < 3) return(NA_real_)
    suppressWarnings(cor(dd$mrna[i], dd$prot[i], method = "spearman"))
  })
  rho_lo <- unname(quantile(bs, 0.025, na.rm = TRUE))
  rho_hi <- unname(quantile(bs, 0.975, na.rm = TRUE))
  loo_min <- min(vapply(seq_len(n1), function(k) {
    suppressWarnings(cor(dd$mrna[-k], dd$prot[-k], method = "spearman"))
  }, numeric(1)), na.rm = TRUE)
  cat(sprintf("  %s (n=%d): rho=%.3f (%.3f-%.3f), leave-one-out min=%.3f\n",
              gene, n1, rho, rho_lo, rho_hi, loo_min))
  data.table(gene,
             n_with_protein = n1,
             rho_mrna_protein = round(rho, 3),
             rho_ci_lo = round(rho_lo, 3),
             rho_ci_hi = round(rho_hi, 3),
             # Exact Spearman p underflows at rho ~ 0.9 with n = 18; floor at <1e-7.
             p_rho = fifelse(p_rho < 1e-7, "<1e-7", format(signif(p_rho, 3))))
}

# Retain all 6 proteins plotted in Extended Data Fig. 7c & Supplementary Table 11E.
CONCORD_GENES <- c("SRD5A1", "SRD5A3", "AKR1C2", "AKR1D1", "HSD11B1", "TP53")
conc <- rbindlist(lapply(CONCORD_GENES, compute_mrna_protein_concordance), fill = TRUE)

fwrite(conc, file.path(OUT, "protein_vs_mrna.csv"))
cat(sprintf("[done] 02_mrna_protein.R (%d rows -> %s)\n", nrow(conc), OUT))
