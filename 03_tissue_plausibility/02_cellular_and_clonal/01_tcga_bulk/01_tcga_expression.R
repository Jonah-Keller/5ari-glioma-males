# SRD5A1, SRD5A2, and AR log2(TPM + 1) expression in TCGA-GBM from
# staged TCGAbiolinks SummarizedExperiment RDS files.
# Output: 03_tissue_plausibility/outputs/tcga/tcga_long_log2tpm.rds
suppressPackageStartupMessages({
  library(here); library(SummarizedExperiment); library(dplyr); library(tidyr)
})

OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "tcga"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
T_DIR <- Sys.getenv("TCGA_DIR", here::here("data", "bulk_rnaseq", "tcga"))

GENES_CORE <- c("SRD5A1", "SRD5A2", "AR")

se_gbm <- readRDS(file.path(T_DIR, "tcga-gbm_se.rds"))

extract_genes <- function(se, genes) {
  rd   <- as.data.frame(rowData(se))
  hits <- which(rd$gene_name %in% genes)
  mat  <- log2(assay(se, "tpm_unstrand")[hits, , drop = FALSE] + 1)
  rownames(mat) <- rd$gene_name[hits]
  mat
}

to_long <- function(mat, project) {
  as.data.frame(t(mat)) %>%
    tibble::rownames_to_column("sample_barcode") %>%
    mutate(patient = substr(sample_barcode, 1, 12),
           project = project) %>%
    pivot_longer(all_of(intersect(colnames(.), GENES_CORE)),
                 names_to = "gene", values_to = "log2_tpm")
}

dat <- to_long(extract_genes(se_gbm, GENES_CORE), "TCGA-GBM")

saveRDS(dat, file.path(OUT, "tcga_long_log2tpm.rds"))
cat(sprintf("[done] 01_tcga_expression.R (%d rows -> %s)\n", nrow(dat), OUT))
