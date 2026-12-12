# Per-broad-cell-type expression (overall and by donor sex) of SRD5A1, SRD5A2,
# SRD5A3, and AR in Walchli unsorted adult control and GBM scRNA-seq.
# Outputs: 03_tissue_plausibility/data_aggregates/walchli/walchli_unsorted_summary.csv,
#          03_tissue_plausibility/data_aggregates/walchli/walchli_unsorted_by_sex.csv
suppressPackageStartupMessages({
  library(here); library(Matrix); library(dplyr); library(tidyr)
})

OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "data_aggregates", "walchli"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
WALCHLI_DIR <- file.path(here(), "data", "scrna_seq", "walchli_unsorted")

GENES_CORE <- c("SRD5A1", "SRD5A2", "SRD5A3", "AR")
KEEP_COND  <- c("adult_control_unsorted", "GBM")
SEX_PANEL_CELLTYPES <- c("Tumor cells", "Stem cells", "Pericytes",
                         "Endothelial cells", "Smooth muscle cells",
                         "Microglia and Macrophages", "Astrocytes",
                         "Oligodendrocytes", "Neurons")

rds_files <- list.files(WALCHLI_DIR, pattern = "\\.rds$", full.names = TRUE)
if (length(rds_files) == 0)
  stop("No .rds files found in ", WALCHLI_DIR, "; stage Wälchli unsorted count objects first.")

ctype_candidates <- c("Cellclusters", "ALLCELLS", "MajorCellType", "majorCellType",
                      "major_class", "broad_class", "celltype_broad",
                      "cellType", "celltype", "cell_type", "Class",
                      "cluster_label", "annotation")
cond_candidates  <- c("PATH", "PATH2", "PATH3", "disease", "condition", "sample_type")

per_object <- function(obj, dataset_label) {
  mat  <- obj$counts
  meta <- obj$meta

  ctype_col <- intersect(ctype_candidates, colnames(meta))[1]
  cond_col  <- intersect(cond_candidates,  colnames(meta))[1]
  if (is.na(ctype_col)) {
    meta$cell_type_local <- "all"; ctype_col <- "cell_type_local"
  }
  if (is.na(cond_col)) {
    meta$condition_local <- dataset_label; cond_col <- "condition_local"
  }

  hits <- rownames(mat) %in% GENES_CORE
  if (sum(hits) == 0) return(NULL)

  expr <- as.data.frame(as.matrix(t(mat[hits, , drop = FALSE])))
  expr$cell <- rownames(expr)
  meta$cell <- if ("cellName" %in% colnames(meta)) meta$cellName else meta$cell
  if (!"sex" %in% colnames(meta)) meta$sex <- NA_character_

  expr %>%
    left_join(meta[, c("cell", ctype_col, cond_col, "sex")], by = "cell") %>%
    rename(cell_type = !!ctype_col, condition = !!cond_col) %>%
    filter(condition %in% KEEP_COND) %>%
    mutate(sex = case_when(
      tolower(trimws(as.character(sex))) %in% c("male", "m", "1")   ~ "Male",
      tolower(trimws(as.character(sex))) %in% c("female", "f", "2") ~ "Female",
      TRUE ~ NA_character_)) %>%
    pivot_longer(any_of(GENES_CORE), names_to = "gene", values_to = "expr") %>%
    mutate(dataset = dataset_label)
}

all_long <- lapply(rds_files, function(f) {
  per_object(readRDS(f), tools::file_path_sans_ext(basename(f)))
}) %>% bind_rows()

summary_tbl <- all_long %>%
  filter(!(condition == "GBM" & gene == "SRD5A3"),
         !(condition == "adult_control_unsorted" & cell_type == "Neuron progenitor")) %>%
  group_by(condition, cell_type, gene) %>%
  summarise(n_cells   = n(),
            pct_expr  = mean(expr > 0),
            mean_expr = mean(expr),
            .groups   = "drop")

write.csv(summary_tbl, file.path(OUT, "walchli_unsorted_summary.csv"), row.names = FALSE)

sex_tbl <- all_long %>%
  filter(!is.na(sex), gene %in% c("SRD5A1", "AR"), cell_type %in% SEX_PANEL_CELLTYPES) %>%
  mutate(dataset = ifelse(condition == "GBM", "GBM", "TL")) %>%
  group_by(dataset, sex, cell_type, gene) %>%
  summarise(n_cells   = n(),
            pct_expr  = mean(expr > 0),
            mean_expr = mean(expr),
            .groups   = "drop")
write.csv(sex_tbl, file.path(OUT, "walchli_unsorted_by_sex.csv"), row.names = FALSE)
cat(sprintf("[done] 01_unsorted_celltype.R (%d summary, %d by-sex rows -> %s)\n",
            nrow(summary_tbl), nrow(sex_tbl), OUT))
