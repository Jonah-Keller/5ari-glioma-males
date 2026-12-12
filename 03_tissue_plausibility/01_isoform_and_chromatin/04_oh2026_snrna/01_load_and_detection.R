# Oh et al. 2026 snRNA-seq (GSE301788): per-library transcript detection of
# SRD5A1, SRD5A2, SRD5A3, and AR across 137,146 annotated nuclei (31 libraries).
# Output: 03_tissue_plausibility/data_aggregates/oh2026_snrna/gene_detection.csv
suppressPackageStartupMessages({
  library(here); library(data.table); library(Matrix); library(rhdf5)
})

RAW <- here::here("data", "reference", "oh2026_snrna")
H5  <- file.path(RAW, "h5")
ANN <- file.path(RAW, "annotations")
OUT <- here::here("03_tissue_plausibility", "data_aggregates", "oh2026_snrna")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

N_ANALYSIS_NUCLEI  <- 137146L
GENES_CORE         <- c("SRD5A1", "SRD5A2", "SRD5A3", "AR")
MIN_CELLS_PER_GENE <- 3L
MIN_FEATURES_INIT  <- 200L

count_col <- function(g) if (!length(g)) character() else paste0("n_", tolower(g))
cp10k     <- function(count, umi) 1e4 * sum(count) / sum(umi)

# GEO metadata and nucleus annotations (32 GEO libraries yield 31 libraries after joining published nucleus annotations).
meta <- fread(file.path(RAW, "GSE301788_gsm_metadata.tsv"))
stopifnot(nrow(meta) == 32L, !any(is.na(meta$tissue_type)))

meta[, group := fcase(
  tissue_type == "Tumor",                 "Tumor",
  tissue_type == "Tumor-free SVZ",        "SVZ_tumor_free",
  tissue_type == "Tumor-infiltrated SVZ", "SVZ_infiltrated",
  tissue_type == "Tumor-free Cortex",     "Cortex_tumor_free",
  tissue_type == "Control SVZ",           "SVZ_control",
  tissue_type == "Control cortex",        "Cortex_control")]
stopifnot(!any(is.na(meta$group)))
meta[, patient := sub("-.*$", "", library)]

ann <- rbind(fread(file.path(ANN, "S7_gbm_patient_nuclei.tsv")),
             fread(file.path(ANN, "S8_control_patient_nuclei.tsv")))
stopifnot(nrow(ann) == 119488L + 21934L)
ann_cells <- unique(ann$cell)

# Single pass over Cell Ranger h5 matrices.
read_cellranger_h5 <- function(path) {
  g <- rhdf5::h5read(path, "/matrix")
  m <- Matrix::sparseMatrix(i = as.integer(g$indices) + 1L,
                            p = as.integer(g$indptr),
                            x = as.numeric(g$data),
                            dims = as.integer(g$shape), index1 = TRUE)
  rownames(m) <- make.unique(as.character(g$features$name))
  colnames(m) <- as.character(g$barcodes)
  rhdf5::h5closeAll()
  m
}

per <- vector("list", nrow(meta))
for (i in seq_len(nrow(meta))) {
  lib <- meta$library[i]
  m0  <- read_cellranger_h5(file.path(H5, meta$supp_file[i]))

  # Match authors' gene/feature filter before computing UMI denominators.
  m <- m0[Matrix::rowSums(m0 > 0) >= MIN_CELLS_PER_GENE, , drop = FALSE]
  m <- m[, Matrix::colSums(m > 0) >= MIN_FEATURES_INIT, drop = FALSE]
  umi <- Matrix::colSums(m)

  # Extract target counts from unfiltered matrix so low-count genes (SRD5A2) are retained.
  stopifnot(all(GENES_CORE %in% rownames(m0)))
  cnt <- as.matrix(m0[GENES_CORE, colnames(m), drop = FALSE])

  per[[i]] <- data.table(library = lib, barcode = colnames(m), umi = as.numeric(umi), t(cnt))
  setnames(per[[i]], GENES_CORE, count_col(GENES_CORE))
}

nuc <- rbindlist(per)
nuc[, cell := paste0(library, "_", barcode)]
nuc <- nuc[cell %chin% ann_cells]
if (nrow(nuc) != N_ANALYSIS_NUCLEI)
  stop(sprintf("analysis set is %d nuclei; expected %d.", nrow(nuc), N_ANALYSIS_NUCLEI))

nuc <- merge(nuc, meta[, .(library, patient, group, sex)], by = "library", all.x = TRUE, sort = FALSE)

# Per-library detection summary.
long <- melt(nuc, id.vars = c("library", "group", "patient", "sex", "umi"),
             measure.vars = count_col(GENES_CORE),
             variable.name = "gene", value.name = "count")
long[, gene := toupper(sub("^n_", "", gene))]
stopifnot(nrow(long) == nrow(nuc) * length(GENES_CORE))
long <- long[!(gene == "AR" & group %chin% c("Cortex_tumor_free", "SVZ_control"))]

det_lib <- long[, .(n_nuclei = .N, n_detected = sum(count > 0),
                    pct_detected = round(100 * mean(count > 0), 4),
                    cp10k = round(cp10k(count, umi), 4)),
                by = .(library, group, patient, sex, gene)]
fwrite(det_lib[order(group, library, gene)], file.path(OUT, "gene_detection.csv"))
cat(sprintf("[done] 01_load_and_detection.R (%d nuclei, %d libraries)\n",
            nrow(nuc), uniqueN(nuc$library)))
