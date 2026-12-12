# Score one E-MTAB-17164 GBM-Space Visium .h5ad section and compute
# within-section Spearman correlations between the SRD5A1xAR composite and four
# curated transcriptional modules (ST14-ST15; assembled in 02_assemble_section_rho.R
# and pooled across sections/donors in 03_spatial_hierarchy.R).
suppressPackageStartupMessages({
  library(hdf5r); library(Matrix); library(Seurat)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: 01_per_section_scores.R <file.h5ad> <section_id>")
H5  <- args[1]
SEC <- args[2]

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
ROOT <- Sys.getenv("EMTAB17164_ROOT",
                   normalizePath(file.path(dirname(script), "..", "..", "..")))
OUT  <- Sys.getenv("EMTAB17164_OUT", file.path(ROOT, "data", "interim", "emtab17164_per_section"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

if (file.exists(file.path(OUT, paste0(SEC, "_rho.csv")))) quit(save = "no")

source(file.path(ROOT, "03_tissue_plausibility", "helpers", "module_scoring.R"))

# Read raw CSR count matrix from .h5ad as genes x spots dgCMatrix.
read_h5ad_counts <- function(path) {
  f <- H5File$new(path, "r"); on.exit(f$close_all(), add = TRUE)
  xa <- h5attributes(f[["X"]])
  if (!identical(xa$`encoding-type`, "csr_matrix"))
    stop(SEC, ": X is '", xa$`encoding-type`, "', expected csr_matrix")
  shp <- as.integer(xa$shape)
  m <- Matrix::sparseMatrix(i = f[["X/indices"]][] + 1L,
                            p = f[["X/indptr"]][],
                            x = as.numeric(f[["X/data"]][]),
                            dims = c(shp[2], shp[1]), index1 = TRUE)
  cat_col <- function(g) {
    o <- f[[g]]
    if (inherits(o, "H5Group")) o[["categories"]][][o[["codes"]][] + 1L] else o[]
  }
  list(m        = m,
       genes    = f[["var/_index"]][],
       ftype    = cat_col("var/feature_types"),
       barcodes = f[["obs/_index"]][],
       in_tis   = as.integer(cat_col("obs/in_tissue")))
}

a <- read_h5ad_counts(H5)

# Restrict to Gene Expression features (exclude derived continuous features).
n_gex <- sum(a$ftype == "Gene Expression")
if (n_gex < 15000)
  stop(SEC, ": only ", n_gex, " 'Gene Expression' features found.")
keep_f <- a$ftype == "Gene Expression"
counts <- a$m[keep_f, , drop = FALSE]
rownames(counts) <- make.unique(a$genes[keep_f])
colnames(counts) <- a$barcodes

# Restrict to in-tissue spots.
keep_s <- !is.na(a$in_tis) & a$in_tis == 1L
counts <- counts[, keep_s, drop = FALSE]
if (ncol(counts) < 30)
  stop(SEC, ": ", ncol(counts), " in-tissue spots (below minimum n = 30).")

scores <- score_spots(counts)

so   <- Seurat::CreateSeuratObject(counts = counts)
so   <- Seurat::NormalizeData(so, verbose = FALSE)
expr <- Seurat::GetAssayData(so, layer = "data")
extract_gene_expr <- function(g) if (g %in% rownames(expr)) as.numeric(expr[g, ]) else rep(NA_real_, ncol(expr))

SRD5A1 <- extract_gene_expr("SRD5A1"); AR <- extract_gene_expr("AR")
joint  <- sqrt(pmax(0, SRD5A1) * pmax(0, AR))

spearman_cor <- function(x, y) suppressWarnings(cor(x, y, method = "spearman", use = "complete.obs"))

MOD <- c(mod_prolif = "Proliferation", mod_hypoxia = "Hypoxia",
         mod_mes = "Mesenchymal", mod_angio = "Angiogenesis")

rho <- do.call(rbind, lapply(names(MOD), function(mc) {
  y  <- scores[[mc]]
  ok <- is.finite(joint) & is.finite(y)
  r  <- if (sum(ok) < 30 || sd(joint[ok]) == 0 || sd(y[ok]) == 0) NA_real_ else spearman_cor(joint[ok], y[ok])
  data.frame(section = SEC, axis = unname(MOD[mc]),
             n = sum(ok), rho = round(r, 5), stringsAsFactors = FALSE)
}))

write.csv(rho, file.path(OUT, paste0(SEC, "_rho.csv")), row.names = FALSE)
cat(sprintf("[done] 01_per_section_scores.R (%s -> %s)\n", SEC, OUT))
