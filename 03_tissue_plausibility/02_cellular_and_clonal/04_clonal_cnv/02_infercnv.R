# Per-donor inferCNV (internal reference, HMM off, two annotation groups:
# "candidate" and "reference") reduced to autosomal-arm scores per nucleus.
# Output: data/interim/clonal_srd5a1/<set>__<donor>__armscores.tsv.gz
source(here::here("03_tissue_plausibility", "02_cellular_and_clonal", "04_clonal_cnv", "helpers_clonal.R"))

COH <- fread(file.path(OUT, "cohort.csv"), colClasses = c(donor = "character"))
GO_FILE <- file.path(INT, "gene_order_arms.txt")
GO <- fread(GO_FILE, header = FALSE, col.names = c("gene", "arm", "start", "end"))
THREADS <- as.integer(Sys.getenv("CLONAL_THREADS", "4"))
only <- strsplit(Sys.getenv("CLONAL_ONLY", ""), ",")[[1]]

for (i in seq_len(nrow(COH))) {
  set <- COH$set[i]; d <- COH$donor[i]; key <- paste0(set, "__", d)
  if (length(only) && !key %in% only) next
  out <- donor_file(set, d, "armscores.tsv.gz")
  if (file.exists(out)) next
  m <- readRDS(donor_file(set, d, "counts.rds"))
  cells <- fread(donor_file(set, d, "cells.tsv.gz"))
  m <- m[rownames(m) %in% GO$gene, cells$cell, drop = FALSE]
  af <- tempfile(tmpdir = INT, fileext = ".txt")
  fwrite(cells[, .(cell, role)], af, sep = "\t", col.names = FALSE)
  odir <- file.path(INT, paste0("ic_", key))
  unlink(odir, recursive = TRUE)
  tryCatch({
    set.seed(SEED)
    obj <- infercnv::CreateInfercnvObject(raw_counts_matrix = m, annotations_file = af,
             gene_order_file = GO_FILE, ref_group_names = "reference", delim = "\t")
    obj <- infercnv::run(obj, cutoff = IC_CUTOFF, out_dir = odir,
             cluster_by_groups = TRUE, denoise = TRUE, HMM = FALSE,
             analysis_mode = "samples", num_threads = THREADS,
             no_plot = TRUE, no_prelim_plot = TRUE, plot_probabilities = FALSE,
             save_rds = FALSE, save_final_rds = FALSE, write_expr_matrix = FALSE,
             write_phylo = FALSE, output_format = NA)
    E <- obj@expr.data
    go <- obj@gene_order
    arms <- as.character(go$chr)
    keep <- names(which(table(arms) >= MIN_ARM_GENES))
    A <- sapply(keep, function(a) colMeans(E[arms == a, , drop = FALSE] - 1))
    fwrite(data.table(cell = rownames(A), A), out, sep = "\t")
  }, error = function(e) message(key, ": ", conditionMessage(e)))
  unlink(odir, recursive = TRUE); unlink(af)
}

cat("[done] 02_infercnv.R\n")
