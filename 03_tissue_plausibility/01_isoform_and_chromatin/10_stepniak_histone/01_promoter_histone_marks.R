# Stepniak et al. 2021 bulk glioma ChIP-seq (Nat Commun 12:3621):
# promoter histone-mark peak detection (H3K27me3, H3K4me3, H3K27ac) across
# ACTB, SRD5A1, SRD5A3, and SRD5A2 (Extended Data Fig. 6d).
suppressPackageStartupMessages({ library(here); library(data.table) })

REF <- Sys.getenv("STEPNIAK_REF", here::here("data", "reference", "stepniak2021"))
OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "data_aggregates", "stepniak2021"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

GENES <- c("ACTB", "SRD5A1", "SRD5A3", "SRD5A2")
MARKS <- c("H3K27me3", "H3K4me3", "H3K27ac")

d <- fread(file.path(REF, "peaks_at_loci.tsv"))
stopifnot(nrow(d) > 0, "status" %in% names(d))
# Retain only tracks with confirmed locus coverage; drop NOT_COVERED rather than coding as zero.
d <- d[status == "OK" & gene %in% GENES & assay %in% MARKS]
d[, has_peak := n_peaks > 0]

mark_summary <- d[, .(n_covered = .N,
                      n_with_peak = sum(has_peak),
                      frac = round(mean(has_peak), 3)),
                  by = .(gene, assay)]
setorder(mark_summary, gene, assay)

actb_rep <- mark_summary[gene == "ACTB" & assay == "H3K27me3"]
actb_act <- mark_summary[gene == "ACTB" & assay == "H3K4me3"]
if (nrow(actb_rep) && actb_rep$frac > 0.2)
  stop("ACTB H3K27me3 specificity check failed.", call. = FALSE)
if (nrow(actb_act) && actb_act$frac < 0.8)
  stop("ACTB H3K4me3 positive-control check failed.", call. = FALSE)

fwrite(mark_summary, file.path(OUT, "histone_marks_by_gene.csv"))
cat(sprintf("[done] 01_promoter_histone_marks.R (%d rows -> %s)\n", nrow(mark_summary), OUT))
