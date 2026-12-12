# Section-within-donor REML with donor-clustered CR2/Satterthwaite pooling
# for the GBM-Space Visium SRD5A1xAR composite across four transcriptional
# axes (Supplementary Table 14, Extended Data Fig. 9).
suppressPackageStartupMessages({
  library(here); library(data.table); library(metafor)
})
source(here("03_tissue_plausibility/helpers/hierarchy.R"))
OUT <- Sys.getenv("OUT_DIR", here("03_tissue_plausibility/outputs/hierarchical"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

d <- fread(here("03_tissue_plausibility/data_aggregates/emtab17164_gbmspace/per_section_rho.csv"))
d[, sample := section]
check_hierarchy(unique(d[, .(donor, sample)]))
stopifnot(uniqueN(d$sample) == 97L, uniqueN(d$donor) == 12L)

fit_meta <- function(z) {
  z <- as.data.frame(z[is.finite(rho) & n >= 30])
  if (anyDuplicated(z$section)) stop("Repeated section in one model")
  z$yi <- atanh(pmax(-0.999999, pmin(0.999999, z$rho)))
  z$vi <- 1 / (z$n - 3)
  m <- rma.mv(yi, vi, random = ~ 1 | donor / section, data = z, method = "REML", sparse = TRUE)
  inference <- section_cr2_inference(m, z$donor)
  data.table(
    effect = inference$effect, lo = inference$lo, hi = inference$hi, p = inference$p,
    df = inference$df, n_sections = nrow(z), n_donors = uniqueN(z$donor),
    method = "section-within-donor REML; donor CR2/Satterthwaite"
  )
}

res <- d[, fit_meta(.SD), by = axis]
res[, q := p.adjust(p, "BH")]
fwrite(res, file.path(OUT, "spatial_gbmspace_primary.csv"))
cat(sprintf("[done] 03_spatial_hierarchy.R (%d axes -> %s)\n", nrow(res), OUT))
