# TSKGA Visium GBM section correlations and equal-donor descriptive summaries
# on published-QC spots (n = 3 donors, 7 GBM sections; ST14, Extended Data Fig. 9).
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })
root <- here::here()
meta_dir <- Sys.getenv("TSKGA_META_DIR", file.path(root, "data/reference/tskga_meta"))
out <- Sys.getenv("OUT_DIR", file.path(root, "03_tissue_plausibility/outputs/tskga_spatial"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

mapping <- as.data.table(fromJSON(file.path(meta_dir, "section_donor_crosswalk.json")))
mapping <- mapping[cohort == "TSKGA", .(sample = section, donor = donor_id, source_slide, diagnosis, gbm_eligible)]
stopifnot(nrow(mapping) == 8L, !anyDuplicated(mapping$sample), !anyNA(mapping$donor))

d <- fread(Sys.getenv("TSKGA_SPOTWISE_CSV", file.path(root, "data/interim/tskga_spotwise.csv")))
stopifnot(!anyDuplicated(d[, .(sample, barcode)]), all(d$sample %in% mapping$sample))
d <- merge(d, mapping, by = "sample", all.x = TRUE)

pub <- fread(file.path(meta_dir, "tskga_meta_visium.csv"), sep = "\t")
pub <- pub[, .(source_slide = orig.ident, barcode = bc, published_donor = sample, AF, source)]
stopifnot(!anyDuplicated(pub[, .(source_slide, barcode)]))
d <- merge(d, pub, by = c("source_slide", "barcode"), all.x = TRUE)
d[, published_qc := !is.na(published_donor)]
stopifnot(all(d[published_qc == TRUE, donor == published_donor]), nrow(d) == 28740L)

gbm <- d[gbm_eligible & published_qc]
stopifnot(nrow(gbm) == 23285L, uniqueN(gbm$sample) == 7L, uniqueN(gbm$donor) == 3L)

axes <- c(mod_prolif = "Proliferation", mod_hypoxia = "Hypoxia", mod_mes = "Mesenchymal", mod_angio = "Angiogenesis")
sections <- rbindlist(lapply(names(axes), function(col) {
  ans <- gbm[, {
    ok <- is.finite(joint) & is.finite(get(col)); x <- joint[ok]; y <- get(col)[ok]
    valid <- length(x) >= 30 && sd(x) > 0 && sd(y) > 0
    list(n_complete = sum(ok),
         rho = if (valid) cor(x, y, method = "spearman") else NA_real_)
  }, by = .(sample, donor)]
  ans[, axis := axes[[col]]]; ans
}))
fwrite(sections, file.path(out, "ST14_TSKGA_section_correlations.csv"))

donors <- sections[, .(
  n_sections = .N, n_estimable = sum(is.finite(rho)), n_spots = sum(n_complete),
  rho = if (all(is.finite(rho))) tanh(mean(atanh(pmax(-.999999, pmin(.999999, rho))))) else NA_real_
), by = .(axis, donor)]
summary_dt <- donors[, .(
  n_donors = .N, n_sections = sum(n_sections), n_spots = sum(n_spots),
  rho_equal_donor = if (all(is.finite(rho))) tanh(mean(atanh(pmax(-.999999, pmin(.999999, rho))))) else NA_real_,
  min_donor_rho = min(rho), max_donor_rho = max(rho)
), by = axis]
fwrite(summary_dt, file.path(out, "ST14_TSKGA_cohort_descriptives.csv"))
cat(sprintf("[done] 03_tskga_spatial_analysis.R (%d axes -> %s)\n", nrow(summary_dt), out))
