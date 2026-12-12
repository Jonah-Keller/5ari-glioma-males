# Lin et al. 2026 Visium spatial correlations: full-roster descriptive summary
# and 20-donor documented-patient subset REML + donor CR2/Satterthwaite pooling
# (Supplementary Table 14).
suppressPackageStartupMessages({
  library(here); library(data.table); library(metafor)
})
source(here("03_tissue_plausibility/helpers/hierarchy.R"))

IN_SPOTS <- Sys.getenv("LIN_SPOTS_DIR", here("03_tissue_plausibility/outputs/lin_visium"))
MAP_FILE <- Sys.getenv("LIN_MAPPING_FILE", here("03_tissue_plausibility/data_aggregates/assembled_tissue/ST14_Lin_section_correlations.csv"))
OUT <- Sys.getenv("OUT_DIR", here("03_tissue_plausibility/outputs/lin_spatial"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

fs <- list.files(IN_SPOTS, pattern = "_spotwise[.]csv$", full.names = TRUE)
d <- rbindlist(lapply(fs, fread), fill = TRUE)
stopifnot(uniqueN(d$sample) == 32L, !anyDuplicated(d[, .(sample, barcode)]))
mapping <- unique(fread(MAP_FILE)[, .(sample, donor, verified, include)])

mods <- c(mod_prolif = "Proliferation", mod_hypoxia = "Hypoxia", mod_mes = "Mesenchymal", mod_angio = "Angiogenesis")
per <- rbindlist(lapply(names(mods), function(m) d[, {
  ok <- is.finite(srd5a1_ar_score) & is.finite(get(m))
  status <- if (!all(SRD5A1_available & AR_available)) "target_unavailable_after_processing" else
    if (sum(ok) < 30) "insufficient_complete_spots" else
    if (sd(srd5a1_ar_score[ok]) == 0 || sd(get(m)[ok]) == 0) "constant_measured_variable" else "scorable"
  list(axis = unname(mods[m]), n_complete = sum(ok),
       rho = if (status == "scorable") cor(srd5a1_ar_score[ok], get(m)[ok], method = "spearman") else NA_real_,
       status = status)
}, by = sample]))
per <- merge(per, mapping, by = "sample", all.x = TRUE)
fwrite(per, file.path(OUT, "ST14_Lin_section_correlations.csv"))

# Full-roster section-weighted descriptive point summary (no full-cohort inference)
descriptive <- per[status == "scorable", {
  section_data <- data.frame(yi = atanh(rho), vi = 1 / (n_complete - 3))
  m <- rma.uni(yi, vi, data = section_data, method = "REML")
  list(k = .N, effect = tanh(as.numeric(coef(m))), n_pos = sum(rho > 0), pct_pos = round(100 * mean(rho > 0)),
       n_spots = sum(n_complete), n_donors = NA_integer_,
       method = "section-weighted REML point summary; donor linkage incomplete; precomputed AddModuleScore values",
       inference_status = "descriptive_only_unresolved_full_cohort_donor_mapping")
}, by = axis]
fwrite(descriptive, file.path(OUT, "all_section_descriptives.csv"))

# Documented-patient verified subset (n = 20 donors, 1 scorable section per donor)
eligible <- per[verified == TRUE & include == TRUE & status == "scorable"]
stopifnot(all(eligible[, uniqueN(sample), by = .(axis, donor)]$V1 == 1L))
fit_one <- function(z) {
  z <- copy(z)
  stopifnot(uniqueN(z$donor) >= 4L)
  z[, `:=`(yi = atanh(pmax(-0.999999, pmin(0.999999, rho))), vi = 1 / (n_complete - 3))]
  m <- rma.mv(yi, vi, random = ~ 1 | donor, data = z, method = "REML", sparse = TRUE)
  inference <- section_cr2_inference(m, z$donor)
  data.table(
    rho = inference$effect, lo = inference$lo, hi = inference$hi, p = inference$p,
    df = inference$df, n_donors = uniqueN(z$donor), n_spots = sum(z$n_complete),
    method = "documented-patient subset; section REML; donor CR2/Satterthwaite"
  )
}
res <- eligible[, fit_one(.SD), by = axis]
res[, q := p.adjust(p, "BH")]
fwrite(res, file.path(OUT, "ST14_Lin_verified_subset_section_meta.csv"))
cat(sprintf("[done] 02_lin_spatial_analysis.R (%d axes -> %s)\n", nrow(res), OUT))
