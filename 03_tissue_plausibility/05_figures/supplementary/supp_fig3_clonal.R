# Supplementary Fig. 3: SRD5A1 detection across CNV-defined malignant subclones
# in Wu 2025 Multiome (n = 4) and Oh 2026 primary GBM (n = 4; ST13).
# Output: 03_tissue_plausibility/outputs/supp_fig3_clonal/SuppFig3_clonal.{pdf,png,svg}
source(here::here("03_tissue_plausibility", "helpers", "fig2_style.R"))
source(here::here("03_tissue_plausibility", "02_cellular_and_clonal", "04_clonal_cnv", "helpers_clonal.R"))

TAB <- here::here("03_tissue_plausibility", "data_aggregates", "clonal_srd5a1")
OUT_DIR <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "supp_fig3_clonal"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

SETS <- c(wu_multiome = "Wu 2025", oh_gbmp = "Oh 2026")
ST_SETS <- c(wu_multiome = "Wu 2025 Multiome", oh_gbmp = "Oh 2026 primary GBM")
read_clonal_csv <- function(f) fread(file.path(TAB, f), colClasses = c(donor = "character"))
SUB <- read_clonal_csv("per_subclone_tests.csv")[set %in% names(SETS)]
DON <- read_clonal_csv("donor_gene_summary.csv")[set %in% names(SETS)]
GATE <- read_clonal_csv("detection_gate.csv")[set %in% names(SETS)]
LVL <- fread(file.path(TAB, "donor_level_summary.csv"))

tested <- DON[tested == TRUE]
sr <- SUB
pts <- merge(sr, tested[, .(set, donor, K_testable)], by = c("set", "donor"))

# Check ST13 summary counts before plotting.
stopifnot(nrow(tested) == 8L, all(table(tested$set) == 4L),
          nrow(pts) == 45L, !any(pts$below_null),
          all(pts[, .N, by = .(set, donor)][order(set, donor)]$N ==
              tested[order(set, donor)]$K_testable))
comb <- LVL[scope == "Wu 2025 Multiome + Oh 2026"]
stopifnot(comb$tested == 8, comb$all_subclones == 8, comb$subclones_tested == 45,
          comb$subclones_below == 0, abs(comb$ci_lo - 0.631) < 1e-9, comb$ci_hi == 1)

# Recompute abundance-matched null quantiles per testable subclone.
band_rows <- list()
for (i in seq_len(nrow(tested))) {
  set_i <- tested$set[i]; don_i <- tested$donor[i]
  CL <- fread(donor_file(set_i, don_i, "clones.tsv.gz"))
  m <- readRDS(donor_file(set_i, don_i, "counts.rds"))[, CL$cell, drop = FALSE]
  B <- m > 0; N <- ncol(B)
  D <- Matrix::rowSums(B) / N
  g <- rownames(B)
  pool <- D > 0 & !grepl("^MT-|^RPL|^RPS", g) & !g %in% NULL_POOL_EXCLUDE
  DT <- D[TARGET]
  band <- which(pool & abs(D - DT) <= NULL_BAND * DT)
  ps <- pts[set == set_i & donor == don_i]
  thr <- ALPHA / ps$K_testable[1]
  for (s in ps$subclone) {
    idx <- CL$subclone == s
    rb <- Matrix::rowSums(B[band, idx, drop = FALSE]) / sum(idx) / D[band]
    q <- quantile(rb, c(0.025, 0.975, thr), names = FALSE)
    band_rows[[length(band_rows) + 1L]] <- data.table(set = set_i, donor = don_i, subclone = s,
      band_m_check = length(band), null_lo = q[1], null_hi = q[2], flag_threshold = q[3])
  }
  rm(m, B); invisible(gc())
}
bands <- rbindlist(band_rows)
pts <- merge(pts, bands, by = c("set", "donor", "subclone"))
stopifnot(all(pts$band_m_check == pts$n_matched_genes),
          all(abs(round(pts$flag_threshold, 4) - pts$resolution_r) < 1e-4))

# Assemble plotting frame.
gate <- GATE[, .(set, donor, D_tumor = detection_frac)]
pts <- merge(pts, gate, by = c("set", "donor"))
pts[, cohort := SETS[set]]
pts[, facet := sprintf("%s\n%s", cohort, donor)]
ord <- pts[, .(D = D_tumor[1]), by = .(set, donor, facet)][
  order(match(set, names(SETS)), donor)]
pts[, facet := factor(facet, levels = ord$facet)]
pts[, x := as.integer(sub("^S", "", subclone))]
pts[, x := frank(x, ties.method = "dense"), by = .(set, donor)]
YMAX <- 3.3
stopifnot(max(pts$r_hi) <= YMAX, max(pts$null_hi) <= YMAX)

MAG <- GENE_PALETTE_NM[["SRD5A1"]]
K_BAND <- "Abundance-matched genes, 2.5\u201397.5%"
K_TICK <- "Loss threshold (band quantile 0.05/K)"
K_PT <- c(`FALSE` = "SRD5A1 (Wilson 95% CI)", `TRUE` = "SRD5A1 above null")
p <- ggplot(pts, aes(x = x)) +
  geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.25, linetype = "dashed") +
  geom_rect(aes(xmin = x - 0.36, xmax = x + 0.36, ymin = null_lo, ymax = null_hi, fill = K_BAND),
            colour = NA) +
  geom_segment(aes(x = x - 0.36, xend = x + 0.36, y = flag_threshold, yend = flag_threshold,
                   linetype = K_TICK),
               colour = "black", linewidth = 0.45) +
  geom_linerange(aes(ymin = r_lo, ymax = r_hi), colour = MAG, linewidth = 0.35) +
  geom_point(aes(y = r, shape = enriched), colour = MAG, fill = MAG, size = 1.3, stroke = 0.4) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), labels = K_PT, name = NULL) +
  scale_fill_manual(values = setNames(PALETTE_GREY[3], K_BAND), name = NULL) +
  scale_linetype_manual(values = setNames("solid", K_TICK), name = NULL) +
  guides(shape = guide_legend(order = 1, override.aes = list(size = 1.8)), fill = guide_legend(order = 2),
         linetype = guide_legend(order = 3)) +
  facet_grid(. ~ facet, scales = "free_x", space = "free_x") +
  scale_x_continuous(breaks = NULL, expand = expansion(add = 0.55)) +
  scale_y_continuous(limits = c(0, YMAX), breaks = 0:3,
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "CNV-defined malignant subclones (largest to smallest)",
       y = "SRD5A1 detection,\nsubclone / tumor") +
  theme_fig2_nm(base_size = 7) +
  theme(panel.grid.major.x = element_blank(),
        panel.spacing.x = unit(1.2, "mm"),
        strip.text = element_text(size = 6, lineheight = 0.95),
        axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = "bottom", legend.box = "horizontal",
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(t = -2),
        plot.margin = margin(2, 3, 2, 2))

W_MM <- NM_DC_W_MM; H_MM <- 90
fig2_save(p, "SuppFig3_clonal", OUT_DIR, W_MM, H_MM)

# Source data.
src <- pts[order(facet, x), .(cohort, tumor = donor, subclone,
  n_malignant_nuclei = n, n_SRD5A1_pos = n_pos,
  tumor_SRD5A1_detection = D_tumor, SRD5A1_detection = subclone_det,
  relative_detection_r = r, r_wilson_lo = r_lo, r_wilson_hi = r_hi,
  null_2.5pct = round(null_lo, 4), null_97.5pct = round(null_hi, 4),
  flag_threshold = round(flag_threshold, 4), matched_genes = n_matched_genes,
  alpha_K = alpha_K, P_low, below_null, enriched)]
fwrite(src, file.path(OUT_DIR, "supp_fig3_source_data.csv"))

# Combined clonal summary table (per-subclone, per-tumor, and donor-level summary rows).
resolution_label <- function(q) fifelse(q == 0, "could not flag any loss (threshold 0)",
                                fifelse(q >= 0.5, "could flag a 2-fold loss",
                                fifelse(q < 0.25, "could flag only loss to < 25% of tumor rate",
                                        "could flag loss to < 50% of tumor rate, not a 2-fold loss")))
st_sub <- sr[donor %in% tested$donor, .(row_type = "subclone",
  cohort = ST_SETS[set], tumor = donor, subclone,
  n_malignant_nuclei = n, n_SRD5A1_pos = n_pos, SRD5A1_detection = subclone_det,
  SRD5A1_detection_lo = subclone_det_lo, SRD5A1_detection_hi = subclone_det_hi,
  relative_detection_r = r, testable = TRUE, P_low, alpha_K, below_null, enriched, set, donor)]
st_sub <- merge(st_sub, pts[, .(set, donor, subclone, null_2.5pct = round(null_lo, 4),
  null_97.5pct = round(null_hi, 4), flag_threshold = round(flag_threshold, 4))],
  by = c("set", "donor", "subclone"), all.x = TRUE)
st_sub[, resolution_flag := resolution_label(flag_threshold)]

don <- DON[tested == TRUE]
don <- merge(don, GATE[, .(set, donor, n_nuclei, n_pos, detection_frac,
                           detection_ci_lo, detection_ci_hi)],
             by = c("set", "donor"))
don[, status := "tested"]
rs <- pts[, .(res_median = median(flag_threshold), res_worst = min(flag_threshold),
              min_r = min(r)), by = .(set, donor)]
don <- merge(don, rs, by = c("set", "donor"), all.x = TRUE)
st_don <- don[, .(row_type = "tumor", cohort = ST_SETS[set], tumor = donor, subclone = NA_character_,
  n_malignant_nuclei = n_nuclei, n_SRD5A1_pos = n_pos, SRD5A1_detection = detection_frac,
  SRD5A1_detection_lo = detection_ci_lo, SRD5A1_detection_hi = detection_ci_hi,
  relative_detection_r = NA_real_, testable = tested, P_low = NA_real_, alpha_K = NA_real_,
  below_null = n_below > 0, enriched = n_enriched > 0,
  null_2.5pct = NA_real_, null_97.5pct = NA_real_, flag_threshold = round(res_worst, 4),
  resolution_flag = sprintf("lowest subclone r %.2f; median / worst flag threshold %.2f / %.2f",
                            min_r, res_median, res_worst),
  K_testable, n_subclones_below = n_below, n_subclones_enriched = n_enriched,
  matched_genes = n_matched_genes, status)]

lv <- LVL[scope %in% c("Wu 2025 Multiome", "Oh 2026 primary GBM", "Wu 2025 Multiome + Oh 2026")]
st_lvl <- lv[, .(row_type = "donor_level_summary",
  cohort = scope,
  tumor = NA_character_, subclone = NA_character_,
  tumors_tested = tested, tumors_all_subclones = all_subclones,
  proportion = prop, cp95_lo = ci_lo, cp95_hi = ci_hi,
  subclones_tested, subclones_below, tumors_with_enriched_subclone = donors_enriched,
  status = reading)]

st <- rbindlist(list(st_lvl, st_don[order(cohort, tumor)],
                     st_sub[order(cohort, tumor, subclone)][, !c("set", "donor")]),
                fill = TRUE)
setcolorder(st, c("row_type", "cohort", "tumor", "subclone", "status"))
fwrite(st, file.path(OUT_DIR, "supp_fig3_clonal_summary.csv"))
cat("[done] supp_fig3_clonal ->", OUT_DIR, "\n")
