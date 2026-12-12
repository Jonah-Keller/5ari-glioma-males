# Extended Data Fig. 9 (Supplementary Table 14): spatial co-localization
# caterpillar plots across GBM-Space (a; 94 sections, 12 donors), Lin et al.
# (b; 31 sections, 20-donor documented subset), and TSKGA (c; 7 sections, 3 donors).
suppressPackageStartupMessages({
  library(here); library(dplyr); library(readr); library(ggplot2); library(patchwork)
})
source(here::here("03_tissue_plausibility", "helpers", "fig2_style.R"))

OUT <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "ed09_spatial_caterpillar"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
ST14 <- here::here("03_tissue_plausibility", "data_aggregates", "assembled_tissue")
AXES <- c("Proliferation", "Hypoxia", "Mesenchymal", "Angiogenesis")
AXIS_COLORS <- MODULE_PALETTE_NM[AXES]

# Caterpillar panel builder.
draw_caterpillar <- function(per, meta, gap = 3, pt_size = 0.9, seg_lw = 0.25,
                             seg_alpha = 0.5, show_ci = TRUE,
                             diamond_shape = 18, diamond_size = 3.5,
                             xlab = "per-section Spearman r  (SRD5A1\u00d7AR composite vs pathway module score)") {
  per_sorted <- per %>% arrange(axis, rho) %>% group_by(axis) %>%
    mutate(y = row_number()) %>% ungroup()
  diamond_y <- max(per_sorted$y) + gap
  p <- ggplot(per_sorted, aes(y = y, x = rho, color = axis)) +
    geom_vline(xintercept = 0, color = "grey60", linewidth = 0.3) +
    geom_segment(aes(x = lo, xend = hi, yend = y), linewidth = seg_lw, alpha = seg_alpha) +
    geom_point(size = pt_size, stroke = 0)
  if (show_ci) {
    p <- p + geom_segment(data = meta,
                          aes(x = lo, xend = hi, y = diamond_y, yend = diamond_y),
                          color = "black", linewidth = 1.2, inherit.aes = FALSE)
  }
  p <- p +
    geom_point(data = meta,
               aes(x = effect, y = diamond_y),
               color = "black", shape = diamond_shape, size = diamond_size, inherit.aes = FALSE) +
    facet_wrap(~ axis, nrow = 1, scales = "free_x") +
    scale_color_manual(values = AXIS_COLORS, guide = "none") +
    scale_y_reverse(breaks = NULL) +
    labs(x = xlab, y = NULL) +
    theme_fig2_nm(base_size = 7) +
    theme(strip.text = element_text(face = "bold", size = 7),
          panel.spacing = unit(3, "mm"),
          plot.margin = margin(5, 8, 5, 5))
  list(plot = p, per_sorted = per_sorted)
}

fisher_ci <- function(d) d %>%
  mutate(z = atanh(rho), se_z = 1 / sqrt(n - 3), lo = tanh(z - 1.96 * se_z),
         hi = tanh(z + 1.96 * se_z), axis = factor(axis, levels = AXES))

# Panel a: GBM-Space.
gs <- read_csv(here::here("03_tissue_plausibility", "data_aggregates", "emtab17164_gbmspace", "per_section_rho.csv"),
               show_col_types = FALSE) %>%
  filter(is.finite(rho)) %>%
  transmute(cohort = "GBM-Space", section, donor, axis, n, rho) %>% fisher_ci()
stopifnot(n_distinct(gs$section) == 94L, n_distinct(gs$donor) == 12L,
          sum(gs$n[gs$axis == "Proliferation"]) == 325904L)
gs_meta <- read_csv(here::here("03_tissue_plausibility", "data_aggregates", "emtab17164_gbmspace", "spatial_gbmspace_primary.csv"),
                    show_col_types = FALSE) %>%
  transmute(axis = factor(axis, levels = AXES), k = n_sections, effect, lo, hi,
            pval = p, q, df, n_donors, method)
stopifnot(nrow(gs_meta) == 4L, all(gs_meta$k == 94L), all(gs_meta$n_donors == 12L))
ra <- draw_caterpillar(gs, gs_meta, gap = 3)
p_a <- ra$plot + labs(title = "GBM-Space", tag = "a")

# Panel b: Lin et al.
lin <- read_csv(file.path(ST14, "ST14_Lin_section_correlations.csv"), show_col_types = FALSE) %>%
  filter(status == "scorable", is.finite(rho)) %>%
  transmute(cohort = "Lin", section = sample, donor, axis, n = n_complete, rho,
            documented_subset = include) %>% fisher_ci()
stopifnot(all(table(lin$axis) == 31L))
lin_meta_raw <- read_csv(file.path(ST14, "ST14_Lin_verified_subset_section_meta.csv"),
                         show_col_types = FALSE)
stopifnot(nrow(lin_meta_raw) == 4L, all(lin_meta_raw$n_donors == 20L),
          all(lin_meta_raw$n_spots == 48006L))
lin_meta <- lin_meta_raw %>%
  transmute(axis = factor(axis, levels = AXES), k = n_donors, effect = rho, lo, hi, pval = p,
            q, df, n_donors, method)
rb <- draw_caterpillar(lin, lin_meta, gap = 3)
p_b <- rb$plot + labs(title = "Lin", tag = "b")

# Panel c: TSKGA.
ts <- read_csv(file.path(ST14, "ST14_TSKGA_section_correlations.csv"), show_col_types = FALSE) %>%
  filter(is.finite(rho)) %>%
  transmute(cohort = "TSKGA", section = sample, donor, axis, n = n_complete, rho) %>% fisher_ci()
# SNU19 is excluded as the non-GBM TSKGA case.
stopifnot(n_distinct(ts$section) == 7L, n_distinct(ts$donor) == 3L, !"SNU19" %in% ts$donor,
          sum(ts$n[ts$axis == "Proliferation"]) == 23285L)
ts_meta <- read_csv(file.path(ST14, "ST14_TSKGA_cohort_descriptives.csv"), show_col_types = FALSE) %>%
  transmute(axis = factor(axis, levels = AXES), k = n_sections, effect = rho_equal_donor,
            lo = NA_real_, hi = NA_real_, n_donors, min_donor_rho, max_donor_rho)
stopifnot(nrow(ts_meta) == 4L)
rc <- draw_caterpillar(ts, ts_meta, gap = 1.5, pt_size = 1.4, seg_lw = 0.3,
                       seg_alpha = 0.6, show_ci = FALSE,
                       diamond_shape = 5, diamond_size = 2.6,
                       xlab = "per-section Spearman r  (SRD5A1\u00d7AR composite vs pathway module)")
p_c <- rc$plot + labs(title = "TSKGA", tag = "c")

title_theme <- theme(plot.title = element_text(size = 7, face = "plain", hjust = 0),
                     plot.tag = element_text(size = 9, face = "bold", family = "Arial"))
fig <- ((p_a + title_theme + theme(panel.spacing = unit(5, "mm"))) /
        (p_b + title_theme) /
        (p_c + title_theme)) +
  plot_layout(heights = c(95, 72, 50))
fig2_save(fig, "ED09_spatial_caterpillar", OUT, NM_DC_W_MM, 217)

# Source data.
sec <- bind_rows(ra$per_sorted, rb$per_sorted, rc$per_sorted) %>%
  select(cohort, section, donor, axis, n_spots = n, rho, lo, hi, documented_subset)
write_csv(sec, file.path(OUT, "ed09_sections_source_data.csv"))
dia <- bind_rows(
  gs_meta %>% mutate(cohort = "GBM-Space", marker = "Donor-aware primary (ST14)"),
  lin_meta %>% mutate(cohort = "Lin", marker = "20-patient restricted-subset sensitivity (ST14)"),
  ts_meta %>% mutate(cohort = "TSKGA", marker = "Equal-donor mean, descriptive (ST14)")) %>%
  mutate(axis = as.character(axis)) %>% relocate(cohort, axis, marker)
write_csv(dia, file.path(OUT, "ed09_diamonds_source_data.csv"))
cat("[done] ED09_spatial_caterpillar ->", OUT, "\n")
