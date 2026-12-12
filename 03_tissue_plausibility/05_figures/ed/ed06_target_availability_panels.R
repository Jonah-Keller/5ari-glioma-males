# Helper builders for Extended Data Fig. 6 panels b(i), c, and d: donor-resolved
# snATAC accessibility, Stepniak bulk ChIP-seq histone marks, and Oh et al.
# snRNA-seq transcript detection (sourced by ed06_gtex_chromatin.R).

build_ed06_target_availability <- function(tab_dir = here::here("03_tissue_plausibility", "data_aggregates")) {
  suppressPackageStartupMessages({
    library(data.table); library(ggplot2)
  })
  if (!exists("theme_fig2_nm", mode = "function"))
    source(here::here("03_tissue_plausibility", "helpers", "fig2_style.R"))
  GENES <- c("SRD5A1", "SRD5A2", "SRD5A3")
  REF   <- "ACTB"

  # Panel c: snATAC promoter accessibility relative to ACTB within donor.
  pai <- fread(file.path(tab_dir, "pai2025_snatac", "malignant_promoter_accessibility.csv"))
  pai <- pai[gene %in% c(GENES, REF),
             .(donor, gene, value = ins_per_kb_per_Mfrag)]
  pai[, cohort := "Pai snATAC\n(n = 6)"]

  wu <- fread(file.path(tab_dir, "wu2025", "atac_malignant_promoter.csv"))
  wu <- wu[gene %in% c(GENES, REF),
           .(donor = as.character(donor), gene, value = malignant_cp10k)]
  wu[, cohort := "Wu multiome\n(n = 6)"]

  ter <- fread(file.path(tab_dir, "terekhanova2023", "per_donor_promoter.csv"))
  ter <- ter[symbol %in% c(GENES, REF),
             .(donor = case_id, gene = symbol, value = enrichment)]
  ter[, cohort := "Terekhanova / HTAN\n(n = 18)"]

  a <- rbindlist(list(pai, wu, ter), use.names = TRUE)
  ref <- a[gene == REF, .(donor, cohort, ref = value)]
  a <- merge(a[gene != REF], ref, by = c("donor", "cohort"))
  a <- a[is.finite(ref) & ref > 0]
  a[, ratio := value / ref]
  FLOOR <- min(a[ratio > 0, ratio]) / 2
  a[, plotted := pmax(ratio, FLOOR)]
  a[, censored := ratio == 0]

  g1 <- a[cohort %like% "Wu" & gene == "SRD5A2"]
  g2 <- a[cohort %like% "Wu" & gene == "SRD5A1"]
  rom <- median(g1$value) / median(g2$value)
  if (!isTRUE(all.equal(round(rom, 4), 0.0236, tolerance = 5e-4)))
    stop("Wu SRD5A2/SRD5A1 ratio of medians mismatch: expected 0.0236, got ",
         round(rom, 4), call. = FALSE)

  a[, cohort := factor(cohort, levels = c("Pai snATAC\n(n = 6)",
                                          "Wu multiome\n(n = 6)",
                                          "Terekhanova / HTAN\n(n = 18)"))]
  a[, gene := factor(gene, levels = c("SRD5A1", "SRD5A3", "SRD5A2"))]

  p_atac <- ggplot(a, aes(gene, plotted, colour = gene)) +
    geom_point(aes(shape = censored), size = 1.35, alpha = 0.90,
               position = position_jitter(width = 0.13, height = 0, seed = 1)) +
    stat_summary(fun = median, geom = "crossbar", width = 0.52,
                 linewidth = 0.25, middle.linewidth = 0.55) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), guide = "none") +
    scale_colour_manual(values = GENE_PALETTE_NM, guide = "none") +
    scale_y_log10(breaks = c(0.001, 0.01, 0.1, 1),
                  labels = c("0.001", "0.01", "0.1", "1")) +
    facet_wrap(~ cohort, nrow = 1) +
    labs(x = NULL, y = "Accessibility relative to\nACTB in the same donor",
         title = "c") +
    theme_fig2_nm(base_size = 7.5) +
    theme(plot.title = element_text(size = 9.0, face = "bold", hjust = 0),
          strip.text = element_text(size = 6.8, face = "bold"),
          axis.text.x = element_text(size = 6.5, face = "italic", colour = "black",
                                     angle = 35, hjust = 1, vjust = 1),
          axis.text.y = element_text(size = 6.8, colour = "black"),
          axis.title.y = element_text(size = 7.2, colour = "black"),
          axis.line = element_line(linewidth = 0.40, colour = "black"),
          axis.ticks = element_line(linewidth = 0.40, colour = "black"),
          axis.ticks.length = unit(2.5, "pt"),
          plot.margin = margin(2, 2, 2, 2, "mm"))

  # Panel d: Stepniak bulk ChIP-seq promoter histone marks.
  st <- fread(file.path(tab_dir, "stepniak2021", "histone_marks_by_gene.csv"))
  MARKS <- c("H3K27me3", "H3K4me3", "H3K27ac")
  st <- st[gene %in% c(GENES, "ACTB") & assay %in% MARKS]
  st[, gene  := factor(gene,  levels = c("ACTB", "SRD5A1", "SRD5A3", "SRD5A2"))]
  st[, assay := factor(assay, levels = MARKS,
                       labels = c("H3K27me3\n(repressive)", "H3K4me3\n(active)",
                                  "H3K27ac\n(active)"))]

  p_chip <- ggplot(st, aes(assay, gene)) +
    geom_point(aes(size = n_covered, fill = frac),
               shape = 21, stroke = 0.35, colour = "#222222") +
    scale_size_area(max_size = 6.8, breaks = c(5, 10, 20),
                    name = "Samples with\nthe track (n)") +
    scale_fill_gradientn(colours = ramp_magenta(100)[1:70], limits = c(0, 1),
                         breaks = c(0, 0.5, 1), name = "Fraction\nwith a peak") +
    guides(fill = guide_colourbar(order = 1, barwidth = unit(4.5, "pt"),
                                  barheight = unit(18, "pt"),
                                  frame.colour = "#222222", frame.linewidth = 0.25),
           size = guide_legend(order = 2)) +
    labs(x = NULL, y = NULL, title = "d") +
    theme_fig2_nm(base_size = 7.5) +
    theme(plot.title = element_text(size = 9.0, face = "bold", hjust = 0),
          axis.text.y = element_text(face = "italic", size = 7.0, colour = "black"),
          axis.text.x = element_text(size = 6.5, colour = "black"),
          axis.line = element_line(linewidth = 0.40, colour = "black"),
          axis.ticks = element_line(linewidth = 0.40, colour = "black"),
          axis.ticks.length = unit(2.5, "pt"),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
          legend.key.size = unit(8, "pt"),
          legend.title = element_text(size = 6.5, face = "bold"),
          legend.text = element_text(size = 6.5),
          plot.margin = margin(2, 2, 2, 2, "mm"))

  # Panel b(i): Oh et al. snRNA-seq across six tissue contexts.
  oh <- fread(file.path(tab_dir, "oh2026_snrna", "gene_detection.csv"))
  oh <- oh[gene %in% GENES]
  CTX <- c(Cortex_control    = "Cortex\ncontrol",
           Cortex_tumor_free = "Cortex\ntumor-free",
           SVZ_control       = "SVZ\ncontrol",
           SVZ_tumor_free    = "SVZ\ntumor-free",
           SVZ_infiltrated   = "SVZ\ninfiltrated",
           Tumor             = "Tumor")
  oh <- oh[group %in% names(CTX)]
  c_dt <- oh[, .(pct = 100 * sum(n_detected) / sum(n_nuclei),
                 n_nuclei = sum(n_nuclei), n_detected = sum(n_detected)), by = .(group, gene)]
  c_dt[, ctx := factor(CTX[group], levels = unname(CTX))]
  c_dt[, gene := factor(gene, levels = GENES)]

  p_snrna <- ggplot(c_dt, aes(ctx, pct, colour = gene, group = gene)) +
    geom_line(linewidth = 0.45, alpha = 0.90) +
    geom_point(size = 1.65) +
    scale_colour_manual(values = GENE_PALETTE_NM, name = NULL) +
    scale_y_log10(breaks = c(0.03, 0.1, 0.3, 1, 3, 10),
                  labels = c("0.03", "0.1", "0.3", "1", "3", "10")) +
    scale_x_discrete(labels = function(x) gsub("\n", " ", x)) +
    labs(x = NULL, y = "% of nuclei with\n\u2265 1 count", title = "b (i)") +
    theme_fig2_nm(base_size = 7.5) +
    theme(plot.title = element_text(size = 8.5, face = "bold", hjust = 0),
          axis.text.x = element_text(size = 6.0, colour = "black", angle = 35, hjust = 1, vjust = 1),
          axis.text.y = element_text(size = 6.8, colour = "black"),
          axis.title.y = element_text(size = 7.2, colour = "black"),
          axis.line = element_line(linewidth = 0.40, colour = "black"),
          axis.ticks = element_line(linewidth = 0.40, colour = "black"),
          axis.ticks.length = unit(2.5, "pt"),
          legend.position = "none",
          plot.margin = margin(2, 2, 2, 2, "mm"))

  src <- rbindlist(list(
    a[, .(panel = "c", cohort = gsub("\n", " ", cohort), donor, gene,
          value = round(value, 4), reference_value = round(ref, 4),
          ratio = round(ratio, 5), censored)],
    st[, .(panel = "d", cohort = "Stepniak bulk ChIP", donor = NA_character_,
           gene, assay = gsub("\n", " ", as.character(assay)), n_covered, n_with_peak,
           value = frac, reference_value = NA_real_,
           ratio = NA_real_, censored = NA)][, gene := as.character(gene)],
    c_dt[, .(panel = "b(i)", cohort = gsub("\n", " ", as.character(ctx)), donor = NA_character_,
             gene = as.character(gene), value = round(pct, 4),
             reference_value = NA_real_, ratio = NA_real_, censored = NA,
             source_group = group, n_nuclei, n_detected)]),
    fill = TRUE)

  list(p_snrna = p_snrna, p_atac = p_atac, p_chip = p_chip, source_data = src)
}
