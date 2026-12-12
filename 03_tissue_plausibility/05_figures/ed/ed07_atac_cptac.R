# Extended Data Fig. 7: TCGA bulk tumor ATAC-seq promoter accessibility (a),
# CPTAC-GBM TMT proteomics quantification frequency (b), and mRNA-protein
# Spearman concordance (c).
# Output: 03_tissue_plausibility/outputs/ed07/ED07_atac_cptac.{png,pdf,svg}
suppressPackageStartupMessages({
  library(here); library(data.table); library(ggplot2); library(patchwork)
})
source(here::here("03_tissue_plausibility", "helpers", "fig2_style.R"))

TAB     <- here::here("03_tissue_plausibility", "data_aggregates")
OUT_DIR <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "ed07"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

theme_ed7 <- function() {
  theme_fig2_nm(base_size = 7.5) +
    theme(
      text               = element_text(family = "Arial", colour = "black"),
      plot.title         = element_text(size = 9.0, face = "bold", hjust = 0,
                                        margin = margin(b = 3)),
      strip.background   = element_rect(fill = "#F4F5F6", colour = NA),
      strip.text         = element_text(size = 7.2, face = "bold", colour = "black",
                                        margin = margin(t = 3, b = 3)),
      axis.title         = element_text(size = 7.2, colour = "black"),
      axis.text          = element_text(size = 6.8, colour = "black"),
      axis.line          = element_line(linewidth = 0.38, colour = "black"),
      axis.ticks         = element_line(linewidth = 0.38, colour = "black"),
      axis.ticks.length  = unit(2.2, "pt"),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.22),
      plot.margin        = margin(2, 4, 2, 2, "mm")
    )
}

# Panel a: TCGA bulk tumor ATAC-seq (GBM n = 9, LGG n = 12).
atac_p <- fread(file.path(TAB, "tcga_atac", "per_patient_promoter.csv"))
stopifnot(nrow(atac_p) == 21L,
          sum(atac_p$project == "GBM") == 9L,
          sum(atac_p$project == "LGG") == 12L)

atac_long <- melt(atac_p,
                  id.vars = c("patient", "project"),
                  measure.vars = c("ACTB", "SRD5A1", "SRD5A3", "SRD5A2"),
                  variable.name = "gene", value.name = "acc")
atac_long[, gene := factor(gene, levels = c("ACTB", "SRD5A1", "SRD5A3", "SRD5A2"))]
atac_long[, stratum := factor(project,
                              levels = c("GBM", "LGG"),
                              labels = c("TCGA-GBM (n = 9)", "TCGA-LGG (n = 12)"))]

ATAC_COLS <- c(ACTB   = PALETTE_GREY[5],
               SRD5A1 = GENE_PALETTE_NM[["SRD5A1"]],
               SRD5A3 = GENE_PALETTE_NM[["SRD5A3"]],
               SRD5A2 = GENE_PALETTE_NM[["SRD5A2"]])

atac_med <- atac_long[, .(med = median(acc)), by = .(stratum, gene)]
atac_med[, gx := as.numeric(gene)]

pa <- ggplot(atac_long, aes(x = gene, y = acc)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.30, colour = "grey55") +
  geom_line(aes(group = patient), colour = "grey84", linewidth = 0.25, alpha = 0.80) +
  geom_point(aes(colour = gene), size = 2.0, alpha = 0.90) +
  geom_segment(data = atac_med,
               aes(x = gx - 0.22, xend = gx + 0.22, y = med, yend = med, colour = gene),
               linewidth = 0.85, lineend = "round", inherit.aes = FALSE) +
  scale_colour_manual(values = ATAC_COLS, guide = "none") +
  scale_y_continuous(labels = function(x) sub("^-", "\u2013", format(x, trim = TRUE))) +
  facet_wrap(~ stratum, nrow = 1) +
  labs(x = NULL,
       y = expression("Promoter accessibility (log"[2]*" normalized)"),
       title = "a") +
  theme_ed7() +
  theme(axis.text.x = element_text(face = "italic", size = 7.0, colour = "black"),
        panel.spacing = unit(5, "mm"))

# Panel b: CPTAC-GBM protein quantification (n = 99 tumors).
det <- fread(file.path(TAB, "cptac", "protein_detection_panel.csv"))
KEEP_PROT <- c("ACTB", "AKR1C3", "AKR1C2", "SRD5A3", "AKR1D1", "HSD11B1", "SRD5A1")
det_sub <- det[gene %in% KEEP_PROT]
det_sub[, role := fifelse(gene == "SRD5A1", "SRD5A1",
                  fifelse(gene == "SRD5A3", "SRD5A3",
                  fifelse(gene == "ACTB",   "Reference", "Androgen pathway")))]
det_sub[, role := factor(role, levels = c("SRD5A1", "SRD5A3", "Androgen pathway", "Reference"))]
det_sub[, gene := factor(gene, levels = rev(KEEP_PROT))]

PROT_COLS <- c("SRD5A1"           = GENE_PALETTE_NM[["SRD5A1"]],
               "SRD5A3"           = GENE_PALETTE_NM[["SRD5A3"]],
               "Androgen pathway" = PALETTE_GREEN[3],
               "Reference"        = PALETTE_GREY[3])

ROLE_LABS <- c("SRD5A1"           = expression(italic("SRD5A1")),
               "SRD5A3"           = expression(italic("SRD5A3")),
               "Androgen pathway" = "Androgen pathway",
               "Reference"        = "Reference")

pb <- ggplot(det_sub, aes(x = pct_detected, y = gene, fill = role)) +
  geom_col(width = 0.58, colour = NA) +
  scale_fill_manual(values = PROT_COLS, labels = ROLE_LABS, name = NULL) +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 25, 50, 75, 100),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "CPTAC-GBM tumors quantified (%)", y = NULL, title = "b") +
  theme_ed7() +
  theme(axis.text.y        = element_text(face = "italic", size = 7.0, colour = "black"),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "grey93", linewidth = 0.22),
        legend.position    = "bottom",
        legend.text        = element_text(size = 6.5),
        legend.key.size    = unit(6.5, "pt"),
        legend.spacing.x   = unit(6, "pt")) +
  guides(fill = guide_legend(nrow = 1))

# Panel c: CPTAC-GBM mRNA-protein Spearman correlation.
cor_df <- fread(file.path(TAB, "cptac", "protein_vs_mrna.csv"))
cor_df[, role := fifelse(gene == "SRD5A1", "SRD5A1",
                 fifelse(gene == "SRD5A3", "SRD5A3",
                 fifelse(gene == "TP53",   "Reference", "Androgen pathway")))]
cor_df <- cor_df[order(rho_mrna_protein)]
cor_df[, gene_ord := seq_len(.N)]
cor_labels <- lapply(seq_len(nrow(cor_df)), function(i) {
  bquote(italic(.(cor_df$gene[i])) ~ "(n = " * .(cor_df$n_with_protein[i]) * ")")
})

COR_COLS <- c("SRD5A1"           = GENE_PALETTE_NM[["SRD5A1"]],
              "SRD5A3"           = GENE_PALETTE_NM[["SRD5A3"]],
              "Androgen pathway" = PALETTE_GREEN[3],
              "Reference"        = PALETTE_GREY[5])

pc <- ggplot(cor_df, aes(x = rho_mrna_protein, y = gene_ord, colour = role)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.32, colour = "grey55") +
  geom_errorbar(aes(xmin = rho_ci_lo, xmax = rho_ci_hi),
                width = 0.14, linewidth = 0.55, orientation = "y") +
  geom_point(size = 2.5) +
  scale_colour_manual(values = COR_COLS, guide = "none") +
  scale_y_continuous(breaks = cor_df$gene_ord, labels = cor_labels,
                     expand = expansion(add = c(0.55, 0.55))) +
  scale_x_continuous(limits = c(-0.25, 1.05), breaks = c(-0.2, 0, 0.2, 0.4, 0.6, 0.8, 1.0),
                     labels = function(x) sub("^-", "\u2013", format(x, trim = TRUE))) +
  labs(x = "mRNA\u2013protein Spearman \u03c1 (95% CI)", y = NULL, title = "c") +
  theme_ed7() +
  theme(axis.text.y        = element_text(size = 6.8, colour = "black"),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "grey93", linewidth = 0.22))

# Assemble two-row composite at 183 mm width.
bottom_row <- (pb | pc) +
  plot_layout(widths = c(1.02, 1.0), guides = "collect") &
  theme(legend.position = "bottom",
        legend.margin   = margin(t = 1, b = 0))

fig <- pa / bottom_row +
  plot_layout(heights = c(1.0, 1.05))

fig2_save(fig, "ED07_atac_cptac", OUT_DIR, width_mm = NM_DC_W_MM, height_mm = 132)
fwrite(atac_long[, .(patient, project, gene, log2_accessibility = round(acc, 4))],
       file.path(OUT_DIR, "ed07_atac_source_data.csv"))
fwrite(det_sub[, .(gene, n_detected, n_samples, pct_detected, role)],
       file.path(OUT_DIR, "ed07_cptac_det_source_data.csv"))
fwrite(cor_df[, .(gene, n_with_protein, rho_mrna_protein, rho_ci_lo, rho_ci_hi, p_rho)],
       file.path(OUT_DIR, "ed07_cptac_cor_source_data.csv"))
cat(sprintf("[done] ed07_atac_cptac.R -> %s\n", OUT_DIR))
