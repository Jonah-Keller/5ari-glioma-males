# Supplementary Fig. 2: donor-resolved nuclear detection of steroidogenic-pathway
# transcripts in paired SVZ and tumor (Kim et al. 2025, GSE217892; 5 donors).
# Output: 03_tissue_plausibility/outputs/supp_fig2_steroid_pathway/SuppFig2_steroid_pathway.{pdf,png,svg}
suppressPackageStartupMessages({
  library(here); library(data.table); library(ggplot2)
})
source(here::here("03_tissue_plausibility", "helpers", "fig2_style.R"))

TAB <- here::here("03_tissue_plausibility", "data_aggregates")
FIG <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "supp_fig2_steroid_pathway"))
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

d <- fread(file.path(TAB, "kim2025", "steroidogenic_pathway.csv"))

STEP <- c(STAR    = "de novo", CYP11A1 = "de novo", CYP17A1 = "de novo",
          HSD3B1  = "de novo", HSD3B2  = "de novo",
          HSD17B3 = "terminal", AKR1C3 = "terminal", SRD5A1 = "terminal",
          AR      = "receptor",
          CYP19A1 = "contrast", SRD5A2 = "floor")
d <- d[gene %in% names(STEP)]
d[, step := factor(STEP[gene],
                   levels = c("de novo", "terminal", "receptor", "contrast", "floor"),
                   labels = c("de novo synthesis\n(cholesterol \u2192 androgen)",
                              "terminal conversion",
                              "receptor", "contrast", "assay floor"))]
d[, gene := factor(gene, levels = names(STEP))]
d[, tissue := factor(tissue, levels = c("SVZ", "Tumor"),
                     labels = c("SVZ", "Tumor"))]

pool <- d[, .(pct = 100 * sum(n_detected) / sum(n_nuclei),
              n_detected = sum(n_detected), n_nuclei = sum(n_nuclei)),
          by = .(gene, step, tissue)]

flo <- pool[gene == "SRD5A2", .(tissue, floor = pct)]
pool <- merge(pool, flo, by = "tissue")
pool[, fold_over_floor := pct / floor]

s1 <- pool[gene == "SRD5A1"][order(tissue)]
if (!isTRUE(all.equal(round(s1$fold_over_floor, 0), c(42, 40), tolerance = 1.5)))
  stop("SRD5A1 fold-over-floor is ", paste(round(s1$fold_over_floor, 1), collapse = "/"),
       "; expected 42x (SVZ) and 40x (tumor).", call. = FALSE)

dn <- pool[step %like% "de novo"]
if (any(dn$fold_over_floor > 3))
  stop("a de novo gene exceeds 3x the floor", call. = FALSE)

d[, pct_donor := 100 * n_detected / n_nuclei]
Y_FLOOR <- 0.006
d[, zero_donor := pct_donor == 0]
d[, pct_plot := pmax(pct_donor, Y_FLOOR)]

p <- ggplot(pool, aes(gene, pct)) +
  geom_rect(data = unique(pool[, .(tissue, floor)]), inherit.aes = FALSE,
            aes(xmin = -Inf, xmax = Inf, ymin = Y_FLOOR * 0.85, ymax = floor),
            fill = "grey88", alpha = 0.55) +
  geom_hline(data = unique(pool[, .(tissue, floor)]), inherit.aes = FALSE,
             aes(yintercept = floor), linewidth = 0.3, colour = "grey45",
             linetype = "22") +
  geom_point(data = d, aes(gene, pct_plot, shape = zero_donor),
             colour = "grey55", size = 0.9, stroke = 0.30,
             position = position_jitter(width = 0.14, height = 0, seed = 1)) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), guide = "none") +
  geom_point(aes(fill = step), shape = 21, colour = "#222222", stroke = 0.35, size = 2.6) +
  scale_fill_manual(values = c(NM_GREY_MID, GENE_PALETTE_NM[["SRD5A1"]],
                               GENE_PALETTE_NM[["AR"]], NM_GREY_LIGHT,
                               GENE_PALETTE_NM[["SRD5A2"]]),
                    name = NULL) +
  scale_y_log10(breaks = c(0.01, 0.1, 1, 10),
                labels = c("0.01", "0.1", "1", "10")) +
  coord_cartesian(ylim = c(Y_FLOOR * 0.85, NA)) +
  facet_wrap(~ tissue, nrow = 1) +
  labs(x = NULL, y = "% of nuclei with \u2265 1 count") +
  theme_fig2_nm(base_size = 7.5) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 6.8,
                                   face = "italic", colour = "black"),
        axis.text.y = element_text(size = 6.8, colour = "black"),
        axis.title.y = element_text(size = 7.2, colour = "black"),
        axis.line = element_line(linewidth = 0.40, colour = "black"),
        axis.ticks = element_line(linewidth = 0.40, colour = "black"),
        axis.ticks.length = unit(2.5, "pt"),
        legend.position = "right",
        legend.text = element_text(size = 6.5, lineheight = 1.0, colour = "black"),
        legend.key.size = unit(9, "pt"),
        strip.text = element_text(size = 7.5, face = "bold"),
        plot.margin = margin(2, 2, 2, 2, "mm"))

fig2_save(p, "SuppFig2_steroid_pathway", FIG, width_mm = NM_DC_W_MM, height_mm = 72)

fwrite(pool[order(tissue, step, gene),
            .(tissue, step = gsub("\n", " ", as.character(step)), gene,
              pct = round(pct, 4),
              floor_srd5a2 = round(floor, 4),
              fold_over_floor = round(fold_over_floor, 2),
              n_detected, n_nuclei)],
       file.path(FIG, "supp_fig2_source_data.csv"))

fwrite(d[, .(donor, tissue, gene, n_detected, n_nuclei, pct_donor)],
       file.path(FIG, "supp_fig2_donor_source_data.csv"))
cat(sprintf("[done] supp_fig2_steroid_pathway.R -> %s\n", FIG))
