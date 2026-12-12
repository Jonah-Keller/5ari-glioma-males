# Extended Data Fig. 6: GTEx v10 normal-brain expression (a), Oh et al. snRNA
# and paired bulk SVZ-to-GBM ladder (b), snATAC accessibility (c), and Stepniak
# bulk ChIP-seq promoter histone marks (d).
suppressPackageStartupMessages({
  library(here); library(data.table); library(ggplot2); library(patchwork)
})
source(here::here("03_tissue_plausibility", "helpers", "fig2_style.R"))
source(here::here("03_tissue_plausibility", "05_figures", "ed", "ed06_target_availability_panels.R"))

TAB <- here::here("03_tissue_plausibility", "data_aggregates")
FIG <- Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "ed06"))
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)

# Panels b(i), c, and d from ed06_target_availability_panels.R.
avail <- build_ed06_target_availability(TAB)

# Panel a: GTEx v10 normal tissue across 13 brain regions and prostate control.
REGION <- c(brain_amygdala                         = "Amygdala",
            brain_anterior_cingulate_cortex_ba24   = "Anterior cingulate (BA24)",
            brain_caudate_basal_ganglia            = "Caudate",
            brain_cerebellar_hemisphere            = "Cerebellar hemisphere",
            brain_cerebellum                       = "Cerebellum",
            brain_cortex                           = "Cortex",
            brain_frontal_cortex_ba9               = "Frontal cortex (BA9)",
            brain_hippocampus                      = "Hippocampus",
            brain_hypothalamus                     = "Hypothalamus",
            brain_nucleus_accumbens_basal_ganglia  = "Nucleus accumbens",
            brain_putamen_basal_ganglia            = "Putamen",
            `brain_spinal_cord_cervical_c-1`       = "Spinal cord (C1)",
            brain_substantia_nigra                 = "Substantia nigra",
            prostate                               = "Prostate")
GENES <- c("SRD5A1", "SRD5A2", "SRD5A3")

g <- fread(file.path(TAB, "gtex_v10", "isoform_by_tissue.csv"))
g <- g[symbol %in% GENES & tissue %in% names(REGION)]
stopifnot(g[, uniqueN(tissue)] == 14, nrow(g) == 14 * 3)
g[, region := factor(REGION[tissue], levels = unname(REGION))]
g[, gene := factor(symbol, levels = GENES)]
g[, block := factor(fifelse(tissue == "prostate", "Positive\ncontrol",
                            "Brain, 13 regions"),
                    levels = c("Brain, 13 regions", "Positive\ncontrol"))]

gd <- copy(g)[, `:=`(ctx = region, tpm = median_tpm)]
pa <- ggplot(gd, aes(ctx, tpm, colour = gene)) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.35, colour = NM_GREY_MID) +
  geom_point(size = 1.75, position = position_dodge(width = 0.55)) +
  scale_colour_manual(values = GENE_PALETTE_NM, name = NULL) +
  scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = c("0.01", "0.1", "1", "10")) +
  facet_grid(~ block, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "GTEx median TPM\n(dashed: 1 TPM)", title = "a") +
  theme_fig2_nm(base_size = 7.5) +
  theme(plot.title = element_text(size = 9.0, face = "bold", hjust = 0),
        strip.text = element_text(size = 7.0, face = "bold"),
        axis.text.x = element_text(size = 6.5, colour = "black", angle = 35, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 6.8, colour = "black"),
        axis.title.y = element_text(size = 7.2, colour = "black"),
        axis.line = element_line(linewidth = 0.40, colour = "black"),
        axis.ticks = element_line(linewidth = 0.40, colour = "black"),
        axis.ticks.length = unit(2.5, "pt"),
        legend.position = "right", legend.text = element_text(size = 6.8, face = "italic"),
        legend.key.size = unit(8, "pt"),
        plot.margin = margin(2, 2, 2, 2, "mm"))

# Panel b(ii): Oh et al. paired bulk RNA-seq SVZ -> GBM ladder.
OH_REF <- Sys.getenv("OH2026_REF", here::here("data", "reference", "oh2026"))
sm <- readLines(gzfile(file.path(OH_REF, "GSE301596_series_matrix.txt.gz")))
extract_series_field <- function(tag) gsub('"', "", strsplit(grep(paste0("^!", tag), sm, value = TRUE)[1], "\t")[[1]][-1])
oh_meta <- data.table(title = extract_series_field("Sample_title"),
                      lib   = sub("Library name: ", "", extract_series_field("Sample_description")),
                      src   = extract_series_field("Sample_source_name_ch1"))
oh_meta[, patient := sub("^Patient ([^,]+),.*", "\\1", title)]
oh_meta[, tissue := fcase(grepl("^control", src, ignore.case = TRUE), "Control SVZ",
                          grepl("subventricular", src, ignore.case = TRUE), "Tumor-free SVZ",
                          grepl("[Gg]lioblastoma", src), "GBM",
                          default = NA_character_)]
oh_meta <- oh_meta[!is.na(tissue)]

oh_tpm <- fread(file.path(OH_REF, "GSE301596_TRANSCRIPTS_PER_MILLION.tsv.gz"))
setnames(oh_tpm, 1, "gene")
oh_sub <- oh_tpm[gene %in% c("SRD5A1", "AR", "SRD5A2")]
oh_long <- melt(oh_sub, id.vars = "gene", variable.name = "lib", value.name = "tpm")
oh_long[, lib := as.character(lib)]
oh_long <- merge(oh_long, oh_meta[, .(lib, patient, tissue)], by = "lib")
oh_pt <- oh_long[, .(tpm = mean(tpm)), by = .(gene, patient, tissue)]
oh_pt[, log2tpm := log2(tpm + 1)]
TISSUE_LVLS <- c("Control SVZ", "Tumor-free SVZ", "GBM")
oh_pt[, tissue := factor(tissue, levels = TISSUE_LVLS)]
oh_pt[, gene := factor(gene, levels = c("SRD5A1", "AR", "SRD5A2"))]

paired_pts <- intersect(oh_pt[tissue == "Tumor-free SVZ", unique(patient)],
                        oh_pt[tissue == "GBM", unique(patient)])
oh_pairs <- oh_pt[patient %in% paired_pts & tissue %in% c("Tumor-free SVZ", "GBM")]
oh_med <- oh_pt[, .(med = median(log2tpm)), by = .(gene, tissue)]

OH_COLS <- c(SRD5A1 = GENE_PALETTE_NM[["SRD5A1"]],
             AR     = GENE_PALETTE_NM[["AR"]],
             SRD5A2 = GENE_PALETTE_NM[["SRD5A2"]])

pb_bulk <- ggplot(oh_pt, aes(x = tissue, y = log2tpm)) +
  geom_line(data = oh_pairs, aes(group = patient), colour = "grey82", linewidth = 0.25, alpha = 0.80) +
  geom_point(aes(colour = gene), size = 1.35, alpha = 0.85,
             position = position_jitter(width = 0.08, height = 0, seed = 42)) +
  geom_errorbar(data = oh_med,
                aes(x = tissue, ymin = med, ymax = med, colour = gene),
                width = 0.48, linewidth = 0.85, inherit.aes = FALSE) +
  scale_x_discrete(limits = TISSUE_LVLS) +
  scale_colour_manual(values = OH_COLS, guide = "none") +
  facet_wrap(~ gene, nrow = 1, scales = "free_y") +
  labs(x = NULL, y = expression("Bulk SVZ\u2013GBM, log"[2]*"(TPM + 1)"), title = "b (ii)") +
  theme_fig2_nm(base_size = 7.5) +
  theme(plot.title = element_text(size = 8.5, face = "bold", hjust = 0),
        strip.background = element_rect(fill = "#F4F5F6", colour = NA),
        strip.text = element_text(size = 6.8, face = "bold.italic", colour = "black"),
        axis.text.x = element_text(size = 6.0, colour = "black", angle = 35, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 6.5, colour = "black"),
        axis.title.y = element_text(size = 6.8, colour = "black"),
        axis.line = element_line(linewidth = 0.38, colour = "black"),
        axis.ticks = element_line(linewidth = 0.38, colour = "black"),
        axis.ticks.length = unit(2.2, "pt"),
        panel.grid.major.x = element_blank(),
        panel.spacing = unit(3.5, "mm"),
        plot.margin = margin(2, 2, 2, 4, "mm"))

# Assemble composite figure.
row2 <- (avail$p_snrna | pb_bulk) + plot_layout(widths = c(0.95, 1.25))
fig <- pa / row2 / ((avail$p_atac | avail$p_chip) + plot_layout(widths = c(1.42, 1))) +
  plot_layout(heights = c(1.02, 0.98, 1.04))
fig2_save(fig, "ED06_gtex_chromatin", FIG, width_mm = NM_DC_W_MM, height_mm = 204)

# Source data.
fwrite(rbindlist(list(
  g[order(block, region, gene),
    .(panel = "a", dataset = "GTEx v10", tissue, region = as.character(region),
      role = fifelse(tissue == "prostate", "positive control", "brain"),
      gene = as.character(gene), n_donors, median_tpm, q25_tpm = q25,
      q75_tpm = q75, max_tpm, n_donors_over_1tpm = n_over_1tpm,
      pct_donors_over_1tpm = pct_over_1tpm)],
  avail$source_data[panel == "b(i)"],
  oh_pt[order(gene, tissue, patient),
        .(panel = "b(ii)", dataset = "Oh 2026 bulk RNA-seq (GSE301596)",
          tissue = as.character(tissue), gene = as.character(gene),
          donor = as.character(patient),
          value = round(log2tpm, 6))],
  avail$source_data[panel != "b(i)"][order(panel)]
), fill = TRUE),
file.path(FIG, "ed06_gtex_chromatin_source_data.csv"))
cat(sprintf("[done] ed06_gtex_chromatin.R -> %s\n", FIG))
