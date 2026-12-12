# Figure 2a: baseline normal-brain expression of SRD5A1, SRD5A2, AR, and SRD5A3
# across healthy adult brain cell classes (Walchli unsorted scRNA-seq) and
# representative GTEx v10 normal brain regions plus prostate and liver controls.
suppressPackageStartupMessages({
  library(here); library(dplyr); library(readr)
  library(ggplot2); library(patchwork); library(grid)
})
source(here::here("03_tissue_plausibility", "helpers", "fig2_style.R"))

OUT_FIG <- Sys.getenv("FIG2_PANEL_OUT",
                      Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "fig2a")))
dir.create(OUT_FIG, recursive = TRUE, showWarnings = FALSE)

GENES <- c("SRD5A1", "SRD5A2", "AR", "SRD5A3")

# Load Walchli unsorted broad-class baseline (% cells expressing).
us <- read_csv(here::here("03_tissue_plausibility", "data_aggregates", "walchli",
                          "walchli_unsorted_summary.csv"),
               show_col_types = FALSE) %>%
  filter(condition == "adult_control_unsorted", gene %in% GENES) %>%
  mutate(cell_type = recode(cell_type, `T-cells` = "T cells"))

BROAD_KEEP <- c("Pericytes", "Stem cells", "Smooth muscle cells",
                "Endothelial cells", "Fibroblasts", "Microglia and Macrophages",
                "Oligodendrocytes", "Astrocytes", "Neurons", "T cells", "B-cells")
us <- us %>% filter(cell_type %in% BROAD_KEEP) %>%
  group_by(cell_type, gene) %>%
  summarise(val = weighted.mean(pct_expr, n_cells, na.rm = TRUE) * 100,
            n_cells = sum(n_cells),
            .groups = "drop") %>%
  mutate(section = "Brain cell classes\n(W\u00e4lchli, %)")

# Load GTEx v10 normal brain regions and positive controls (median TPM).
gtex_raw <- read_csv(here::here("03_tissue_plausibility", "data_aggregates",
                                "gtex_v10", "isoform_by_tissue.csv"),
                     show_col_types = FALSE) %>%
  filter(symbol %in% GENES)

GTEX_BRAIN_MAP <- c(
  "brain_frontal_cortex_ba9"        = "Frontal cortex (BA9)",
  "brain_hippocampus"               = "Hippocampus",
  "brain_hypothalamus"              = "Hypothalamus",
  "brain_amygdala"                  = "Amygdala",
  "brain_caudate_basal_ganglia"     = "Caudate",
  "brain_substantia_nigra"          = "Substantia nigra",
  "brain_cerebellum"                = "Cerebellum"
)
GTEX_CTRL_MAP <- c(
  "prostate" = "Prostate",
  "liver"    = "Liver"
)

gt_brain <- gtex_raw %>%
  filter(tissue %in% names(GTEX_BRAIN_MAP)) %>%
  transmute(cell_type = unname(GTEX_BRAIN_MAP[tissue]),
            gene = symbol,
            n_cells = n_donors,
            val = median_tpm,
            section = "Normal brain\n(GTEx, TPM)")

gt_ctrl <- gtex_raw %>%
  filter(tissue %in% names(GTEX_CTRL_MAP)) %>%
  transmute(cell_type = unname(GTEX_CTRL_MAP[tissue]),
            gene = symbol,
            n_cells = n_donors,
            val = median_tpm,
            section = "Pos. ctrl\n(GTEx)")

# Combine and set factor ordering.
d <- bind_rows(us, gt_brain, gt_ctrl)

broad_order <- us %>% filter(gene == "SRD5A1") %>% arrange(desc(val)) %>% pull(cell_type)
SEC_LEVELS  <- c("Brain cell classes\n(W\u00e4lchli, %)",
                 "Normal brain\n(GTEx, TPM)",
                 "Pos. ctrl\n(GTEx)")
d$cell_type <- factor(d$cell_type, levels = c(broad_order, unname(GTEX_BRAIN_MAP), unname(GTEX_CTRL_MAP)))
d$section   <- factor(d$section,   levels = SEC_LEVELS)
d$gene      <- factor(d$gene,      levels = GENES)

# Per-gene tile colors on unified 0-28 scale.
SCALE_MAX <- max(d$val, na.rm = TRUE)
gene_max <- d %>% group_by(gene) %>%
  summarise(mx = max(val, na.rm = TRUE), .groups = "drop")

color_for <- function(g, v) {
  if (SCALE_MAX <= 0) return("#FFFFFF")
  idx <- pmax(1, pmin(64, round(v / SCALE_MAX * 63) + 1))
  gene_ramp(as.character(g), 64)[idx]
}
d$tile_color <- mapply(color_for, d$gene, d$val)

fmt_val <- function(x) sprintf("%.2g", x)

# Build heatmap.
p_main <- ggplot(d, aes(x = gene, y = cell_type, fill = tile_color)) +
  geom_tile(color = "white", linewidth = 0.4) +
  scale_fill_identity() +
  facet_grid(section ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_y_discrete(limits = rev) +
  labs(x = NULL, y = NULL) +
  theme_fig2_nm(base_size = 7) +
  theme(panel.grid = element_blank(),
        axis.ticks = element_blank(),
        axis.text.x = element_text(face = "bold.italic", size = 7, family = "Arial"),
        axis.text.y = element_text(size = 6.0, family = "Arial"),
        strip.placement = "outside",
        strip.text.y.left = element_text(angle = 90, face = "bold",
                                         size = 6.0, family = "Arial", lineheight = 1.05),
        strip.background = element_blank(),
        strip.clip = "off",
        panel.spacing.y = unit(2.6, "mm"))

# Per-gene color legend strip on unified 0-28 scale.
TICK_MIN_FRAC <- 0.05
TICK_MAX_FRAC <- 0.95
make_gene_legend <- function(g) {
  mx <- gene_max$mx[gene_max$gene == g]
  frac <- mx / SCALE_MAX
  ramp <- gene_ramp(g, 64)
  ld <- data.frame(x = 1, y = seq_len(64), col = ramp)
  p <- ggplot(ld, aes(x = x, y = y, fill = col)) +
    geom_tile() + scale_fill_identity() +
    scale_y_continuous(breaks = NULL, expand = expansion(0, 0)) +
    scale_x_continuous(expand = expansion(0, 0)) +
    coord_cartesian(xlim = c(0.4, 2.7), ylim = c(0.5, 64.5), clip = "off") +
    labs(title = g, x = NULL, y = NULL) +
    theme_void(base_size = 6) +
    theme(plot.title = element_text(face = "bold.italic", size = 6.2,
                                    family = "Arial", hjust = 0.26,
                                    color = GENE_PALETTE_NM[[g]],
                                    margin = margin(b = 1.5)),
          plot.margin = margin(2, 1, 2, 1))
  if (g == GENES[1]) {
    p <- p +
      annotate("segment", x = 0.36, xend = 0.50, y = c(1.5, 63.5), yend = c(1.5, 63.5),
               color = "grey30", linewidth = 0.25) +
      annotate("text", x = 0.28, y = c(2.5, 62.5),
               label = c("0", fmt_val(SCALE_MAX)),
               hjust = 1, vjust = c(0.15, 0.85), size = 1.9, family = "Arial")
  }
  if (frac > TICK_MIN_FRAC && frac < TICK_MAX_FRAC) {
    mx_pos <- frac * 64
    p <- p +
      annotate("segment", x = 0.45, xend = 1.55, y = mx_pos, yend = mx_pos,
               color = "black", linewidth = 0.4) +
      annotate("text", x = 1.68, y = mx_pos, label = fmt_val(mx),
               hjust = 0, size = 1.85, family = "Arial")
  }
  p
}
legends <- wrap_plots(lapply(GENES, make_gene_legend), nrow = 1)

# Assemble and save.
final <- p_main / legends + plot_layout(heights = c(8.5, as.numeric(Sys.getenv("FIG2A_LEGEND_REL", 1.0))))

fig2_save(final, "fig2a_baseline_walchli", OUT_FIG,
          width_mm = as.numeric(Sys.getenv("FIG2A_W_MM", NM_DC_W_MM)),
          height_mm = as.numeric(Sys.getenv("FIG2A_H_MM", 115)))

hd <- d %>% select(section, cell_type, gene, n_cells, value = val) %>%
  arrange(section, cell_type, gene)
write_csv(hd, file.path(OUT_FIG, "fig2a_headline_numbers.csv"))
cat(sprintf("[done] a_baseline_walchli.R -> %s\n", OUT_FIG))
