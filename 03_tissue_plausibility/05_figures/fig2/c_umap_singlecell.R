# Figure 2c: 2x2 single-cell UMAP grid (GBmap top, Walchli GBM bottom; cell
# lineages left, SRD5A1 expression right). Joins published Walchli UCSC Cell
# Browser UMAP coordinates with Seurat-normalized SRD5A1 expression.
suppressPackageStartupMessages({
  library(here); library(dplyr); library(readr); library(ggplot2)
  library(patchwork); library(ggrastr)
})
source(here::here("03_tissue_plausibility", "helpers", "fig2_style.R"))

OUT_FIG <- Sys.getenv("FIG2_PANEL_OUT", here::here("03_tissue_plausibility", "outputs", "fig2c"))
dir.create(OUT_FIG, recursive = TRUE, showWarnings = FALSE)

# Broad-category palette across nine cell lineages.
# Hue family encodes broad lineage; shade encodes sub-bin within lineage.
#   magenta = malignant
#   olive  = myeloid       (TAM/Microglia dark, Neutrophil light)
#   indigo = vascular      (Endothelial dark, Pericyte/SMC mid, Fibroblast light)
#   green  = neural/lymph  (Oligodendrocyte dark, Lymphoid T/B/NK light)
#   grey   = other
BROAD_PALETTE <- c(
  `Malignant`         = PALETTE_MAGENTA[4],   # magenta #AA457E
  `TAM / Microglia`   = PALETTE_OLIVE[4],     # mid-olive #878135
  `Neutrophil`        = PALETTE_OLIVE[2],     # light olive #D2CA57
  `Endothelial`       = PALETTE_INDIGO[4],    # indigo #454CAA
  `Pericyte / SMC`    = PALETTE_INDIGO[3],    # mid-indigo #6974C0
  `Fibroblast`        = PALETTE_INDIGO[2],    # light indigo #8E99D0
  `Oligodendrocyte`   = PALETTE_GREEN[4],     # dark green #348557
  `Lymphoid (T/B/NK)` = PALETTE_GREEN[2],     # light green #58D58E
  `Other`             = PALETTE_GREY[5]       # grey  #7B8285
)
BROAD_LEVELS <- names(BROAD_PALETTE)

# SRD5A1 panel ramp: pink-to-magenta so non-expressing cells remain visible
# on the manifold while expressing cells stand out via saturation and size.
SRD5A1_RAMP_VIS <- colorRampPalette(c(
  "#F3D0E1",   # pale pink (zero/baseline)
  "#E799C1",   # mid pink
  "#DA5BA2",   # rose
  "#AA457E",   # magenta core
  "#792F58",   # dark magenta
  "#471833"    # near-black magenta
))(64)

# GBmap UMAP (top row).
gb <- read_csv(Sys.getenv("GBM_GBMAP_UMAP_CSV", here::here("data", "interim", "cellxgene_donor", "cellxgene_umap_subsample.csv")),
               show_col_types = FALSE)

map_gbmap_lineage <- function(x) {
  case_when(
    x %in% c("MES-like","AC-like","OPC-like","NPC-like",
             "Stem cell tumor","Differentiated tumor",
             "Prolif stemcell tumor") ~ "Malignant",
    x %in% c("TAM-BDM","TAM-MG","Microglia","BDM-like","Mono","CD16 Mono") ~ "TAM / Microglia",
    x %in% c("Neutrophil")                                                  ~ "Neutrophil",
    x %in% c("Endothelial")                                                 ~ "Endothelial",
    x %in% c("Mural cell","Pericyte")                                       ~ "Pericyte / SMC",
    x %in% c("Fibroblast")                                                  ~ "Fibroblast",
    x %in% c("Oligodendrocyte","OPC")                                       ~ "Oligodendrocyte",
    x %in% c("CD4 T","CD8 T","NK","B","Plasma B","Plasmablast",
             "Treg","MAIT","CD8 TCM","B intermediate")                      ~ "Lymphoid (T/B/NK)",
    TRUE ~ "Other")
}
gb$broad <- factor(map_gbmap_lineage(gb$annotation_level_3), levels = BROAD_LEVELS)

# Walchli GBM (bottom row): published UMAP coordinates and curated clusters
# joined by barcode to Seurat-normalized SRD5A1 expression from 03_walchli_umap.R.
WAL_DIR    <- Sys.getenv("GBM_WAL_PUBLISHED_DIR", here::here("data", "reference", "walchli", "unsorted", "gbm"))
UMAP_PATH  <- file.path(WAL_DIR, "UMAP.coords.tsv.gz")
META_PATH  <- file.path(WAL_DIR, "meta.tsv")
EXPR_CSV   <- Sys.getenv("GBM_WAL_EXPR_CSV", here::here("03_tissue_plausibility", "outputs", "walchli_unsorted", "walchli_gbm_umap.csv"))

# Published UMAP coords (barcode, x, y) from UCSC Cell Browser
wal_umap <- read_tsv(UMAP_PATH, col_names = c("barcode","umap_1","umap_2"),
                     show_col_types = FALSE)
# Published meta (curated Cell_clusters labels)
wal_meta <- read_tsv(META_PATH, show_col_types = FALSE) %>%
  rename(barcode = Cell, cell_type = Cell_clusters) %>%
  select(barcode, cell_type)
# Keep barcode and SRD5A1 from EXPR_CSV.
wal_expr <- read_csv(EXPR_CSV, show_col_types = FALSE) %>%
  select(barcode, SRD5A1)

# A failed expression join is missing data, not biological non-detection.
stopifnot(!anyDuplicated(wal_umap$barcode), !anyDuplicated(wal_meta$barcode),
          !anyDuplicated(wal_expr$barcode))
stopifnot(!anyNA(wal_umap$barcode), !anyNA(wal_meta$barcode), !anyNA(wal_expr$barcode))
if (nrow(anti_join(wal_umap, wal_meta, by = "barcode"))) {
  stop("Published Wälchli coordinates have unmatched metadata.")
}
wl <- wal_umap %>%
  inner_join(wal_meta, by = "barcode") %>%
  left_join(wal_expr, by = "barcode")
missing_expr <- wl %>% filter(!is.finite(SRD5A1))
if (nrow(missing_expr)) {
  if (Sys.getenv("GBM_WAL_MISSING_EXPR_POLICY", "error") != "exclude") {
    stop("Published Wälchli UMAP has missing expression matches. Set GBM_WAL_MISSING_EXPR_POLICY=exclude to omit these cells from both panels.")
  }
  warning("Excluding ", nrow(missing_expr), " cells with unavailable expression from both Wälchli panels; these are not zero-expression observations.")
  wl <- wl %>% filter(is.finite(SRD5A1))
}
stopifnot(nrow(wl) > 0, all(is.finite(wl$umap_1)), all(is.finite(wl$umap_2)))

# Wälchli atlas has source-data spelling quirks: "MacrophAges" (capital A),
# "Neutrophiles" (extra e), and "Tumor stem cells" rather than "Stem cells".
# Mapping carries the literal labels so cells aren't silently dropped to Other.
map_walchli_lineage <- function(x) {
  case_when(
    x %in% c("Tumor cells","Tumor stem cells")                            ~ "Malignant",
    x %in% c("Microglia and MacrophAges","Microglia and Macrophages",
             "Mast cells")                                                ~ "TAM / Microglia",
    x %in% c("Neutrophiles","Neutrophils")                                ~ "Neutrophil",
    x %in% c("Endothelial cells")                                         ~ "Endothelial",
    x %in% c("Pericytes","Smooth muscle cells")                           ~ "Pericyte / SMC",
    x %in% c("Fibroblasts")                                               ~ "Fibroblast",
    x %in% c("Oligodendrocytes")                                          ~ "Oligodendrocyte",
    x %in% c("T cells","T-cells","B-cells","NK cells")                    ~ "Lymphoid (T/B/NK)",
    TRUE ~ "Other")
}
wl$broad <- factor(map_walchli_lineage(wl$cell_type), levels = BROAD_LEVELS)

# Panel builders with square aspect ratio.
base_umap_theme <- function(base = 6) {
  theme_fig2_nm(base_size = base) +
    theme(panel.grid = element_blank(),
          axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title = element_blank(),
          aspect.ratio = 1,
          plot.title = element_text(face = "bold", hjust = 0.5,
                                    size = base + 1, family = "Arial"),
          legend.position = "right",
          legend.key.size = unit(2.5, "mm"),
          legend.text = element_text(size = base - 0.5, family = "Arial"),
          legend.title = element_blank())
}

panel_cluster <- function(d, title, pt_size = 0.08, pt_alpha = 0.55) {
  ggplot(d, aes(umap_1, umap_2, color = broad)) +
    ggrastr::geom_point_rast(size = pt_size, alpha = pt_alpha, stroke = 0,
                             raster.dpi = 600, show.legend = TRUE) +
    scale_color_manual(values = BROAD_PALETTE, limits = BROAD_LEVELS, drop = FALSE,
                       guide = guide_legend(override.aes =
                                              list(size = 1.5, alpha = 1),
                                            ncol = 1)) +
    labs(title = title) +
    base_umap_theme()
}

# SRD5A1 expression panel using color saturation and point size scaling.
panel_srd5a1 <- function(d, title, scale_label) {
  # Wälchli is already Seurat LogNormalize output; GBmap is supplied atlas X.
  stopifnot(all(is.finite(d$SRD5A1)), all(d$SRD5A1 >= 0))
  d2 <- d %>% mutate(SRD5A1_disp = SRD5A1) %>%
    arrange(SRD5A1_disp)   # high values drawn last/on-top
  mx <- max(d2$SRD5A1_disp, na.rm = TRUE)
  ggplot(d2, aes(umap_1, umap_2, color = SRD5A1_disp, size = SRD5A1_disp)) +
    ggrastr::geom_point_rast(alpha = 0.85, stroke = 0, raster.dpi = 600) +
    scale_color_gradientn(colors = SRD5A1_RAMP_VIS,
                          limits = c(0, mx),
                          breaks = c(0, mx),
                          labels = c("0", sprintf("%.1f", mx)),
                          name = scale_label) +
    scale_size_continuous(range = c(0.20, 1.10), guide = "none") +
    labs(title = title) +
    base_umap_theme() +
    theme(legend.title = element_text(size = 5, family = "Arial"))
}

# Uniform point size and alpha across both atlases.
UMAP_PT_SIZE  <- 0.20
UMAP_PT_ALPHA <- 0.70
TTL <- c("GBmap cell types", "GBmap SRD5A1", "Wälchli cell types", "Wälchli SRD5A1")
p_gb_clust <- panel_cluster(gb, TTL[1],
                            pt_size = UMAP_PT_SIZE, pt_alpha = UMAP_PT_ALPHA)
p_gb_srd   <- panel_srd5a1 (gb, TTL[2], "GBmap log-\nnormalized\n(as supplied)")
p_wl_clust <- panel_cluster(wl, TTL[3],
                            pt_size = UMAP_PT_SIZE, pt_alpha = UMAP_PT_ALPHA)
p_wl_srd   <- panel_srd5a1 (wl, TTL[4], "Wälchli\nln(1 + CP10k)")

# Attach each SRD5A1 colorbar directly beside its own atlas panel (ii = GBmap, iv = Wälchli)
# and place the single shared cell-type legend in a right-hand column.
bar_gb <- guides(color = guide_colourbar(title = "GBmap\nexpr.", barheight = unit(9, "mm"), barwidth = unit(2, "mm")))
bar_wl <- guides(color = guide_colourbar(title = "Wälchli\nexpr.", barheight = unit(9, "mm"), barwidth = unit(2, "mm")))
leg_clust <- cowplot::get_legend(
  p_gb_clust + theme(legend.position = "right",
                     legend.margin = margin(0, 0, 0, 0),
                     legend.box.margin = margin(0, 0, 0, 0),
                     legend.key.height = unit(3.1, "mm"),
                     legend.key.width  = unit(2.2, "mm"),
                     legend.text = element_text(size = 5.3, family = "Arial"))
)
tag_sz <- as.numeric(Sys.getenv("FIG2_SUBTAG_PT", 10))
sub_theme <- theme(plot.tag = element_text(face = "bold", size = tag_sz, family = "Arial", hjust = 0, vjust = 1),
                   plot.tag.position = c(0.02, 0.98),
                   plot.margin = margin(1.5, 1.5, 1.5, 1.5))
p1 <- p_gb_clust + guides(color = "none") + labs(tag = "i")   + sub_theme
p2 <- p_gb_srd   + bar_gb                 + labs(tag = "ii")  + sub_theme +
  theme(legend.position = "right", legend.box.spacing = unit(1.2, "mm"),
        legend.margin = margin(0, 1, 0, 0),
        legend.title = element_text(size = 5.0, family = "Arial", lineheight = 1.05),
        legend.text  = element_text(size = 5.0, family = "Arial"))
p3 <- p_wl_clust + guides(color = "none") + labs(tag = "iii") + sub_theme
p4 <- p_wl_srd   + bar_wl                 + labs(tag = "iv")  + sub_theme +
  theme(legend.position = "right", legend.box.spacing = unit(1.2, "mm"),
        legend.margin = margin(0, 1, 0, 0),
        legend.title = element_text(size = 5.0, family = "Arial", lineheight = 1.05),
        legend.text  = element_text(size = 5.0, family = "Arial"))
umap_grid <- (p1 | p2) / (p3 | p4) + plot_layout(widths = c(1, 1), heights = c(1, 1))
final <- (umap_grid | patchwork::wrap_elements(full = leg_clust)) +
  plot_layout(widths = c(1.0, 0.34))

fig2_save(final, "fig2c_umap_singlecell", OUT_FIG,
          width_mm = as.numeric(Sys.getenv("FIG2C_W_MM", NM_DC_W_MM)),
          height_mm = as.numeric(Sys.getenv("FIG2C_H_MM", 140)))
cat(sprintf("[done] c_umap_singlecell.R -> %s\n", OUT_FIG))
