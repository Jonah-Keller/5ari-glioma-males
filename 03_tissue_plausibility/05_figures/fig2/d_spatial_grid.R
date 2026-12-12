# Figure 2d: spatial transcriptomics tiles (i-vi) and 3D co-localization plot
# (vii) for section P131_B1 (Greenwald et al. 2024 / Lin et al. 2026 atlas),
# using a shared k = 20 k-NN smoothing kernel across all continuous fields.
suppressPackageStartupMessages({
  library(here); library(ggplot2); library(gtable)
  library(dplyr); library(readr); library(grid); library(FNN); library(scales)
  library(plot3D)                                          # true 3D scatter
})
source(here::here("03_tissue_plausibility", "helpers", "fig2_style.R"))

SAMPLE   <- "P131_B1"
K_SMOOTH <- 20                                # one k for ALL smoothed panels
OUT_DIR  <- Sys.getenv("FIG2D_OUT_DIR", Sys.getenv("OUT_DIR", here::here("03_tissue_plausibility", "outputs", "fig2d")))
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)

qc_path <- here::here("data", "spatial", "lin2026", "qc_section_filter.csv")
if (file.exists(qc_path)) {
  qc <- read_csv(qc_path, show_col_types = FALSE)
  if (SAMPLE %in% qc$sample) {
    s_qc <- qc %>% filter(sample == SAMPLE)
    if (!s_qc$pass) stop(sprintf("section %s failed QC: %s", SAMPLE, s_qc$reason))
  }
}

# Load per-spot coordinates, expression, and pathway module scores.
spot <- read_csv(here::here("03_tissue_plausibility", "outputs", "lin_visium",
                            paste0(SAMPLE, "_spotwise.csv")),
                 show_col_types = FALSE)
obs_path <- Sys.getenv("FIG2D_OBS_CSV",
                       here::here("data", "spatial", "lin2026", paste0("fig2d_obs_", SAMPLE, ".csv")))
obs  <- read_csv(obs_path, show_col_types = FALSE)
spot <- spot %>%
  left_join(obs %>% select(barcode_join, ER, rename_domain),
            by = c("barcode" = "barcode_join")) %>%
  filter(!is.na(ER))

# Apply identical k = 20 k-NN smoothing kernel to all five numeric fields.
coords <- as.matrix(spot[, c("x","y")])
knn    <- FNN::get.knn(coords, k = K_SMOOTH)$nn.index

smooth_knn <- function(v) {
  if (anyNA(v)) v[is.na(v)] <- 0
  rowMeans(cbind(v, matrix(v[knn], ncol = K_SMOOTH)))
}

spot$SRD5A1_s     <- smooth_knn(spot$SRD5A1)
spot$AR_s         <- smooth_knn(spot$AR)
spot$mod_prolif_s <- smooth_knn(spot$mod_prolif)
spot$mod_hypoxia_s <- smooth_knn(spot$mod_hypoxia)
spot$joint_s      <- smooth_knn(spot$srd5a1_ar_score)

# Uniform spatial tile template (compact mode scales legend keys for 42x30 mm tiles).
COMPACT <- nzchar(Sys.getenv("FIG2D_COMPACT"))
KEY_H_MM <- if (COMPACT) 3.2 else 8
base_spatial <- function(p) {
  p + coord_cartesian() + scale_y_reverse() +
    theme_fig2_nm(base_size = 6) +
    theme(panel.grid       = element_blank(),
          axis.text        = element_blank(),
          axis.ticks       = element_blank(),
          axis.title       = element_blank(),
          panel.border     = element_rect(color = "black", fill = NA,
                                          linewidth = 0.3),
          aspect.ratio     = 1,
          plot.margin      = margin(t = 4, r = 4, b = 2, l = 4),
          plot.title       = element_text(face = "bold", hjust = 0.5,
                                          size = 7, family = "Arial",
                                          margin = margin(b = 2)),
          legend.position  = "right",
          legend.justification = "center",
          legend.box.spacing = unit(2, "mm"),
          legend.key.width = unit(2,   "mm"),
          legend.key.height= unit(KEY_H_MM, "mm"),
          legend.text      = element_text(size = 5, family = "Arial"),
          legend.title     = element_text(size = 5.5, family = "Arial"))
}
qbreaks <- function(x) {
  rng <- range(x, na.rm = TRUE)
  c(rng[1], rng[2])
}

RAMP_SRD5A1 <- ramp_magenta(64)
RAMP_AR     <- ramp_green(64)
RAMP_PROLIF <- ramp_indigo(64)
RAMP_HYPOX  <- ramp_olive(64)
RAMP_JOINT  <- ramp_magenta(64)

make_continuous_tile <- function(var, title, ramp, legend_name) {
  rng <- qbreaks(spot[[var]])
  base_spatial(
    ggplot(spot %>% arrange(.data[[var]]),
           aes(x = x, y = y, color = .data[[var]])) +
      geom_point(size = 0.70, stroke = 0) +
      scale_color_gradientn(colors = ramp, limits = rng,
                            breaks = rng,
                            # True minus sign (U+2212) on negative color-bar labels, not hyphen-minus
                            labels = sub("^-", "\u2212", c(sprintf("%.2f", rng[1]),
                                                           sprintf("%.2f", rng[2]))),
                            oob = squish, name = legend_name) +
      labs(title = title))
}

p_sa1   <- make_continuous_tile("SRD5A1_s",     "SRD5A1",                 RAMP_SRD5A1, "SRD5A1")
p_ar    <- make_continuous_tile("AR_s",         "AR",                     RAMP_AR,     "AR")
p_prl   <- make_continuous_tile("mod_prolif_s", "Proliferation",          RAMP_PROLIF, "Proliferation")
p_hyp   <- make_continuous_tile("mod_hypoxia_s","Hypoxia",                RAMP_HYPOX,  "Hypoxia")
p_joint <- make_continuous_tile("joint_s",      if (COMPACT) "SRD5A1 × AR" else "SRD5A1 × AR composite",  RAMP_JOINT,
                                if (COMPACT) "√(SRD5A1·AR)" else "sqrt(SRD5A1·AR)")

# Map QuKunLab ER-1..ER-4 cellular communities to their Lin et al. 2026 names.
spot$cc <- factor(dplyr::recode(spot$ER,
                                `ER-1` = "CC-1 Hypoxic",
                                `ER-2` = "CC-2 Vascular",
                                `ER-3` = "CC-3 Proliferative",
                                `ER-4` = "CC-4 AC-like"),
                  levels = c("CC-1 Hypoxic","CC-2 Vascular",
                             "CC-3 Proliferative","CC-4 AC-like"))
CC_PALETTE <- c(`CC-1 Hypoxic`       = MODULE_PALETTE_NM[["Hypoxia"]],
                `CC-2 Vascular`      = MODULE_PALETTE_NM[["Vascular"]],
                `CC-3 Proliferative` = MODULE_PALETTE_NM[["Proliferation"]],
                `CC-4 AC-like`       = PALETTE_GREY[3])
p_er <- base_spatial(
  ggplot(spot, aes(x=x, y=y, color=cc)) +
    geom_point(size=0.70, stroke=0) +
    scale_color_manual(values=CC_PALETTE, name=NULL,
                       guide=guide_legend(override.aes=list(size=2, alpha=1),
                                          ncol=1)) +
    labs(title = if (COMPACT) "Communities" else "Cellular communities"))

# 3D co-localization plot: bottom plane (z = 0) SRD5A1 smoothed, top plane
# (z = z_extent) proliferation smoothed, connected by k-NN hub bundles.
n <- nrow(spot)
edge_i  <- rep(seq_len(n), each = K_SMOOTH)
edge_j  <- as.integer(t(knn))
ew      <- spot$SRD5A1_s[edge_i] * spot$mod_prolif_s[edge_j]

# Keep the strongest outgoing edge per spot, then retain the top 10% by weight.
ew_df <- data.frame(i = edge_i, j = edge_j, w = ew)
best_per_i <- ew_df[order(ew_df$i, -ew_df$w), ]
best_per_i <- best_per_i[!duplicated(best_per_i$i), ]
top_thr    <- quantile(best_per_i$w, 0.90, na.rm = TRUE)
best_per_i <- best_per_i[best_per_i$w >= top_thr & !is.na(best_per_i$w), ]
i_keep <- best_per_i$i
j_keep <- best_per_i$j
w_keep <- best_per_i$w

# Group source and target spots into spatial hubs via k-means (x, y).
K_HUBS <- 6
set.seed(42)
src_coords <- as.matrix(spot[i_keep, c("x","y")])
tgt_coords <- as.matrix(spot[j_keep, c("x","y")])
src_clust  <- kmeans(src_coords, centers = K_HUBS, nstart = 20, iter.max = 50)
tgt_clust  <- kmeans(tgt_coords, centers = K_HUBS, nstart = 20, iter.max = 50)
bundle_df <- data.frame(
  src_hub = src_clust$cluster,
  tgt_hub = tgt_clust$cluster,
  w       = w_keep) |>
  (\(d) aggregate(d$w, list(src=d$src_hub, tgt=d$tgt_hub),
                  FUN = function(v) c(n = length(v), mean_w = mean(v))))()
bundle_df$n      <- bundle_df$x[,"n"]
bundle_df$mean_w <- bundle_df$x[,"mean_w"]
bundle_df$x      <- NULL
# Source/target centroid coordinates per hub
bundle_df$x0 <- src_clust$centers[bundle_df$src, 1]
bundle_df$y0 <- src_clust$centers[bundle_df$src, 2]
bundle_df$x1 <- tgt_clust$centers[bundle_df$tgt, 1]
bundle_df$y1 <- tgt_clust$centers[bundle_df$tgt, 2]
bundle_df <- bundle_df[bundle_df$n >= 5, ]

# Per-plane color vectors mapped manually so each plane keeps its own gradient
values_to_colors <- function(v, ramp_fn, n = 64) {
  rng <- range(v, na.rm = TRUE)
  idx <- pmax(1, pmin(n, round((v - rng[1])/(rng[2]-rng[1]) * (n-1)) + 1))
  ramp_fn(n)[idx]
}
bot_cols <- values_to_colors(spot$SRD5A1_s,    function(n) RAMP_SRD5A1[round(seq(1, length(RAMP_SRD5A1), length.out = n))])
top_cols <- values_to_colors(spot$mod_prolif_s,function(n) RAMP_PROLIF[round(seq(1, length(RAMP_PROLIF), length.out = n))])

z_extent <- max(diff(range(spot$x)), diff(range(spot$y))) * 0.40
CEX3D <- as.numeric(Sys.getenv("FIG2D_3D_CEX", 1))   # text scale for the 3D view (the 183 mm Figure 2 uses 0.7)
write_3d <- function(open_dev, close_dev) {
  open_dev()
  on.exit(close_dev())
  par(mar = c(0.5, 0.5, 1.5, 0.5))
  # Initialize 3D scene with bottom-plane scatter (SRD5A1 field at z=0)
  ord_bot <- order(spot$SRD5A1_s)                     # so high SRD5A1 plotted last/on-top
  scatter3D(
    x = spot$x[ord_bot], y = -spot$y[ord_bot], z = rep(0, nrow(spot)),
    colvar = NULL, col = bot_cols[ord_bot],
    pch = 16, cex = 0.35, alpha = 0.85,
    bty = "b2", box = TRUE, axes = FALSE,
    xlim = range(spot$x), ylim = range(-spot$y), zlim = c(0, z_extent),
    phi = 22, theta = 35, expand = 0.95,
    colkey = FALSE,
    main = "Spatial 3D co-localization",
    cex.main = 0.85 * CEX3D)
  # Top-plane scatter (proliferation field at z=z_extent)
  ord_top <- order(spot$mod_prolif_s)
  points3D(x = spot$x[ord_top], y = -spot$y[ord_top],
           z = rep(z_extent, nrow(spot)),
           colvar = NULL, col = top_cols[ord_top],
           pch = 16, cex = 0.35, alpha = 0.85, add = TRUE, colkey = FALSE)
  # Bundled hub-to-hub edges (sender plane -> receiver plane)
  bw_norm <- bundle_df$mean_w / max(bundle_df$mean_w)
  bn_norm <- bundle_df$n / max(bundle_df$n)
  segments3D(
    x0 = bundle_df$x0, y0 = -bundle_df$y0, z0 = rep(0, nrow(bundle_df)),
    x1 = bundle_df$x1, y1 = -bundle_df$y1, z1 = rep(z_extent, nrow(bundle_df)),
    col = scales::alpha("grey20", 0.35 + 0.55 * bw_norm),
    lwd = 0.5 + 3.5 * bn_norm,           # thickness ∝ edge count
    add = TRUE)
  # Planar hub discs scaled by cluster spot count.
  src_sz <- as.numeric(table(src_clust$cluster))
  tgt_sz <- as.numeric(table(tgt_clust$cluster))
  r_max  <- 0.05 * max(diff(range(spot$x)), diff(range(spot$y)))
  src_r  <- r_max * (0.45 + 0.55 * src_sz / max(src_sz))
  tgt_r  <- r_max * (0.45 + 0.55 * tgt_sz / max(tgt_sz))
  draw_flat_disc <- function(cx, cy, r, z, col_fill, col_border, n_vert = 48) {
    th <- seq(0, 2*pi, length.out = n_vert)
    polygon3D(x = cx + r * cos(th),
              y = cy + r * sin(th),
              z = rep(z, n_vert),
              col = col_fill, border = col_border,
              add = TRUE, colkey = FALSE)
  }
  for (k in seq_len(K_HUBS)) {
    draw_flat_disc(src_clust$centers[k,1], -src_clust$centers[k,2],
                   src_r[k], 0,
                   col_fill = scales::alpha("white", 0.90),
                   col_border = "grey15")
    draw_flat_disc(tgt_clust$centers[k,1], -tgt_clust$centers[k,2],
                   tgt_r[k], z_extent,
                   col_fill = scales::alpha("white", 0.90),
                   col_border = "grey15")
  }
  # Plane labels outside the 3D wireframe box.
  mtext("Proliferation", side = 3, line = -0.3, at = NA,
        col = "#454CAA", font = 2, cex = 0.72 * CEX3D)
  mtext("SRD5A1", side = 1, line = -0.3, at = NA,
        col = GENE_PALETTE_NM[["SRD5A1"]], font = 2, cex = 0.72 * CEX3D)
}

# Save six individual tiles (assembled by assemble_figure2.py).
SUB_W_MM <- as.numeric(Sys.getenv("FIG2D_SUB_W_MM", 70))
SUB_H_MM <- as.numeric(Sys.getenv("FIG2D_SUB_H_MM", 70))

# Force every sub-panel to identical PANEL (data area) size regardless of
# title or legend dimensions.
PANEL_MM <- as.numeric(Sys.getenv("FIG2D_PANEL_MM", 48))
force_panel_size <- function(p, w_mm = PANEL_MM, h_mm = PANEL_MM) {
  g <- ggplot_gtable(ggplot_build(p))
  panel_idx <- g$layout[g$layout$name == "panel", , drop = FALSE]
  for (i in unique(panel_idx$l)) g$widths[i]  <- unit(w_mm, "mm")
  for (i in unique(panel_idx$t)) g$heights[i] <- unit(h_mm, "mm")
  g
}

# CC tile omits its legend so the data area matches tiles i-iii, v-vi;
# assemble_figure2.py draws the aligned vertical CC legend beside tile iv.
p_er_noleg <- p_er + theme(legend.position = "none")

# 6 single-panel tiles matching final Figure 2d roman numerals (i-vi)
SUBPANELS <- list(
  list(p = p_sa1,      stem = sprintf("fig2d_i_SRD5A1_%s",          SAMPLE)),
  list(p = p_ar,       stem = sprintf("fig2d_ii_AR_%s",             SAMPLE)),
  list(p = p_joint,    stem = sprintf("fig2d_iii_Joint_%s",         SAMPLE)),
  list(p = p_er_noleg, stem = sprintf("fig2d_iv_CC_%s",             SAMPLE)),
  list(p = p_prl,      stem = sprintf("fig2d_v_Proliferation_%s",   SAMPLE)),
  list(p = p_hyp,      stem = sprintf("fig2d_vi_Hypoxia_%s",        SAMPLE)))
# Common column grid: pad each tile's left and right chrome to the widest across the six tiles
# so every gtable has the same width and every data-area left edge aligns across rows.
chrome_mm <- function(g) {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  w  <- convertWidth(g$widths, "mm", valueOnly = TRUE)
  pl <- unique(g$layout$l[g$layout$name == "panel"])
  c(left = sum(w[seq_len(pl - 1)]), right = sum(w[-seq_len(pl)]))
}
GTS <- lapply(SUBPANELS, function(s) force_panel_size(s$p))
CH  <- sapply(GTS, chrome_mm)
GTS <- lapply(seq_along(GTS), function(k) {
  g <- gtable_add_cols(GTS[[k]], unit(max(CH["left", ]) - CH["left", k], "mm"), pos = 0)
  gtable_add_cols(g, unit(max(CH["right", ]) - CH["right", k], "mm"))
})
stopifnot(max(CH["left", ]) + PANEL_MM + max(CH["right", ]) <= SUB_W_MM)
for (k in seq_along(SUBPANELS)) {
  s <- SUBPANELS[[k]]; g <- GTS[[k]]
  for (ext in c("png","pdf","svg")) {
    args <- list(file.path(OUT_DIR, paste0(s$stem,".",ext)), g,
                 width=SUB_W_MM, height=SUB_H_MM, units="mm",
                 bg="white", limitsize=FALSE)
    if (ext == "png") args$dpi <- 300
    if (ext == "pdf") args$device <- cairo_pdf
    if (ext == "svg") args$device <- "svg"
    do.call(ggsave, args)
  }
}

# Save 3D co-localization view (base graphics, plot3D::scatter3D).
out_3d_png <- file.path(OUT_DIR, sprintf("fig2d_anchor_3d_edge_%s.png", SAMPLE))
out_3d_pdf <- file.path(OUT_DIR, sprintf("fig2d_anchor_3d_edge_%s.pdf", SAMPLE))
W3D <- as.numeric(Sys.getenv("FIG2D_3D_W_MM", 160)); H3D <- as.numeric(Sys.getenv("FIG2D_3D_H_MM", 130))
write_3d(open_dev  = function() png(out_3d_png, width = W3D, height = H3D,
                                    units = "mm", res = 300, bg = "white"),
         close_dev = function() dev.off())
write_3d(open_dev  = function() cairo_pdf(out_3d_pdf, width = W3D/25.4,
                                          height = H3D/25.4, bg = "white"),
         close_dev = function() dev.off())
if (nzchar(Sys.getenv("FIG2D_OUT_DIR")) && requireNamespace("svglite", quietly = TRUE))
  write_3d(open_dev  = function() svglite::svglite(sub("[.]png$", ".svg", out_3d_png), width = W3D/25.4,
                                                   height = H3D/25.4, bg = "white"),
           close_dev = function() dev.off())

# Per-community mean of each smoothed variable.
hd <- spot %>% group_by(ER) %>%
  summarise(n = n(),
            SRD5A1_s_mean      = round(mean(SRD5A1_s), 4),
            AR_s_mean          = round(mean(AR_s), 4),
            mod_prolif_s_mean  = round(mean(mod_prolif_s), 4),
            mod_hypoxia_s_mean = round(mean(mod_hypoxia_s), 4),
            joint_s_mean       = round(mean(joint_s), 4),
            .groups = "drop")
write_csv(hd, file.path(OUT_DIR, sprintf("fig2d_anchor_headline_%s.csv", SAMPLE)))
cat(sprintf("[done] d_spatial_grid.R (%s -> %s)\n", SAMPLE, OUT_DIR))
