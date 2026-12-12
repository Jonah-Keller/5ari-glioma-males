# Shared styling, themes, and export helpers for Figure 2, Extended Data
# Figures 6-10, and Supplementary Figures 2-4.
# Registers metric-compatible Nimbus Sans under the "Arial" alias on Linux.

suppressPackageStartupMessages({
  library(here); library(ggplot2); library(grid)
  if (requireNamespace("systemfonts", quietly = TRUE)) {
    .nimbus_dir <- "/usr/share/fonts/urw-base35"
    .nimbus <- list(
      plain      = file.path(.nimbus_dir, "NimbusSans-Regular.otf"),
      bold       = file.path(.nimbus_dir, "NimbusSans-Bold.otf"),
      italic     = file.path(.nimbus_dir, "NimbusSans-Italic.otf"),
      bolditalic = file.path(.nimbus_dir, "NimbusSans-BoldItalic.otf"))
    if (all(vapply(.nimbus, file.exists, logical(1)))) {
      try(systemfonts::register_font(name = "Arial",
                                     plain      = .nimbus$plain,
                                     bold       = .nimbus$bold,
                                     italic     = .nimbus$italic,
                                     bolditalic = .nimbus$bolditalic),
          silent = TRUE)
    }
  }
})
source(here::here("03_tissue_plausibility", "helpers", "palette.R"))

NM_DC_W_MM    <- 183
NM_GREY_MID   <- "#4D4D4D"
NM_GREY_LIGHT <- "#BDBDBD"
NM_FONT       <- "Arial"
NM_TAG_SIZE   <- 9

theme_nm <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = NM_FONT) %+replace%
    theme(
      text              = element_text(color = "#262626", family = NM_FONT),
      axis.text         = element_text(color = "#262626", size = base_size, family = NM_FONT),
      axis.title        = element_text(color = "#262626", size = base_size, family = NM_FONT),
      axis.line         = element_line(color = "#262626", linewidth = 0.35),
      axis.ticks        = element_line(color = "#262626", linewidth = 0.35),
      axis.ticks.length = unit(2, "pt"),
      panel.grid.major  = element_blank(),
      panel.grid.minor  = element_blank(),
      panel.background  = element_blank(),
      plot.background   = element_blank(),
      plot.title        = element_text(size = 8, face = "bold",
                                       family = NM_FONT, hjust = 0,
                                       margin = margin(b = 3)),
      plot.subtitle     = element_text(size = base_size, color = NM_GREY_MID,
                                       family = NM_FONT, hjust = 0,
                                       margin = margin(b = 2)),
      plot.caption      = element_text(size = base_size - 1, color = NM_GREY_MID,
                                       family = NM_FONT, hjust = 0,
                                       margin = margin(t = 2)),
      plot.tag          = element_text(size = NM_TAG_SIZE, face = "bold",
                                       family = NM_FONT),
      legend.position   = "right",
      legend.title      = element_text(size = base_size, family = NM_FONT),
      legend.text       = element_text(size = base_size, family = NM_FONT),
      legend.key.size   = unit(8, "pt"),
      legend.margin     = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.background = element_blank(),
      strip.background  = element_blank(),
      strip.text        = element_text(size = base_size, color = "#262626",
                                       family = NM_FONT),
      plot.margin       = margin(4, 4, 4, 4)
    )
}

theme_fig2_nm <- function(base_size = 7) {
  theme_minimal(base_size = base_size, base_family = "Arial") +
    theme(
      text               = element_text(family = "Arial"),
      plot.background    = element_rect(fill = "white", color = NA),
      panel.background   = element_rect(fill = "white", color = NA),
      panel.grid.minor   = element_blank(),
      panel.grid.major   = element_line(color = "grey92", linewidth = 0.2),
      panel.border       = element_blank(),
      axis.line          = element_line(color = "black", linewidth = 0.3),
      axis.ticks         = element_line(color = "black", linewidth = 0.3),
      axis.text          = element_text(color = "black", size = base_size - 1,
                                        family = "Arial"),
      axis.title         = element_text(color = "black", size = base_size,
                                        face = "plain", family = "Arial"),
      legend.title       = element_text(size = base_size - 1, family = "Arial"),
      legend.text        = element_text(size = base_size - 1, family = "Arial"),
      legend.key.size    = unit(3.5, "mm"),
      legend.position    = "right",
      strip.background   = element_rect(fill = "grey95", color = NA),
      strip.text         = element_text(face = "bold", size = base_size, family = "Arial"),
      plot.title         = element_text(face = "bold", size = base_size + 1,
                                        hjust = 0.5, family = "Arial"),
      plot.subtitle      = element_text(size = base_size - 1, color = "grey30",
                                        hjust = 0.5, family = "Arial"),
      plot.tag           = element_text(face = "bold", size = base_size + 2, family = "Arial")
    )
}

FIG2_DPI <- 300

fig2_save <- function(plot, stem, dir, width_mm, height_mm) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(dir, paste0(stem, ".pdf")), plot, device = cairo_pdf,
         width = width_mm, height = height_mm, units = "mm",
         dpi = FIG2_DPI, bg = "white", limitsize = FALSE)
  ggsave(file.path(dir, paste0(stem, ".svg")), plot, device = "svg",
         width = width_mm, height = height_mm, units = "mm",
         dpi = FIG2_DPI, bg = "white", limitsize = FALSE)
  png_dev <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else
             function(filename, ...) png(filename, type = "cairo", ...)
  ggsave(file.path(dir, paste0(stem, ".png")), plot, device = png_dev,
         width = width_mm, height = height_mm, units = "mm",
         dpi = FIG2_DPI, bg = "white", limitsize = FALSE)
  invisible(file.path(dir, paste0(stem, ".png")))
}
