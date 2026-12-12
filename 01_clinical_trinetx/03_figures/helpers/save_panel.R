# Save figure panels to PDF, PNG, and SVG (when svglite is available).

save_panel <- function(dir, name, plot, w, h) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  save_one <- function(ext, ...) {
    path <- file.path(dir, paste0(name, ".", ext))
    tryCatch(
      ggplot2::ggsave(path, plot, width = w, height = h, ...),
      error = function(e)
        warning(sprintf("[save_panel] '%s' failed: %s", path, conditionMessage(e)),
                call. = FALSE)
    )
  }
  save_one("pdf", device = grDevices::cairo_pdf)
  save_one("png", dpi = 300, type = "cairo")
  if (requireNamespace("svglite", quietly = TRUE)) {
    save_one("svg", device = svglite::svglite, fix_text_size = FALSE)
  }
  invisible(NULL)
}
