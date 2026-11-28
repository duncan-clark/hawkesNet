# Save a vector PDF with embedded fonts using the available graphics device.
save_vector_pdf <- function(file, plot, width, height) {
  if (capabilities("aqua")) {
    ggplot2::ggsave(file, plot, width = width, height = height,
                    device = grDevices::quartz, type = "pdf", bg = "white")
  } else {
    ggplot2::ggsave(file, plot, width = width, height = height,
                    device = grDevices::cairo_pdf, bg = "white")
  }
}
