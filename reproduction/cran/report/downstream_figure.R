# Plot the paper's 48-cohort downstream edit check.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript downstream_figure.R RESULTS OUTPUT")
curve_data <- read.csv(file.path(args[1L], "joint_plot_curves.csv"))
pdf_dir <- args[2L]
dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)
library(ggplot2)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(normalizePath(script)), "save_vector_pdf.R"))
colours <- c(Observed = "#202020", "CS-pair" = "#666970",
             "CS-pair + upstream edit history" = "#017D63")
line_types <- setNames(c("solid", "dashed", "solid"), names(colours))
models <- names(colours)[-1L]
main_models <- models
legend_labels <- c("Observed", "CS-pair (no upstream history)", "CS-pair")
scales_common <- list(
  scale_colour_manual(values = colours, limits = names(colours), labels = legend_labels, name = NULL),
  scale_fill_manual(values = colours, guide = "none"),
  scale_linetype_manual(values = line_types, limits = names(colours), labels = legend_labels, name = NULL),
  scale_linewidth_manual(values = setNames(c(.95, rep(.65, length(models))), names(colours)),
                         guide = "none"),
  scale_x_continuous(breaks = c(0, 2, 4, 7, 10, 14), expand = expansion(mult = c(.015, .015))),
  guides(colour = guide_legend(nrow = 2, byrow = TRUE)),
  theme_bw(base_size = 11),
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        panel.grid.major.x = element_blank(), plot.title = element_text(face = "bold", size = 11))
)
curve_plot <- function(metric, title, y) {
  rows <- curve_data[curve_data$metric == metric, ]
  band <- rows[rows$model %in% main_models, ]
  ggplot(rows, aes(day, mean, colour = model, linetype = model, linewidth = model)) +
    geom_ribbon(data = band, aes(day, ymin = low, ymax = high, fill = model),
                inherit.aes = FALSE, alpha = .12, colour = NA, show.legend = FALSE) +
    geom_step() +
    labs(title = title, x = "Days since the upstream edit hour", y = y) +
    scales_common
}

left <- curve_plot("Survival", "(a) Wait to the first downstream edit", "Probability of no edit yet") +
  scale_y_continuous(breaks = seq(.6, 1, by = .1), labels = scales::label_percent()) +
  coord_cartesian(ylim = c(.6, 1.005))
count <- curve_plot("Count", "(b) Cumulative downstream edits", "Package-hours with an edit per cohort")
figure <- patchwork::wrap_plots(left, count, guides = "collect") +
  patchwork::plot_annotation(
    caption = "Shading shows pointwise 90% simulation ranges.",
    theme = theme(plot.caption = element_text(hjust = 0, size = 8.5, colour = "#55585C"))) &
  theme(legend.position = "bottom")
save_vector_pdf(file.path(pdf_dir, "cran_downstream_edit_joint.pdf"), figure, 10.2, 4.45)
