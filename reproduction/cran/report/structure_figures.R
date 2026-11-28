# Plot equally weighted endpoint proportions across origins.
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript structure_figures.R RESULTS OUTPUT")
run <- args[1L]
output <- args[2L]
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(normalizePath(script_path)), "save_vector_pdf.R"))
dir.create(output, recursive = TRUE, showWarnings = FALSE)
proportions <- read.csv(file.path(run, "endpoint_proportions.csv"))
models <- c("Observed", "CS-pair simulations")

endpoint_plot <- function(data, last_bin) {
  data$bin <- factor(data$bin, c(seq_len(last_bin) - 1L, paste0(last_bin, "+")))
  observed <- subset(data, replicate == 0)
  ggplot(subset(data, replicate > 0), aes(bin, proportion)) +
    geom_boxplot(aes(fill = models[2], colour = models[2]), alpha = .35,
                 width = .66, linewidth = .43, staplewidth = .38,
                 outlier.alpha = .5, outlier.size = .65) +
    geom_line(data = subset(observed, bin != paste0(last_bin, "+")),
              aes(group = 1, colour = models[1]), linewidth = .6) +
    geom_point(data = observed, aes(colour = models[1]), size = 1.55, show.legend = FALSE) +
    scale_colour_discrete(limits = models, breaks = models[1], guide = guide_legend(order = 1)) +
    scale_fill_discrete(limits = models, breaks = models[2], guide = guide_legend(order = 2)) +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0, NA),
                       expand = expansion(mult = c(.02, .065))) +
    labs(colour = NULL, fill = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank())
}

degree <- subset(proportions, statistic != "Shared partners")
degree$statistic <- factor(degree$statistic, c("In-degree (dependents)", "Out-degree (dependencies)"))
degree_plot <- endpoint_plot(degree, 16L) +
  facet_wrap(~statistic, scales = "free_y") +
  scale_x_discrete(breaks = c(seq(0, 14, 2), "16+")) +
  labs(x = "Degree", y = "Share of major versions")
esp_plot <- endpoint_plot(subset(proportions, statistic == "Shared partners"), 10L) +
  labs(x = "Shared partners per edge", y = "Share of directed edges")

save_vector_pdf(file.path(output, "cran_cs_pair_degree.pdf"), degree_plot, 8.85, 3.35)
save_vector_pdf(file.path(output, "cran_cs_pair_esp.pdf"), esp_plot, 7.35, 3.25)
