library(ggplot2)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript migration_figure.R RESULTS OUTPUT")
run <- args[1L]
output <- args[2L]
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(normalizePath(script_path)), "save_vector_pdf.R"))
dir.create(output, recursive = TRUE, showWarnings = FALSE)
paths <- readRDS(file.path(run, "cumulative_paths.rds"))
days <- seq(0, 14, by = .125)
curve <- function(times) findInterval(days, sort(times))
counts <- data.frame(day = days, model = "Observed",
  mean = rowMeans(vapply(paths, function(x) curve(x$observed), numeric(length(days)))),
  lower = NA_real_, upper = NA_real_)
for (law in c("CS-1", "CS-pair")) {
  values <- Reduce("+", lapply(paths, function(x) vapply(x[[law]], curve, numeric(length(days))))) /
    length(paths)
  counts <- rbind(counts, data.frame(day = days, model = if (law == "CS-1") "CS" else law,
    mean = rowMeans(values), lower = apply(values, 1L, quantile, .1),
    upper = apply(values, 1L, quantile, .9)))
}
known <- read.csv(file.path(run, "joint_migration_counts.csv"))
stopifnot(identical(known$law, c("observed", "CS-1", "CS-pair")),
          max(abs(counts$mean[counts$day == 14] - known$mean)) < 1e-10)
colours <- c(Observed = "#202020", CS = "#017D63", "CS-pair" = "#165D95")
figure <- ggplot(counts, aes(day, mean, colour = model)) +
  geom_ribbon(data = subset(counts, model != "Observed"),
    aes(ymin = lower, ymax = upper, fill = model), alpha = .15, colour = NA, show.legend = FALSE) +
  geom_step(linewidth = .7) +
  scale_colour_manual(values = colours, breaks = names(colours)) +
  scale_fill_manual(values = colours) +
  scale_x_continuous(breaks = c(0, 3, 7, 10, 14)) +
  labs(x = "Days since forecast start", y = "Updates containing a migration", colour = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
save_vector_pdf(file.path(output, "cran_joint_cumulative_migration.pdf"), figure, 7.4, 4.1)
