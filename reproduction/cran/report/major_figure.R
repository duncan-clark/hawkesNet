# Rebuild the downstream edit curves after upstream major releases.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript major_figure.R PATHS.rds OUTPUT")
cohorts <- readRDS(args[1L])
wanted <- c("CS-pair", "RHEM", "Simulated releases with upstream edit history")
cohorts <- lapply(cohorts, function(x) {
  stopifnot(all(wanted %in% names(x$paths)))
  x$paths <- x$paths[wanted]
  x
})
out <- args[2L]
reps <- 24L
comparison_model <- "CS-pair"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
figure_path <- file.path(out, "cran_downstream_major_gof.pdf")
stopifnot(identical(vapply(cohorts, `[[`, 0L, "id"), seq_len(209L)),
          all(vapply(cohorts, function(x) all(lengths(x$paths) == reps), FALSE)))
exposed <- vapply(cohorts, `[[`, 0L, "exposed")
models <- c("Observed", names(cohorts[[1L]]$paths))
stopifnot(comparison_model %in% models[-1L],
          all(vapply(cohorts, function(x) identical(names(x$paths), models[-1L]), FALSE)))
hours <- 0:336

# Both summaries count only the first qualifying edit by each exposed family.
cumulative <- function(edits) {
  stopifnot(all(edits$hour %in% hours[-1L]))
  first_by_family <- edits[order(edits$hour), , drop = FALSE]
  first_hours <- first_by_family$hour[!duplicated(first_by_family$family)]
  c(0, cumsum(tabulate(first_hours, nbins = max(hours))))
}
results <- lapply(c("upstream", "new_major"), function(endpoint) {
  observed <- vapply(cohorts, function(x) cumulative(x$observed[[endpoint]]), numeric(length(hours)))
  predicted <- setNames(lapply(models[-1L], function(model) {
    vapply(seq_len(reps), function(r) {
      vapply(cohorts, function(x) cumulative(x$paths[[model]][[r]][[endpoint]]), numeric(length(hours)))
    }, matrix(0, nrow = length(hours), ncol = length(cohorts)))
  }), models[-1L])

  score <- function(counts) cbind(first = rowMeans(counts > 0),
                                share = rowMeans(sweep(counts, 2L, exposed, "/")))
  obs_curve <- score(observed)
  curve <- rbind(data.frame(endpoint, model = "Observed", day = hours / 24,
                            first = obs_curve[, "first"], share = obs_curve[, "share"],
                            first_low = NA, first_high = NA, share_low = NA, share_high = NA),
                 do.call(rbind, lapply(models[-1L], function(model) {
    sim <- predicted[[model]]
    replication <- vapply(seq_len(reps), function(r) score(sim[, , r]), obs_curve)
    bands <- function(metric) {
      x <- replication[, metric, ]
      cbind(mean = rowMeans(x), t(apply(x, 1L, quantile, probs = c(.05, .95))))
    }
    first <- bands("first")
    share <- bands("share")
    data.frame(endpoint, model, day = hours / 24, first = first[, 1L], share = share[, 1L],
               first_low = first[, 2L], first_high = first[, 3L],
               share_low = share[, 2L], share_high = share[, 3L])
  })))
  row <- function(model, counts, brier = NA_real_) {
    day14 <- counts[length(hours), , drop = FALSE]
    model_curve <- curve[curve$model == model, ]
    last <- model_curve[model_curve$day == 14, ]
    data.frame(endpoint, model,
      cohorts_with_edit = last$first * length(cohorts),
      exposed_with_edit = sum(day14), mean_exposed_share = last$share,
      restricted_mean_wait = mean(1 - curve$first[curve$model == model & curve$day < 14]) * 14,
      integrated_brier = brier,
      first_cdf_max_gap = if (model == "Observed") NA_real_
                          else max(abs(model_curve$first - obs_curve[, "first"])))
  }
  brier <- function(prob, draws) {
    # Correct for simulation error in the squared probability estimate.
    error <- (prob - (observed > 0))^2 - prob * (1 - prob) / (draws - 1L)
    mean(error[-1L, ])
  }
  summaries <- lapply(predicted, function(sim) {
    prob <- rowMeans(sim > 0, dims = 2L)
    finals <- sim[length(hours), , ]
    list(counts = rowMeans(sim, dims = 2L), brier = brier(prob, reps),
         day14_total = colSums(finals), day14_cohorts = colMeans(finals > 0),
         day14_share = colMeans(sweep(finals, 1L, exposed, "/")),
         brier_jack = if (reps > 2L) vapply(seq_len(reps), function(r)
           brier((prob * reps - (sim[, , r] > 0)) / (reps - 1L), reps - 1L), 0.) else NA_real_)
  })
  summary <- rbind(row("Observed", observed), do.call(rbind, lapply(names(summaries), function(model) {
    x <- summaries[[model]]
    row(model, x$counts, x$brier)
  })))
  differences <- lapply(setdiff(names(summaries), comparison_model), function(model) {
    base <- summaries[[comparison_model]]
    x <- summaries[[model]]
    metrics <- c("day14_total", "day14_cohorts", "day14_share")
    paired <- lapply(metrics, function(metric) x[[metric]] - base[[metric]])
    jack <- x$brier_jack - base$brier_jack
    data.frame(endpoint, model, metric = c(metrics, "integrated_brier"),
               difference = c(vapply(paired, mean, 0.), x$brier - base$brier),
               mcse = c(vapply(paired, function(z) sd(z) / sqrt(reps), 0.),
                        sqrt((reps - 1L) * mean((jack - mean(jack))^2))))
  })
  list(summary = summary, curve = curve, differences = do.call(rbind, differences))
})
summary <- do.call(rbind, lapply(results, `[[`, "summary"))
print(summary, row.names = FALSE, digits = 5L)
write.csv(summary, file.path(out, "major_release_gof_summary.csv"), row.names = FALSE)

differences <- do.call(rbind, lapply(results, `[[`, "differences"))
write.csv(differences, file.path(out, "major_release_gof_differences.csv"), row.names = FALSE)

suppressPackageStartupMessages(library(ggplot2))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
source(file.path(dirname(normalizePath(script)), "save_vector_pdf.R"))
curves <- do.call(rbind, lapply(results, `[[`, "curve"))
write.csv(curves, file.path(out, "major_release_gof_curves.csv"), row.names = FALSE)
joint <- wanted[3L]
joint_label <- "M1b + CS-pair"
keys <- data.frame(
  model = c("Observed", joint, "CS-pair", "RHEM"),
  label = c("Observed", joint_label, "CS-pair", "RHEM"),
  y = c(7.4, 5.30, 3.0, 1.9)
)
keys <- keys[keys$model %in% models, ]
data <- curves[curves$endpoint == "upstream" & curves$model %in% keys$model, ]
colours <- c(Observed = "#202020", "CS-pair" = "#17688D", RHEM = "#82527E",
             setNames("#17688D", joint))
styles <- c(Observed = "solid", "CS-pair" = "longdash", RHEM = "dotted",
            setNames("solid", joint))
curve_scales <- list(scale_colour_manual(values = colours, guide = "none"),
                     scale_linetype_manual(values = styles, guide = "none"))
first <- ggplot(data, aes(day, first, colour = model, linetype = model)) +
  geom_step(linewidth = .87) +
  curve_scales +
  scale_x_continuous(breaks = c(0, 2, 4, 7, 10, 14), expand = expansion(mult = c(0, .02))) +
  scale_y_continuous(labels = scales::label_percent(), expand = expansion(mult = c(0, .065))) +
  labs(x = "Days since upstream major release", y = "Releases with a downstream edit") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank())
headings <- data.frame(y = c(6.35, 4.05),
                       label = c("Simulated update times and edits", "Observed schedule and edit counts"))
if (!joint %in% keys$model) headings <- headings[2L, , drop = FALSE]
key <- ggplot(keys) +
  geom_segment(aes(x = 0, xend = .15, y = y, yend = y, colour = model, linetype = model),
               linewidth = .87) +
  geom_text(aes(y = y, label = label), x = .22, hjust = 0, size = 3.85, colour = "#202020") +
  geom_text(data = headings, aes(y = y, label = label), x = 0, hjust = 0, size = 3.85,
            fontface = "bold", colour = "#202020") +
  curve_scales +
  coord_cartesian(xlim = c(0, 1.1), ylim = c(1.35, 8.0), expand = FALSE, clip = "off") +
  theme_void() +
  theme(plot.margin = margin(10, 8, 10, 8))
figure <- patchwork::wrap_plots(first, key, widths = c(1.75, 1.12))
save_vector_pdf(figure_path, figure, 8.6, 3.4)
