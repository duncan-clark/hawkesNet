# Joint complete-update fits with current upstream edit history.
args <- commandArgs(trailingOnly = TRUE)
usage <- paste("Usage: Rscript fit_updates.R WORK_DIR OUTPUT_DIR",
               "[PA|CS-1|CS-pair] [train|full|wald]",
               "[--minutes=N] [--without-history]")
if (identical(args, "--help")) {
  cat(usage, "\n")
  quit(save = "no")
}
history_enabled <- !"--without-history" %in% args
width_arg <- sub("^--minutes=", "", grep("^--minutes=", args, value = TRUE))
minutes <- if (length(width_arg)) as.integer(width_arg) else 60L
if (length(minutes) != 1L || !minutes %in% c(10L, 60L, 180L, 720L, 1440L)) {
  stop("Unknown UTC bin width")
}
if (history_enabled && minutes != 60L) stop("Use --without-history for the sensitivity fits")
args <- args[!args %in% "--without-history" & !grepl("^--minutes=", args)]
if (length(args) < 2L || length(args) > 4L) stop(usage, call. = FALSE)
suppressPackageStartupMessages(library(hawkesNet))

work <- normalizePath(args[1L], mustWork = TRUE)
out <- args[2L]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
out <- normalizePath(out, mustWork = TRUE)
laws <- c("PA", "CS-1", "CS-pair")
if (length(args) >= 3L) laws <- match.arg(args[3L], laws)
windows <- c("train", "full")
if (length(args) == 4L) windows <- match.arg(args[4L], c(windows, "wald"))
if (identical(windows, "wald") && (!identical(laws, "CS-pair") || !history_enabled)) {
  stop("Wald intervals use the full-window CS-pair fit")
}
cache <- file.path(work, paste0("bin_", minutes))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
starts <- read.csv(file.path(dirname(script), "update_starts.csv"), stringsAsFactors = FALSE)
read_npz <- getFromNamespace(".cran_npz", "hawkesNet")
mixture_layout <- getFromNamespace(".cran_mixture_layout", "hawkesNet")
history <- if (history_enabled) {
  read_npz(file.path(cache, "actor_selection/upstream_edit_history.npz"))
}
people <- if (!identical(laws, "PA")) readRDS(file.path(work, "personnel.rds"))
file_prefix <- if (history_enabled) "history_" else paste0("updates_", minutes, "_")
history_term <- "release_upstream_7_days"

save_fit <- function(fit, path) {
  temporary <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(temporary))
  saveRDS(fit, temporary)
  if (!file.rename(temporary, path)) stop("Could not write ", path)
}

wald <- function(data, fit, layout) {
  parameters <- fit$mixture_parameters
  free <- setdiff(layout$names[layout$lower < layout$upper], fit$bound_parameters)
  terms <- c("addition_shared_people", "deletion_shared_people",
             "migration_shared_people", history_term)
  stopifnot(identical(names(parameters), layout$names), all(terms %in% free),
            abs(loglik_cran_updates(data, parameters)$loglik - fit$update_loglik) < 1e-6)
  info <- vapply(free, function(term) {
    step <- 1e-4 * max(1, abs(parameters[term]))
    plus <- minus <- parameters
    plus[term] <- plus[term] + step
    minus[term] <- minus[term] - step
    positive <- loglik_cran_updates(data, plus)$gradient
    negative <- loglik_cran_updates(data, minus)$gradient
    (negative - positive)[free] / (2 * step)
  }, numeric(length(free)))
  stopifnot(max(abs(info - t(info))) / max(abs(info)) < 1e-5)
  covariance <- chol2inv(chol((info + t(info)) / 2))
  estimate <- parameters[terms]
  se <- sqrt(diag(covariance)[match(terms, free)])
  margin <- qnorm(.975) * se
  data.frame(term = terms, log_estimate = estimate, log_se = se, multiplier = exp(estimate),
             lower = exp(estimate - margin), upper = exp(estimate + margin),
             free_coordinates = length(free))
}

for (law in laws) {
  data <- cran_update_data(
    cache, law, weights = "exponential", proposal_means = "covariate",
    term_specification = if (law == "PA") "legacy" else "shared_consumer",
    mixture = "two_component", people = if (law == "PA") NULL else people,
    bin_width = minutes * 60L, upstream_history = history
  )
  layout <- mixture_layout(data)
  if (history_enabled) stopifnot(data$n == length(history$ptr) - 1L)
  fit_file <- function(window) file.path(out, paste0(file_prefix, law, "_", window, ".rds"))
  if (identical(windows, "wald")) {
    write.csv(wald(data, readRDS(fit_file("full")), layout), file.path(out, "wald.csv"),
              row.names = FALSE)
    next
  }
  for (window in windows) {
    initial <- starts[starts$law == law & starts$window == window, ]
    start <- setNames(initial$value, initial$term)[layout$names]
    stopifnot(!anyNA(start))
    alternative <- start
    if (history_enabled) {
      alternative[history_term] <- 0.7 * start[history_term]
    } else {
      # Give the fixed-zero comparison a distinct mixture start.
      alternative["mixture_logit"] <- -start["mixture_logit"]
    }
    if (window == "full" && file.exists(fit_file("train"))) {
      alternative <- readRDS(fit_file("train"))$mixture_parameters
    }
    checkpoint <- file.path(out, paste0("checkpoint_", file_prefix, law, "_", window, ".rds"))
    fit <- fit_cran_updates(data, window, parameters = list(start, alternative),
                           control = list(polish_tol = 2e-6), checkpoint = checkpoint)
    scores <- vapply(fit$predictive, "[[", 0., "update_loglik")
    expected_parameters <- c(PA = 34L, "CS-1" = 37L, "CS-pair" = 41L)
    stopifnot(fit$parameter_count == expected_parameters[[law]] - !history_enabled,
              is.finite(fit$update_loglik), all(is.finite(scores)))
    fit$history_fit <- list(parameter_count = fit$parameter_count,
                            update_loglik = fit$update_loglik, predictive = scores)
    save_fit(fit, fit_file(window))
    unlink(checkpoint)
    cat(law, window, "update log likelihood", format(fit$update_loglik, digits = 12),
        "held-out scores", scores, "\n")
  }
}
