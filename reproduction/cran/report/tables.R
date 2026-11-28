# Write numerical table bodies to separate files.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: Rscript tables.R TIMING RESULTS OUTPUT")
run <- args[1L]
fits <- args[2L]
out <- args[3L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
read_run <- function(name) read.csv(file.path(run, paste0(name, ".csv")))
numeric_cell <- function(value, digits, commas = FALSE, dagger = FALSE) {
  if (is.na(value)) return("--")
  text <- formatC(value, format = "f", digits = digits, big.mark = if (commas) "," else "")
  paste0("$", text, if (dagger) "^{\\dagger}", "$")
}
decimal <- function(x, digits) sprintf(paste0("%.", digits, "f"), x)
set_body <- function(label, cells, keys) {
  keys <- as.matrix(keys)
  stopifnot(nrow(keys) == nrow(cells))
  rows <- apply(cbind(keys, cells), 1L, function(row) paste0(paste(row, collapse = " & "), "\\\\"))
  writeLines(rows, file.path(out, paste0(label, ".tex")))
}

laws <- c("PA", "CS-1", "CS-pair")
update_files <- file.path(fits, paste0("history_", laws))
marks <- t(vapply(update_files, function(file) {
  full <- readRDS(paste0(file, "_full.rds"))
  train <- readRDS(paste0(file, "_train.rds"))
  if (!is.null(full$history_fit)) full <- full$history_fit
  if (!is.null(train$history_fit)) train <- train$history_fit
  held_out <- vapply(train$predictive[c("2024", "2025")], function(x)
    if (is.list(x)) x$update_loglik else x, 0.)
  stopifnot(full$parameter_count == train$parameter_count)
  c(full$parameter_count, vapply(c(full$update_loglik, held_out),
                                 numeric_cell, "", digits = 1L, commas = TRUE))
}, character(4)))
set_body("cran_marks", marks, c("PA", "CS", "CS-pair"))

models <- c("Poisson", "one", "batch", "batch_shared", "M1_shared", "M2_shared")
score <- read_run("grid_scores")
timing <- read_run("timing")
timing_cells <- t(vapply(models, function(model) {
  row <- timing[timing$model == model, ]
  score_for <- function(year) score$score[score$model == model & score$year == year]
  stopifnot(nrow(row) == 1L)
  c(row$npar, numeric_cell(row$full, 1L, TRUE),
    numeric_cell(score_for(2024), 1L, TRUE), numeric_cell(score_for(2025), 1L, TRUE),
    decimal(row$KS, 3L), decimal(row$lag, 3L))
}, character(6)))
set_body("cran_timing", timing_cells, c("Calendar Poisson", "M0", "M1a", "M1b", "M1c", "M2"))

parameters <- read_run("timing_parameters")
parameters <- parameters[parameters$window == "full", ]
terms <- c("log_mu", "log_break", "log_reopening", "log_alpha_short", "log_tau_short",
           "delta", "log_amp_new_package", "log_amp_new_major", "gamma_B", "gamma_Delta")
estimates <- vapply(models, function(model) {
  rows <- parameters[parameters$model == model, ]
  value <- rows$estimate[match(terms, rows$term)]
  value[1:5] <- exp(value[1:5])
  vapply(value, numeric_cell, "", digits = 3L)
}, character(length(terms)))
set_body("cran_timing_est", estimates, terms)

update_fits <- lapply(paste0(update_files, "_full.rds"), readRDS)
release <- vapply(update_fits, function(fit) {
  x <- fit$release_parameters
  c(exp(x[1:3]), x[4:15], fit$upstream_edit_history, fit$mixture_probability, x[16:18],
    fit$parameters[c("mixture_add_shift", "mixture_delete_shift")],
    if (fit$law == "CS-pair") fit$parameters["mixture_migration_shift"] else NA_real_)
}, numeric(23))
set_body("cran_release_est", matrix(
  vapply(release, numeric_cell, "", digits = 4L), nrow = 23L),
  c(paste0("release_", names(update_fits[[1L]]$release_parameters)[1:15]), "upstream_eta",
    "mixture_probability", "mixture_new_shift", "mixture_major_shift", "mixture_update_shift",
    "mixture_add_shift", "mixture_delete_shift", "mixture_migration_shift"))

edit <- vapply(update_fits, function(fit) {
  p <- fit$parameters
  pair <- fit$law == "CS-pair"
  popularity <- if (fit$law == "PA") c("pa_add", "pa_delete") else
    c("popularity_add", "popularity_delete")
  terms <- c("log_m_add", "log_m_delete", "mean_add_new_package", "mean_add_new_major",
             "mean_add_log_outdegree", "mean_delete_log_outdegree", popularity,
             "age_decay_add", "age_decay_delete", "copy", if (pair) NA else "migration",
             "addition_shared_people", "deletion_shared_people", "migration_shared_people",
             "log_m_migration", "pair_popularity_add", "pair_popularity_delete", "pair_age_decay_add")
  value <- p[terms]
  means <- terms %in% c("log_m_add", "log_m_delete", "log_m_migration")
  value[means] <- exp(value[means])
  vapply(seq_along(terms), function(i)
    numeric_cell(value[i], 4L, dagger = terms[i] %in% fit$bound_parameters), "")
}, character(19))
set_body("cran_edge_directed", edit,
  c("add_mean", "delete_mean", "mean_add_new_package", "mean_add_new_major",
    "mean_add_log_outdegree", "mean_delete_log_outdegree", "popularity_add",
    "popularity_delete", "age_decay_add", "age_decay_delete", "copy", "migration",
    "addition_shared_people", "deletion_shared_people", "migration_shared_people",
    "migration_mean", "pair_popularity_add", "pair_popularity_delete", "pair_age_decay_add"))

if (file.exists(file.path(fits, "migration_wait_summary.csv"))) {
waits <- read.csv(file.path(fits, "migration_wait_summary.csv"))
specification <- c("one/CS-pair", "batch/CS-pair", "batch_shared/PA", "batch_shared/CS-1",
                   "batch_shared/CS-pair", "M1_shared/CS-pair", "M2_shared/CS-pair", "M2_shared/PA")
joint <- t(vapply(specification, function(key) {
  row <- waits[paste(waits$model, waits$law, sep = "/") == key, ]
  stopifnot(nrow(row) == 1L, row$origins == 23L)
  c(decimal(row$observed, 3L), decimal(row$predicted, 3L), decimal(row$brier, 3L),
    paste0(row$coverage, "/", row$origins))
}, character(4)))
set_body("cran_joint", joint, specification)
}

if (file.exists(file.path(fits, "downstream_wait_summary.csv"))) {
downstream <- read.csv(file.path(fits, "downstream_wait_summary.csv"))
downstream_models <- c("Observed", "CS-pair", "CS-pair + upstream edit history")
rows <- match(downstream_models, downstream$model)
stopifnot(nrow(downstream) == length(rows), !anyNA(rows))
set_body("cran_joint_downstream",
         cbind(decimal(downstream$first_wait[rows], 2L), decimal(downstream$count[rows], 3L)),
         cbind(c("--", "M1b", "M1b"), downstream_models))
}

# Long-run mean-intensity bounds under the fitted proposal-count mixture.
clock_fits <- readRDS(file.path(run, "timing.rds"))
mark_fit <- update_fits[[3L]]
lambda <- vapply(mark_fit$component_parameters$release,
                 function(p) sum(exp(p[1:3])), 0.)
second_moment <- (lambda + lambda^2) / -expm1(-lambda)
mixture <- c(1 - mark_fit$mixture_probability, mark_fit$mixture_probability)
activity_bound <- function(model) {
  p <- clock_fits[[model]]$full$parameters
  delta <- if ("delta" %in% names(p)) p[["delta"]] else 0
  stopifnot(delta >= 0, delta <= 2, !("gamma_B" %in% names(p)) || p[["gamma_B"]] <= 0)
  max_type <- max(c(1, exp(p[startsWith(names(p), "log_amp_")])))
  clip <- if ("gamma_Delta" %in% names(p)) 4^abs(p[["gamma_Delta"]]) else 1
  exp(p[["log_alpha_short"]]) * max_type * clip * sum(mixture * second_moment^(delta / 2))
}
bounds <- vapply(models[-1L], activity_bound, 0.)
write.csv(data.frame(model = names(bounds), bound = unname(bounds)),
          file.path(out, "activity_bounds.csv"), row.names = FALSE)
