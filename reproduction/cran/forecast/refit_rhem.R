# Fit the conditional edit-set benchmark using 64 risk-set controls per case.
args <- commandArgs(TRUE)
if (identical(args, "--help")) {
  cat("Usage: Rscript refit_rhem.R CACHE REPLAY PERSONNEL_RDS OUTPUT [workers]\n")
  quit(save = "no")
}
if (!length(args) %in% 4:5)
  stop("Usage: Rscript refit_rhem.R CACHE REPLAY PERSONNEL_RDS OUTPUT [workers]")
cache <- normalizePath(args[1L], mustWork = TRUE)
replay <- args[2L]
output <- args[4L]
workers <- if (length(args) == 5L) as.integer(args[5L]) else 4L
stopifnot(is.finite(workers), workers >= 1L)
dir.create(output, recursive = TRUE, showWarnings = FALSE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
here <- dirname(normalizePath(script))
source(file.path(here, "engine.R"))
source(file.path(here, "../replay/common.R"))
native <- paper_engine(here, file.path(output, "cpp"), scheduled = TRUE)

terms <- c("add_popularity", "add_age", "add_copy", "add_higher_major", "add_shared_people",
           "delete_intercept", "delete_log_outdegree", "delete_popularity", "delete_age",
           "delete_shared_people", "migration", "migration_shared_people")
controls <- 64L
training_years <- 2020:2023
people <- hourly_people(args[3L])
records <- readRDS(file.path(replay, "records.rds"))
times <- vapply(records, `[[`, 0., "time")
stopifnot(length(times) > 0L, all(diff(times) > 0), all(abs(times * 24 - round(times * 24)) < 1e-8))
publications <- ns$.cran_publications(cache)
clock <- setNames((publications$epoch - epoch_seconds) / 86400, publications$name)
records <- lapply(records, function(record) {
  record$clocks <- unname(clock[record$births])
  if (anyNA(record$clocks)) stop("A replay birth is missing its publication time")
  record
})
choices_path <- function(year) file.path(output, sprintf("choices_%d.rds", year))
ten_minute_bin <- function(day) as.integer(epoch_seconds / 600) + round(144 * day)

prepare_year <- function(year) {
  dest <- choices_path(year)
  if (file.exists(dest)) return(TRUE)
  start_date <- as.Date(sprintf("%d-01-01", year))
  start <- as.numeric(start_date - epoch)
  end <- as.numeric(as.Date(sprintf("%d-01-01", year + 1L)) - epoch)
  state <- graph_snapshot(file.path(cache, "summaries"), as.character(start_date - 1L), publications)
  state <- ns$.cran_people_at(state, people, ten_minute_bin(start))
  in_year <- people$bin >= ten_minute_bin(start) & people$bin < ten_minute_bin(end)
  history <- lapply(people, `[`, in_year)
  set.seed(20261110L + year)
  choices <- native$rhem_choice_data(state, records[times >= start & times < end], history, controls)
  colnames(choices$x) <- terms
  save_replay(choices, dest, compress = FALSE)
  message(year, ": prepared ", choices$groups, " strata")
  TRUE
}

prepared <- parallel::mclapply(training_years, prepare_year,
                               mc.cores = min(workers, length(training_years)))
if (!all(vapply(prepared, isTRUE, FALSE))) stop("RHEM risk-set preparation failed")
sets <- lapply(training_years, function(year) readRDS(choices_path(year)))
groups <- sum(vapply(sets, `[[`, 0L, "groups"))
x <- do.call(rbind, lapply(sets, `[[`, "x"))
offset <- unlist(lapply(sets, `[[`, "offset"), use.names = FALSE)
rm(sets)
stopifnot(groups > 0L, nrow(x) == groups * (1L + controls), length(offset) == nrow(x))
cases <- seq.int(1L, nrow(x), by = 1L + controls)
stopifnot(all(x[cases, ] == 0), all(offset[cases] == 0))

last <- value <- NULL
evaluate <- function(parameters) {
  if (!identical(parameters, last)) {
    value <<- native$rhem_objective(x, offset, parameters, controls + 1L)
    last <<- parameters
  }
  value
}
objective <- function(parameters) evaluate(parameters)$value
gradient <- function(parameters) evaluate(parameters)$gradient
lower <- rep(-12, length(terms))
upper <- rep(12, length(terms))
age <- match(c("add_age", "delete_age"), terms)
lower[age] <- 0
upper[age] <- 2
fit_one <- function(start) {
  optim(start, objective, gradient, method = "L-BFGS-B", lower = lower, upper = upper,
        control = list(maxit = 1000, factr = 10, pgtol = 2e-7))
}
starts <- list(numeric(length(terms)), c(1, .2, 4, 1, 3, 10, .5, .2, 0, -.3, 3, .5))
fits <- lapply(starts, function(start) {
  initial <- fit_one(start)
  polished <- nlminb(initial$par, objective, gradient, lower = lower, upper = upper,
                     control = list(iter.max = 1600, eval.max = 3000, rel.tol = 1e-14, x.tol = 1e-12))
  fit_one(polished$par)
})

values <- vapply(fits, `[[`, 0., "value")
fit <- fits[[which.min(values)]]
score <- gradient(fit$par)
low <- fit$par <= lower + 1e-7
high <- fit$par >= upper - 1e-7
projected <- ifelse(low, pmin(0, score), ifelse(high, pmax(0, score), score))
stopifnot(fit$convergence == 0L, max(abs(projected)) < 2e-6, abs(diff(values)) < 1e-7)
names(fit$par) <- terms
save_replay(fit, file.path(output, "rhem_fit.rds"))
write.csv(data.frame(term = terms, estimate = fit$par, bound = low | high),
          file.path(output, "rhem_estimates.csv"), row.names = FALSE)
message(groups, " release-line strata, maximum projected score ", max(abs(projected)))
