# Score forecasts of the same hourly edit indicator from three observation clocks.
args <- commandArgs(TRUE)
if (length(args) != 3L) stop("Usage: Rscript fit.R COUNTS.csv TIMING_DIR OUTPUT")
counts_file <- args[1L]
timing <- args[2L]
output <- args[3L]
dir.create(output, recursive = TRUE, showWarnings = FALSE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
Rcpp::sourceCpp(file.path(dirname(normalizePath(script)), "clock.cpp"),
                cacheDir = file.path(output, "compile-cache"))

cut_days <- c(365L, 1826L, 2192L, 2557L)
records <- read.csv(counts_file)
stopifnot(nrow(records) > 0L, all(records$second >= 0), all(records$second < tail(cut_days, 1L) * 86400),
          all(diff(records$second) > 0), all(records$pubs > 0), all(records$edits >= records$pubs))
days <- read.csv(file.path(timing, "daily_calendar.csv"), nrows = tail(cut_days, 1L))
clock <- read.csv(file.path(timing, "clock.csv"))
stopifnot(identical(clock$hour, 0:23), nrow(days) == tail(cut_days, 1L),
          all(as.Date(days$date) == as.Date("2019-01-01") + seq_len(nrow(days)) - 1L),
          all(days$phase %in% c("ordinary", "break", "reopening")))
base <- rep(ifelse(days$phase == "reopening", 1, days$profile), each = 24) * clock$multiplier
phase <- rep(days$phase, each = 24)
baseline <- function(parameters) {
  base * exp(parameters[1L] + parameters[2L] * (phase == "break") +
               parameters[3L] * (phase == "reopening"))
}
times <- records$second / 86400
hours <- records$second %/% 3600
observed <- tabulate(hours + 1L, nbins = length(base)) > 0L
cut_hours <- 24L * cut_days
windows <- list(
  `2024` = seq.int(cut_hours[2L] + 1L, cut_hours[3L]),
  `2025` = seq.int(cut_hours[3L] + 1L, cut_hours[4L])
)

fit_clock <- function(event_times, counts) {
  n_train <- sum(counts[event_times >= cut_days[1L] & event_times < cut_days[2L]])
  stopifnot(n_train > 0L)
  objective <- function(p) {
    -edit_timing_ll(event_times, counts, baseline(p), p, cut_days[1L], cut_days[2L]) / n_train
  }
  delays <- c(.02, .2, 2, 20)
  fits <- lapply(delays, function(tau) {
    optim(log(c(5, .02, 1.5, .25, tau)), objective, method = "L-BFGS-B",
          lower = log(c(.001, .0001, .0001, 1e-8, 1 / 86400)),
          upper = log(c(1000, 50, 50, 5, 100)),
          control = list(maxit = 500, factr = 10, ndeps = rep(1e-5, 5)))
  })
  values <- vapply(fits, `[[`, 0., "value")
  statuses <- vapply(fits, `[[`, 0L, "convergence")
  good <- which(statuses == 0L)
  if (!length(good)) stop("No converged edit/publication clock fit")
  best <- good[which.min(values[good])]
  stopifnot(values[best] <= min(values) + 1e-7, sum(abs(values - values[best]) < 1e-7) >= 2L)
  list(parameters = fits[[best]]$par,
       starts = data.frame(initial_tau_days = delays, objective_per_event = values,
                           status = statuses, selected = seq_along(fits) == best))
}

scores <- parameters <- starts <- list()
hour_starts <- sort(unique(hours)) / 24
series <- list(
  "Native releases" = list(time = times, count = records$pubs),
  "Individual edits" = list(time = times, count = records$edits),
  "Hourly edit bundles" = list(time = hour_starts, count = rep(1, length(hour_starts)))
)
for (model in names(series)) {
  data <- series[[model]]
  fit <- fit_clock(data$time, data$count)
  p <- fit$parameters
  starts[[model]] <- cbind(model = model, fit$starts)
  parameters[[model]] <- data.frame(model = model,
    term = c("mu", "break", "reopening", "mass", "tau"), estimate = exp(p))
  prediction <- hour_probs(data$time, data$count, baseline(p), p, model == "Hourly edit bundles")
  for (year in names(windows)) {
    rows <- windows[[year]]
    actual <- observed[rows]
    prob <- prediction[rows]
    scores[[length(scores) + 1L]] <- data.frame(model = model, year = as.integer(year),
      hours = length(rows), observed = sum(actual), expected = sum(prob),
      logscore = sum(ifelse(actual, log(prob), log1p(-prob))),
      brier = mean((actual - prob)^2), mass = exp(p[4L]), tau = exp(p[5L]))
  }
}
training_probability <- mean(observed[seq.int(cut_hours[1L] + 1L, cut_hours[2L])])
constant <- lapply(names(windows), function(year) {
  data.frame(year = as.integer(year), probability = training_probability,
             brier = mean((observed[windows[[year]]] - training_probability)^2))
})
audit <- data.frame(
  publications = sum(records$pubs), distinct_publication_seconds = nrow(records),
  occupied_hours = sum(observed), tied_edit_fraction_2025 = with(records, {
    in_2025 <- second >= cut_days[3L] * 86400
    sum(edits[in_2025 & edits > 1L]) / sum(edits[in_2025])
  })
)
write_result <- function(x, name) write.csv(x, file.path(output, name), row.names = FALSE)
write_result(do.call(rbind, scores), "scores.csv")
write_result(do.call(rbind, parameters), "parameters.csv")
write_result(do.call(rbind, starts), "optimisation.csv")
write_result(do.call(rbind, constant), "constant_brier.csv")
write_result(audit, "audit.csv")
print(do.call(rbind, scores), row.names = FALSE)
