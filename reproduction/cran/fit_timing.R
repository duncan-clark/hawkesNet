# Fit the paper's continuous-time clocks; score the observed recording grid.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:3)
  stop("Usage: Rscript fit_timing.R CACHE OUTPUT [hourly|sensitivity]")
cache <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
mode <- if (length(args) >= 3L) match.arg(args[3], c("hourly", "sensitivity")) else "hourly"
reference <- if (length(args) == 4L) readRDS(args[4]) else list()
if (!is.null(reference$fits)) reference <- reference$fits
dir.create(out, recursive = TRUE, showWarnings = FALSE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
here <- file.path(dirname(normalizePath(script)), "timing")
source(file.path(here, "calendar.R"))
source(file.path(here, "likelihood.R"))

times <- read.csv(file.path(cache, "batches.csv.gz"))$time
daily <- daily_calendar(times, cut_days[4] + 1L)
phase_day <- publication_phase(file.path(here, "publication_phases.csv"), length(daily))
d <- hawkesNet::cran_timing_data(cache, release_types = TRUE, calendar = daily)
stopifnot(identical(times, d$times))
if (mode == "hourly") {
  stopifnot(all(abs(times * 24 - round(times * 24)) < 1e-7))
  clock <- clock_calendar(times, daily)
  slots <- 24L
  kernels <- 1L
  models <- c("Poisson", "one", "batch", "batch_shared", "M1_shared", "M2_shared")
  write.csv(data.frame(hour = 0:23, multiplier = clock),
            file.path(out, "clock.csv"), row.names = FALSE)
} else {
  clock <- 1
  slots <- 1L
  kernels <- 2L
  models <- c("Poisson", "one", "M0", "batch", "batch_shared", "batch_split", "M1_split", "M2_split")
  starts <- read.csv(file.path(here, "sensitivity_starts.csv"))
  parents <- c(one = "Poisson", M0 = "one", batch = "M0", batch_shared = "batch",
               batch_split = "batch_shared", M1_split = "batch_split", M2_split = "M1_split")
}
write.csv(data.frame(date = calendar_origin + seq_along(daily) - 1L,
                     profile = daily, phase = phase_day),
          file.path(out, "daily_calendar.csv"), row.names = FALSE)
base <- rep(ifelse(phase_day == "reopening", 1, daily), each = slots) * clock
phase <- rep(match(phase_day, c("ordinary", "break", "reopening")), each = slots)

window_data <- function(begin, end, shift = 0) {
  x <- d
  keep <- d$times + shift < end - 1e-9
  x$times <- d$times[keep] + shift
  pointers <- seq_len(sum(keep) + 1L)
  x$tp <- d$tp[pointers]
  x$cp <- d$cp[pointers]
  slot <- function(t) pmin(floor(t * slots + 1e-8) + 1L, length(base))
  integral <- lapply(1:3, function(k) {
    rate <- base * (phase == k)
    area <- c(0, cumsum(rate) / slots)
    function(t) {
      j <- slot(t)
      area[j] + (t - (j - 1L) / slots) * rate[j]
    }
  })
  right <- c(x$times, end)
  left <- pmin(right, pmax(c(0, x$times), begin))
  at <- slot(x$times)
  endpoint <- slot(end)
  list(x = x, kernels = kernels, cum = integral,
       exposure = sapply(integral, function(f) f(right) - f(left)),
       base = base[at], phase = phase[at], beg = begin, end = end,
       take = x$times >= begin - 1e-9, end_base = base[endpoint], end_phase = phase[endpoint])
}

initial_parameters <- function(model, parent) {
  keys <- layout(model, kernels)$names
  p <- setNames(numeric(length(keys)), keys)
  if (mode == "hourly") {
    p["log_mu"] <- log(5)
    p["log_break"] <- -3
  }
  if (model == "one") {
    p["log_alpha_short"] <- if (mode == "hourly") log(.15) else log(.05)
    p["log_tau_short"] <- if (mode == "hourly") log(.25) else log(.05)
  }
  reuse <- intersect(names(parent), keys)
  p[reuse] <- parent[reuse]
  if (model == "M0") {
    if (parent["log_tau_short"] > 0) {
      p["log_alpha_long"] <- parent["log_alpha_short"]
      p["log_alpha_short"] <- log(1e-8)
      p["log_tau_short"] <- log(.05)
      p["log_tau_long"] <- parent["log_tau_short"]
    } else {
      p["log_alpha_long"] <- log(1e-8)
      p["log_tau_short"] <- min(0, p["log_tau_short"])
      p["log_tau_long"] <- 0
    }
  }
  if (model == "batch_split") {
    for (kind in c("new_package", "new_major")) {
      key <- paste0("log_amp_", kind)
      p[paste0(key, c("_short", "_long"))] <- parent[key]
    }
  }
  p
}

alternate_start <- function(start) {
  alternative <- start
  if ("log_tau_short" %in% names(start))
    alternative["log_tau_short"] <- if (kernels == 1L || model == "one") log(3) else log(.05)
  if ("gamma_Delta" %in% names(start)) alternative["gamma_Delta"] <- -1
  alternative
}

best_fit <- function(model, info, candidates) {
  candidates <- Filter(length, candidates)
  fits <- lapply(candidates, function(p) {
    tryCatch(fit_clock(model, info, p), error = function(e) {
      message(conditionMessage(e))
      NULL
    })
  })
  fits <- Filter(Negate(is.null), fits)
  if (!length(fits)) stop("No successful fit for ", model)
  fits[[which.max(vapply(fits, `[[`, 0, "loglik"))]]
}

train <- window_data(cut_days[1], cut_days[2])
full <- window_data(cut_days[1], cut_days[4])
heldout <- list(window_data(cut_days[2], cut_days[3]), window_data(cut_days[3], cut_days[4]))
jobs <- rows <- list()
previous <- NULL
for (model in models) {
  if (mode == "hourly") {
    start <- initial_parameters(model, previous)
    fit_train <- best_fit(model, train, list(start, alternate_start(start)))
    p <- fit_train$parameters
    fit_full <- best_fit(model, full, list(p, alternate_start(p)))
  } else {
    saved_start <- function(window) {
      row <- starts[starts$model == model & starts$window == window, ]
      p <- setNames(row$value, row$term)[layout(model, kernels)$names]
      stopifnot(!anyNA(p))
      p
    }
    parent <- if (model == "Poisson") list() else jobs[[parents[[model]]]]
    from_parent <- function(window) {
      if (!is.null(parent[[window]])) initial_parameters(model, parent[[window]]$parameters)
    }
    start <- saved_start("train")
    fit_train <- best_fit(model, train, list(start, from_parent("train")))
    fit_full <- best_fit(model, full, list(fit_train$parameters, saved_start("full"), from_parent("full")))
  }
  if (model == "M2_shared") {
    # Check an interior start for the weakly identified new-package weight.
    interior <- fit_full$parameters
    interior["log_amp_new_package"] <- -4
    candidate <- fit_clock(model, full, interior)
    if (candidate$loglik > fit_full$loglik) fit_full <- candidate
  }
  previous <- fit_train$parameters
  jobs[[model]] <- list(train = fit_train, full = fit_full)
  rows[[model]] <- data.frame(model = model, npar = length(start), train = fit_train$loglik,
    full = fit_full$loglik,
    score2024 = fit_eval(previous, heldout[[1]], model, FALSE)$loglik,
    score2025 = fit_eval(previous, heldout[[2]], model, FALSE)$loglik)
  print(rows[[model]], row.names = FALSE)
}
saveRDS(jobs, file.path(out, "timing.rds"))
source(file.path(here, "diagnostics.R"))
