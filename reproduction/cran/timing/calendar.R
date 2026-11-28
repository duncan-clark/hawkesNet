# Reconstruct the frozen ordinary-day profiles from calibration-year updates.
calendar_origin <- as.Date("2019-01-01")
cut_days <- as.numeric(as.Date(c("2020-01-01", "2024-01-01", "2025-01-01", "2026-01-01")) -
                        calendar_origin)

daily_calendar <- function(times, days) {
  dates <- calendar_origin + seq_len(days) - 1L
  cal <- seq_len(cut_days[1])
  frame <- data.frame(
    count = tabulate(floor(times[times < cut_days[1]]) + 1L, nbins = days),
    weekday = factor(format(dates, "%u"), levels = 1:7),
    week = factor(pmin(52L, (as.integer(format(dates, "%j")) - 1L) %/% 7L + 1L),
                  levels = 1:52)
  )
  fit <- glm(count ~ weekday + week, poisson(), data = frame[cal, ],
             control = glm.control(epsilon = 1e-11, maxit = 100))
  stopifnot(fit$converged, fit$rank == 58L)
  multiplier <- predict(fit, frame, type = "response")
  multiplier / mean(multiplier[cal])
}

clock_calendar <- function(times, daily) {
  n <- cut_days[1]
  counts <- tabulate(round(24 * times[times < n]) + 1L, nbins = 24L * n)
  observed <- matrix(counts, ncol = 24L, byrow = TRUE)
  estimate <- function(y) {
    score <- function(log_rate) {
      hazard <- exp(log_rate) * daily[seq_len(n)]
      sum(hazard * y / expm1(hazard) - hazard * (1 - y))
    }
    exp(uniroot(score, c(-20, 5), tol = 1e-11)$root)
  }
  profile <- apply(observed, 2L, estimate)
  profile / mean(profile)
}

publication_phase <- function(phase_file, days) {
  dates <- calendar_origin + seq_len(days) - 1L
  intervals <- read.csv(phase_file)
  phase <- rep("ordinary", days)
  for (i in seq_len(nrow(intervals))) {
    in_period <- dates >= as.Date(intervals$first_date[i]) &
      dates <= as.Date(intervals$last_date[i])
    phase[in_period] <- intervals$phase[i]
  }
  phase
}
