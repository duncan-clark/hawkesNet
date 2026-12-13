#' Publication timing for the CRAN application
#'
#' The M1b clock permits one update per ten-minute bin. The start is
#' recorded to the second. Completed updates excite later bins according
#' to their size and composition. All times are Unix seconds.
#'
#' @param events Data frame with columns \code{time}, \code{existing},
#'   \code{new_package}, \code{new_major}. The last three count participating
#'   versions by type. Include earlier history to initialise excitation.
#' @param calendar Data frame with one row for each successive UTC hour.
#'   \code{time} is the hour's opening second, \code{base} the background
#'   multiplier and \code{phase} 1 for ordinary days, 2 for breaks, 3 for
#'   reopening days. An optional \code{ordinary} column supplies the
#'   ordinary-day forecast multiplier. It defaults to \code{base}.
#'   The default calendar covers 2019--2025.
#' @param data Result of \code{cran_timing_data}.
#' @param from,to Inclusive start and exclusive end of the observation
#'   period, in Unix seconds or as UTC dates. Use ten-minute boundaries.
#' @param fit Result of \code{fit_cran_timing}, or omit for the study clock.
#' @param se Compute observed-information standard errors for the eight
#'   coefficients, treating the publication profile and calendar as fixed.
#' @return The constructor returns an event series and fixed calendar.
#'   The fit returns the eight coefficients, their standard errors, the
#'   estimated publication profile, log likelihood and convergence code.
#'   Standard errors are unavailable at numerical bounds or when the
#'   information is singular, indefinite or poorly conditioned. Use
#'   \code{\link[=summary.network_update_fit]{summary}} to inspect the fit.
#'   The likelihood includes survival up to the end of the window.
#' @export
cran_timing_data <- function(events, calendar = NULL) {
  events <- as.matrix(events[, c("time","existing","new_package","new_major"), drop = FALSE])
  if (!is.numeric(events) || any(!is.finite(events)) || any(events != floor(events)) ||
      any(diff(events[,1] %/% 600) <= 0) || any(events[,-1] < 0) ||
      any(rowSums(events[,-1,drop = FALSE]) < 1))
    stop("Use increasing bins with one whole start second and at least one version")
  if (is.null(calendar)) {
    cal <- utils::read.csv(system.file("cran", "calendar.csv", package = "hawkesNet"))
    hour <- utils::read.csv(system.file("cran", "hour.csv", package = "hawkesNet"))
    calendar <- data.frame(time = 1546300800 + 3600 * (seq_len(nrow(cal)*24) - 1),
                           base = rep(cal$daily, each = 24) * hour$multiplier,
                           ordinary = rep(cal$ordinary, each = 24) * hour$multiplier,
                           phase = rep(cal$phase, each = 24))
  }
  if (!is.data.frame(calendar) || !all(c("time","base","phase") %in% names(calendar)) ||
      !nrow(calendar) || anyNA(calendar) || !is.numeric(calendar$time) ||
      !is.numeric(calendar$phase) || !is.numeric(calendar$base) ||
      (!is.null(calendar$ordinary) && (!is.numeric(calendar$ordinary) ||
        any(!is.finite(calendar$ordinary) | calendar$ordinary < 0))) || any(calendar$time %% 3600 != 0) ||
      any(diff(calendar$time) != 3600) || any(!is.finite(calendar$base) | calendar$base < 0) ||
      any(!calendar$phase %in% 1:3)) stop("Invalid UTC calendar")
  list(events = events, calendar = calendar)
}

.cran_clock <- function() {
  phase <- utils::read.csv(system.file("cran", "phase.csv", package = "hawkesNet"))
  list(parameters = c(log_mu = 2.1338551908519343, log_break = -3.3146567162087308,
                      log_reopening = .2316779138853016, log_alpha = -2.2058035748574225,
                      log_tau = -4.7403930956159162, delta = .3829057978926525,
                      beta_new = 1.601946090346372, beta_M = -.0514715145192732),
       profile = rep(phase$multiplier, phase$end_s-phase$begin_s))
}

.cran_grid <- function(data, from, to) {
  cal <- data$calendar
  if (!is.finite(from) || !is.finite(to) || from >= to || from < cal$time[1] ||
      to > tail(cal$time,1) + 3600) stop("Choose a nonempty period covered by the calendar")
  hours <- (seq(from,to-600,by=600) - cal$time[1]) %/% 3600 + 1
  ordinary <- if (is.null(cal$ordinary)) cal$base else cal$ordinary
  list(base = cal$base[hours], phase = as.integer(cal$phase[hours]), ordinary = ordinary[hours])
}

.cran_phase <- function(times, from, to) {
  # Every empty bin contributes all 600 seconds of exposure.
  cuts <- c(0:10,12,15,20,30,45,60,90,120,150,180,seq(240,600,60))
  counts <- tabulate(1 + times[times >= from & times < to] %% 600, 600)
  exposure <- (to-from)/600 - cumsum(counts)
  cell <- findInterval(0:599, cuts)
  group <- rowsum(cbind(counts,exposure), cell)
  h <- (group[,1] + .5) / pmax(group[,2], 1)
  h <- h[cell]
  unname(h / mean(h))
}

#' @rdname cran_timing_data
#' @export
loglik_cran_timing <- function(data, from, to, fit = .cran_clock()) {
  from <- .cran_boundary(from)
  to <- .cran_boundary(to)
  grid <- .cran_grid(data,from,to)
  cran_clock_loglik(data$events, grid$base, grid$phase, fit$profile, fit$parameters, from, to)
}

#' @rdname cran_timing_data
#' @export
fit_cran_timing <- function(data, from = "2020-01-01", to = "2024-01-01", se = TRUE) {
  from <- .cran_boundary(from)
  to <- .cran_boundary(to)
  grid <- .cran_grid(data, from, to)
  profile <- .cran_phase(data$events[,1], from, to)
  initial <- c(log_mu = 2, log_break = -3, log_reopening = 0, log_alpha = -2,
               log_tau = -4.6, delta = .5, beta_new = 1.5, beta_M = 0)
  loss <- function(x) -cran_clock_loglik(data$events, grid$base, grid$phase, profile, x, from, to)
  lower <- c(log(c(.001,1e-4,1e-4,1e-8,1/144)), -1,-8,-8)
  upper <- c(log(c(50,50,50,5,100)), 2,3,3)
  ans <- stats::optim(initial, loss, method = "L-BFGS-B", lower = lower, upper = upper,
    control = list(factr = 30, ndeps = rep(1e-5, 8)))
  if (ans$convergence != 0L) stop("Clock optimisation failed: ", ans$message)
  ans <- .cran_uncertainty(ans, loss, lower, upper, se)
  structure(list(parameters = ans$par, profile = profile, loglik = -ans$value,
                 convergence = ans$convergence, call = match.call(), window = c(from, to),
                 nobs = sum(data$events[,1] >= from & data$events[,1] < to),
                 boundary = ans$boundary, standard_errors = ans$se, se = se),
            class = "cran_timing_fit")
}
