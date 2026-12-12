#' Forecast dependencies from an observed graph
#'
#' Supply future publication seconds with \code{simulate_cran_updates}.
#' Use \code{simulate_cran_joint} to draw the publication times too.
#' In both cases the graph evolves after each simulated update. Personnel
#' are held fixed at the forecast origin. Updates from the origin onwards
#' are excluded from the input history.
#'
#' @param data Graph and history from \code{cran_update_data}.
#' @param times Ordered future Unix publication seconds in distinct bins.
#' @param parameters A fitted update model or a named parameter vector.
#' @param origin UTC bin boundary where the forecast starts.
#' @param timing Observed publication history and background calendar
#'   from \code{cran_timing_data}.
#' @param to Exclusive end of the forecast, at a UTC bin boundary.
#' @param clock Fitted timing model. The default uses M1b from the study.
#' @return A list of updates in the format accepted by \code{cran_update_data}.
#' @export
simulate_cran_updates <- function(data, times, parameters = cran_parameters(),
                                  origin = floor(times[1]/600)*600) {
  origin <- .cran_boundary(origin)
  if (!is.numeric(times) || !length(times) || any(!is.finite(times)) ||
      any(times != floor(times)) || any(diff(times %/% 600) <= 0) || times[1] < origin)
    stop("Use increasing future publication seconds in distinct bins")
  .cran_forecast(data, parameters, origin, times, numeric(), .cran_clock(), matrix(0,0,4))
}

#' @rdname simulate_cran_updates
#' @export
simulate_cran_joint <- function(data, timing, origin, to, parameters = cran_parameters(),
                                clock = .cran_clock()) {
  origin <- .cran_boundary(origin)
  to <- .cran_boundary(to)
  bins <- .cran_grid(timing, origin, to)
  past <- timing$events[timing$events[,1] < origin, , drop = FALSE]
  .cran_forecast(data, parameters, origin, numeric(), bins$ordinary, clock, past)
}

.cran_forecast <- function(data, parameters, origin, times, base, clock, past) {
  model <- .cran_par(parameters)
  if (!inherits(data, "cran_updates") || !is.finite(origin) || max(data$births) >= origin)
    stop("The initial graph must precede the forecast origin")
  data$updates <- data$updates[data$times < origin]
  cran_forward(data, model$par, model$law, times, origin, base,
               clock$parameters, clock$profile, past)
}
