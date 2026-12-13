#' Summarise a fitted network model
#'
#' @param object A fit from \code{\link{fit_network_updates}},
#'   \code{\link{fit_cran_updates}} or \code{\link{fit_cran_timing}}.
#' @param ... Further arguments for S3 methods.
#'
#' @details
#' \code{coef(fit)} gives the named estimates and \code{coef(summary(fit))}
#' gives the coefficient table. \code{nobs(fit)} counts updates in the fitting
#' window. For \code{fit_network_updates}, \code{logLik(fit)} uses the number
#' of free parameters, and \code{vcov(fit)} and \code{confint(fit)} use the
#' observed information on the reported parameter scale.
#'
#' The table gives a Wald statistic and a two-sided normal p-value for
#' coefficients that can take either sign and have a finite positive
#' standard error. The null value is zero on the reported scale. For a log
#' coefficient this corresponds to one on the original scale. When zero
#' lies on or outside the parameter bounds, the two test columns are blank
#' in the printed summary and contain \code{NA} in the coefficient matrix.
#' Weak identification can make Wald tests unreliable, especially for
#' later degree feedback.
#'
#' Fixed parameters have no estimated uncertainty. CRAN standard errors
#' condition on earlier fitting stages, including the fixed publication
#' profile in the timing fit.
#'
#' @return A printable summary containing the call, model description,
#'   coefficient matrix, log likelihood, update count and fit diagnostics.
#' @examples
#' set.seed(12)
#' model <- network_update_model()
#' path <- simulate_network_updates(model, horizon = 5)
#' fit <- fit_network_updates(path, model, fixed = setdiff(names(model$parameters), "mu"))
#' summary(fit)
#' coef(summary(fit))["mu", ]
#' @export
summary.network_update_fit <- function(object, ...) {
  m <- object$model
  edits <- switch(m$mark, PA = "Preferential attachment (PA)", "CS-1" = "Change statistics (CS-1)")
  timing <- switch(m$timing, M0 = "no network feedback (M0)", M1 = "static feedback (M1)",
                   M2 = "dynamic feedback (M2)")
  label <- paste(edits, timing, sep = ", ")
  details <- paste(.update_count(object$nobs), "over", object$horizon,
                   if (object$horizon == 1) "time unit" else "time units")
  if (m$timing != "M0") {
    degree <- switch(m$summary,
      anchor_threshold = paste("Anchor degree threshold", m$threshold),
      degree_exposure = paste("Degree exposure with scale", m$scale),
      log_degree = "Log degree")
    details <- c(details, degree)
  }
  note <- NULL
  if (!isTRUE(object$hessian)) {
    note <- "Standard errors were not requested."
  } else if (length(object$boundary) || object$convergence != 0L) {
    note <- "Standard errors require convergence away from the bounds."
  } else if (anyNA(object$standard_errors[setdiff(names(object$parameters), object$fixed)])) {
    note <- "The observed information could not support standard errors."
  }
  if (m$timing == "M2" && !"gamma_Delta" %in% object$fixed)
    note <- c(note, "Check identification of later feedback before interpreting gamma_Delta.")
  constrained <- names(object$parameters)[object$bounds$lower >= 0 | object$bounds$upper <= 0]
  .fit_summary(object, label, details, note, constrained)
}

.update_count <- function(n) paste(n, if (n == 1L) "update" else "updates")

.cran_period <- function(object) {
  ends <- format(as.POSIXct(object$window, origin = "1970-01-01", tz = "UTC"),
                 "%Y-%m-%d %H:%M", tz = "UTC")
  count <- if (length(object$nobs)) paste(.update_count(object$nobs), "in") else "Fit on"
  paste0(count, " [", ends[1], ", ", ends[2], ") UTC")
}

#' @rdname summary.network_update_fit
#' @export
summary.cran_fit <- function(object, ...) {
  note <- if (identical(object$se, FALSE)) "Standard errors were not requested for this fit."
          else "Standard errors are conditional on earlier fitting stages."
  if (object$law != "CS-pair")
    note <- c(note, "Estimates and SEs for b, ell_U, kappa, theta, xi_P, s and h come from CS-pair.")
  if (anyNA(object$standard_errors) && !identical(object$se, FALSE))
    note <- c(note, "Standard errors are unavailable for some fitting stages.")
  .fit_summary(object, paste("CRAN dependency updates ", object$law), .cran_period(object),
               note, constrained = c("s", "h", "eta_A"))
}

#' @rdname summary.network_update_fit
#' @export
summary.cran_timing_fit <- function(object, ...) {
  note <- if (identical(object$se, FALSE)) {
    "Standard errors were not requested."
  } else if (is.null(object$standard_errors) || anyNA(object$standard_errors)) {
    "Standard errors are unavailable for this timing fit."
  } else {
    "Standard errors condition on the fitted publication profile and calendar."
  }
  .fit_summary(object, "CRAN update timing  M1b", .cran_period(object), note)
}

.fit_summary <- function(object, label, details, note, constrained = character()) {
  estimates <- object$parameters
  tab <- cbind(Estimate = estimates)
  if (!is.null(object$standard_errors)) {
    se <- object$standard_errors[names(estimates)]
    z <- rep(NA_real_, length(estimates))
    ok <- is.finite(se) & se > 0 & !names(estimates) %in% c(object$fixed, constrained)
    z[ok] <- estimates[ok] / se[ok]
    tab <- cbind(tab, "Std. Error" = se, "z value" = z, "Pr(>|z|)" = 2 * stats::pnorm(-abs(z)))
  }
  structure(list(call = object$call, model = label, details = details, coefficients = tab,
                 loglik = object$loglik, nobs = object$nobs, convergence = object$convergence,
                 boundary = object$boundary, fixed = object$fixed, note = note),
            class = "summary.hawkesNet_fit")
}

#' @export
print.summary.hawkesNet_fit <- function(x, digits = max(3L, getOption("digits") - 3L),
                                       signif.stars = FALSE, ...) {
  if (!is.null(x$call)) {
    cat("Call\n")
    print(x$call)
    cat("\n")
  }
  cat(x$model, x$details, sep = "\n")
  tab <- x$coefficients
  free <- !rownames(tab) %in% x$fixed
  if (any(free)) {
    cat("\nCoefficients\n")
    cf <- tab[free, , drop = FALSE]
    tests <- ncol(cf) == 4L && any(is.finite(cf[, 3L]))
    if (tests) {
      stats::printCoefmat(cf, digits = digits, signif.stars = signif.stars, na.print = "", ...)
      cat("Two-sided Wald tests against zero for coefficients that can take either sign.\n")
    } else {
      print(cf[, seq_len(min(2L, ncol(cf))), drop = FALSE], digits = digits, ...)
    }
  }
  if (any(!free)) {
    cat("\nFixed parameters\n")
    values <- tab[!free, 1L, drop = FALSE]
    colnames(values) <- "Value"
    print(values, digits = digits)
  }
  cat("\nLog likelihood  ", format(x$loglik, digits = digits + 2L), "\n", sep = "")
  if (!any(free)) cat("All parameters held fixed.\n")
  else if (all(x$convergence == 0L)) cat("Optimisation converged.\n")
  else cat("Optimisation did not converge. Code", x$convergence, "\n")
  if (length(x$boundary)) cat("At numerical bounds ", paste(x$boundary, collapse = ", "), "\n")
  if (length(x$note)) cat(x$note, sep = "\n")
  invisible(x)
}

#' @export
print.network_update_fit <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat(summary(x)$model, "\n\nCoefficients\n")
  print(x$parameters, digits = digits, ...)
  invisible(x)
}
#' @export
print.cran_fit <- print.network_update_fit
#' @export
print.cran_timing_fit <- print.network_update_fit

#' @importFrom stats coef
#' @export
coef.network_update_fit <- function(object, ...) object$parameters
#' @export
coef.cran_fit <- coef.network_update_fit
#' @export
coef.cran_timing_fit <- coef.network_update_fit

#' @importFrom stats nobs
#' @export
nobs.network_update_fit <- function(object, ...) {
  if (is.null(object$nobs)) NA_integer_ else object$nobs
}
#' @export
nobs.cran_fit <- nobs.network_update_fit
#' @export
nobs.cran_timing_fit <- nobs.network_update_fit

#' @importFrom stats logLik
#' @export
logLik.network_update_fit <- function(object, ...) {
  structure(object$loglik, df = length(object$parameters) - length(object$fixed),
            nobs = object$nobs, class = "logLik")
}

#' @importFrom stats vcov
#' @export
vcov.network_update_fit <- function(object, ...) object$covariance
