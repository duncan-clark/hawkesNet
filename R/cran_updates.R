#' Model CRAN dependency updates in ten-minute bins
#'
#' Each version is named \code{package@major}. Supply at least
#' two versions in the graph before
#' the first update. Each update gives the first recorded publication
#' second and the net changes in its UTC ten-minute bin. Include earlier
#' updates to initialise the six-bin debut and seven-day edit histories.
#'
#' @param births Named numeric vector of first publication times of initial
#'   vertices, in Unix seconds. Use one name per version.
#' @param edges Two-column character matrix of source and target labels.
#' @param updates Ordered list of nonempty updates. Each has \code{time}
#'   (Unix seconds) and any of \code{births} (new version labels),
#'   \code{add} and \code{delete} (two-column edge matrices).
#'   Optional \code{published} gives a time for each birth in the same bin.
#'   It defaults to the update time.
#' @param people Optional data frame with columns \code{bin} (Unix seconds
#'   divided by 600 and rounded down), \code{package} (no major suffix)
#'   and \code{people} (list of positive integer IDs). A row replaces the
#'   previous roster. An unknown roster gives no shared personnel.
#' @param data Result of \code{cran_update_data}.
#' @param law Dependency law. CS-pair is the primary specification.
#' @param parameters Named vector from \code{cran_parameters} or a fitted
#'   \code{hawkesNet} CRAN model.
#' @param from,to Inclusive start and exclusive end of the scoring or
#'   training window, as UTC dates or Unix seconds at bin boundaries.
#'   Earlier updates initialise the graph. Later updates are ignored.
#' @param by_event Return separate log probabilities for each event.
#' @param se Compute stage-specific observed-information standard errors.
#' @return The constructor returns a portable list. \code{cran_parameters}
#'   gives the study training estimates. The likelihood returns a
#'   scalar or a data frame. The fit returns parameters, convergence codes,
#'   standard errors, and the complete log likelihood. Use
#'   \code{\link[=summary.network_update_fit]{summary}} to inspect the fit.
#' @details The release law is common to PA, CS-1 and CS-pair. We first fit
#'   release selection and background edits, then maximise the complete
#'   likelihood over the adoption scale and half-life. When fitting PA and
#'   CS-1, pass the fitted CS-pair object in \code{reference} to reuse its
#'   release law. See the installed guide in \code{cran/README.md}.
#' @param reference CS-pair fit on the same training window, required for
#'   the two single-edit comparisons.
#' @useDynLib hawkesNet, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @export
cran_update_data <- function(births, edges = NULL, updates = list(), people = NULL) {
  empty <- matrix(character(), 0L, 2L)
  links <- function(x) {
    if (!length(x)) return(empty)
    if (is.data.frame(x)) x <- as.matrix(x)
    if (!is.character(x) || !is.matrix(x) || ncol(x) != 2L || anyNA(x))
      stop("Use a two-column character matrix for edges")
    x
  }
  valid_names <- function(x) {
    is.character(x) && !anyNA(x) && !anyDuplicated(x) &&
      all(grepl("^[^@]+@(0|[1-9][0-9]{0,8})$", x))
  }
  if (!is.numeric(births) || !length(births) || !valid_names(names(births)) ||
      any(!is.finite(births)) || any(births != floor(births)))
    stop("Supply initial publication seconds named by distinct package@major labels")
  if (length(births) < 2L) stop("Supply at least two initial versions for dependency edits")
  if (!is.list(updates)) stop("Expected a list of updates")
  rows <- lapply(updates, function(x) {
    if (!is.list(x) || length(x$time) != 1L || !is.numeric(x$time) ||
        !is.finite(x$time) || x$time != floor(x$time))
      stop("Each update needs a whole publication second")
    labels <- if (is.null(x$births)) character() else x$births
    if (!valid_names(labels)) stop("Expected distinct new package@major labels")
    pub <- if (is.null(x$published)) rep(x$time, length(labels)) else x$published
    if (!is.numeric(pub) || length(pub) != length(labels) || any(!is.finite(pub)) ||
        any(pub != floor(pub) | pub %/% 600 != x$time %/% 600 | pub < x$time))
      stop("Birth times must lie in the update bin at or after its start")
    add <- links(x$add)
    drop <- links(x$delete)
    if (!(length(labels) + nrow(add) + nrow(drop))) stop("Empty update")
    list(time = x$time, births = labels, published = pub, add = add, delete = drop)
  })
  times <- vapply(rows, function(x) x$time, numeric(1))
  if (length(times) && (any(diff(times %/% 600) <= 0) ||
                        max(births) %/% 600 >= times[1] %/% 600))
    stop("Use increasing ten-minute bins after the initial births")
  if (is.null(people))
    people <- data.frame(bin = numeric(), package = character(), people = I(list()))
  if (!is.data.frame(people) || !all(c("bin","package","people") %in% names(people)) || !is.numeric(people$bin) ||
      any(!is.finite(people$bin) | people$bin != floor(people$bin)) ||
      !is.character(people$package) || anyNA(people$package) ||
      anyDuplicated(people[c("bin","package")]) || !is.list(people$people))
    stop("Use one personnel roster per package and bin")
  people$people <- lapply(people$people, function(ids) {
    if (length(ids) && (!is.numeric(ids) || anyNA(ids) ||
        any(ids < 1 | ids > .Machine$integer.max | ids != floor(ids))))
      stop("Personnel IDs must be positive integers")
    as.integer(ids)
  })
  structure(list(births = births, edges = links(edges), updates = rows, times = times,
                 people = people[order(people$bin), , drop = FALSE]), class = "cran_updates")
}

#' @rdname cran_update_data
#' @export
cran_parameters <- function(law = "CS-pair") {
  if (!is.character(law) || length(law) != 1L || !law %in% c("CS-pair", "PA", "CS-1"))
    stop("Choose CS-pair, PA or CS-1")
  # Ten-minute fits on 2020-2023, using target identity for adoption.
  common <- c(b = -2.777523739673263, ell_U = -1.4659381163779679,
              kappa = 2.5452982621912428, theta = 0.27182104710340177,
              xi_P = 1.6500662314535008, s = 0.00016812643223283809,
              h = 5.7230497092839876)
  edits <- switch(law,
    "CS-pair" = c(beta = 1.3499511172029675, ell_E = -1.9289993555106841,
                  psi = 0.15829107929684691, eta_A = 0.18650645322514697,
                  zeta = 5.2634528315467648, xi_A = 4.6813942075528576,
                  xi_D = -0.76840448356940205),
    "PA" = c(beta = 1.3541567113711073, ell_E = -1.7886623658108114,
             psi = 0.13997925838300754, eta_A = 0.18885891760810619,
             zeta = 5.5018831868913933, zeta_M = 2.3246078135281092),
    "CS-1" = c(beta = 1.3494798121314888, ell_E = -1.7881167649286023,
               psi = 0.15108588428101039, eta_A = 0.18715195447473409,
               zeta = 5.2765399723461446, zeta_M = 2.0342643543735566,
               xi_A = 4.6778208112300383, xi_D = -0.40373676096135491,
               xi_HM = 1.0021185345911674))
  c(common, edits)
}

.cran_boundary <- function(x) {
  if (is.character(x) || inherits(x, "Date")) x <- as.POSIXct(x, tz = "UTC")
  x <- as.numeric(x)
  if (length(x) != 1L || is.na(x) || (is.finite(x) && x %% 600 != 0))
    stop("Expected one UTC ten-minute boundary")
  x
}

.cran_window <- function(data, from, to) {
  if (!inherits(data, "cran_updates")) stop("Use cran_update_data()")
  from <- .cran_boundary(from)
  to <- .cran_boundary(to)
  if (!any(data$times >= from & data$times < to)) stop("No updates in this window")
  data$updates <- data$updates[data$times < to]
  cran_prepare(data, from)
}

.cran_par <- function(parameters) {
  if (inherits(parameters, "cran_fit")) parameters <- parameters$parameters
  laws <- c("CS-pair", "PA", "CS-1")
  law <- laws[vapply(laws, function(x) setequal(names(parameters), names(cran_parameters(x))), TRUE)]
  if (length(law) != 1L || !is.numeric(parameters) || anyDuplicated(names(parameters)) ||
      any(!is.finite(parameters)) || parameters["s"] < 0 || parameters["h"] <= 0)
    stop("Use a complete named parameter vector with s >= 0 and h > 0")
  list(par = parameters, law = unname(law))
}

.cran_score <- function(ptr, p, law) {
  release <- cran_sources(ptr, p, law)
  edits <- cran_edits(ptr, p, law)
  delta <- cran_adoption(ptr, p, law)
  release <- release + delta[,1]
  edits <- edits + delta[,2]
  data.frame(release = release, edits = edits, total = release + edits)
}

#' @rdname cran_update_data
#' @export
loglik_cran_updates <- function(data, parameters = cran_parameters(), from = -Inf,
                                to = Inf, by_event = FALSE) {
  model <- .cran_par(parameters)
  ptr <- .cran_window(data, from, to)
  score <- .cran_score(ptr, model$par, model$law)
  if (!by_event) return(sum(score$total))
  times <- data$times
  data.frame(time = times[times >= .cran_boundary(from) & times < .cran_boundary(to)], score)
}

# Estimate in blocks. The adoption parameters use log coordinates.
.cran_fit_block <- function(start, loss, lower, upper, se, adoption = FALSE) {
  if (adoption) {
    # The likelihood is flat in h as s tends to zero.
    fit <- stats::optim(start, function(x) {
      if (any(x < lower | x > upper)) return(Inf)
      loss(x)
    }, method = "Nelder-Mead", control = list(reltol = 1e-13))
  } else {
    fit <- stats::optim(start, loss, method = "L-BFGS-B", lower = lower, upper = upper,
                        control = list(factr = 30, maxit = 350, ndeps = rep(2e-5, length(start))))
  }
  if (fit$convergence != 0L) stop("Optimisation failed: ", fit$message)
  .cran_uncertainty(fit, loss, lower, upper, se)
}

# Use the same observed-information checks for the clock and each update block.
.cran_uncertainty <- function(fit, loss, lower, upper, se) {
  fit$se <- setNames(rep(NA_real_, length(fit$par)), names(fit$par))
  at_limit <- fit$par <= lower + 1e-5 | fit$par >= upper - 1e-5
  fit$boundary <- names(fit$par)[at_limit]
  if (se && !any(at_limit)) {
    info <- stats::optimHess(fit$par, loss, control = list(ndeps = rep(1e-4, length(fit$par))))
    if (all(is.finite(info)) && isTRUE(rcond(info) > 1e-10) &&
        min(eigen(info, symmetric = TRUE, only.values = TRUE)$values) > 0)
      fit$se[] <- sqrt(diag(solve(info)))
  }
  fit
}

#' @rdname cran_update_data
#' @export
fit_cran_updates <- function(data, law = "CS-pair", from = "2020-01-01", to = "2024-01-01",
                             reference = NULL, se = TRUE) {
  p <- cran_parameters(law)
  if (length(data$times) == 0) stop("No training events")
  primary <- law == "CS-pair"
  common <- c("b", "ell_U", "kappa", "theta", "xi_P", "s", "h")
  if (!primary && (!inherits(reference, "cran_fit") || reference$law != "CS-pair" ||
                   !identical(reference$window, c(.cran_boundary(from), .cran_boundary(to)))))
    stop("Supply the CS-pair fit for the same training window as reference")
  if (law != "PA" && !any(data$people$bin * 600 < .cran_boundary(to) &
                         lengths(data$people$people) > 0))
    stop("Supply dated personnel rosters to estimate shared-person effects")
  ptr <- .cran_window(data, from, to)
  errors <- p * NA_real_
  convergence <- integer()
  if (primary) {
    initial <- c(b = -2, ell_U = -1, kappa = 2, theta = .2)
    releases <- .cran_fit_block(initial, function(x) {
      p[names(x)] <- x
      -sum(cran_sources(ptr, p, law))
    }, c(-12,-12,-8,-4), c(4,4,8,4), se)
    p[names(initial)] <- releases$par
    errors[names(initial)] <- releases$se
    convergence["release"] <- releases$convergence
  } else {
    p[common] <- reference$parameters[common]
    errors[common] <- reference$standard_errors[common]
  }

  start <- c(beta = 1.3, ell_E = -2, psi = .15, eta_A = .18, zeta = 5,
             xi_A = 4.5, xi_D = -.5, xi_P = 1.5, zeta_M = 2, xi_HM = 1)
  start <- start[intersect(names(start), c(setdiff(names(p),common), if (primary) "xi_P"))]
  edges <- .cran_fit_block(start, function(x) {
    p[names(x)] <- x
    -sum(cran_edits(ptr, p, law))
  }, c(-8,-8,-4,0,rep(-12,length(start)-4)), c(4,4,4,2,rep(12,length(start)-4)), se)
  p[names(start)] <- edges$par
  errors[names(start)] <- edges$se
  convergence["edits"] <- edges$convergence

  if (primary) {
    # Refresh the cached background probabilities at the estimates.
    cran_sources(ptr, p, law)
    cran_edits(ptr, p, law)
    adoption <- .cran_fit_block(log(c(s = 1e-4, h = 4)), function(x) {
      p[c("s","h")] <- exp(x)
      -sum(cran_adoption(ptr, p, law))
    }, log(c(1e-10,.01)), log(c(10,1e4)), se, adoption = TRUE)
    p[c("s","h")] <- exp(adoption$par)
    errors[c("s","h")] <- adoption$se * exp(adoption$par)
    convergence["adoption"] <- adoption$convergence
  }
  if (se && anyNA(errors)) warning("Some blocks have boundary or singular estimates. Their SEs are unavailable.")
  window <- c(.cran_boundary(from), .cran_boundary(to))
  structure(list(parameters = p, standard_errors = errors, law = law,
                 window = window, convergence = convergence,
                 loglik = sum(.cran_score(ptr, p, law)$total), call = match.call(),
                 nobs = sum(data$times >= window[1] & data$times < window[2]),
                 boundary = if (primary) c(releases$boundary, edges$boundary, adoption$boundary)
                            else edges$boundary, se = se), class = "cran_fit")
}
