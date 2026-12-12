#' Likelihood and simulation for self-exciting network updates
#'
#' Models complete updates to a network, including simultaneous births,
#' additions and deletions. A Hawkes intensity governs event times and an
#' update law gives the probability of the observed edits.
#'
#' @section Small-network reference model:
#' Use \code{\link{network_update_model}} to choose the update law and timing
#' model, then \code{\link{simulate_network_updates}} to simulate a path or
#' \code{\link{network_update_data}} to supply observed updates.
#' \code{\link{fit_network_updates}} fits the model by maximum likelihood.
#'
#' @section Grouped proposals:
#' \code{\link{poisson_proposals}} specifies a law on unions of groups of
#' edits. \code{\link{sample_update}} draws an update and
#' \code{\link{logprob_update}} evaluates its log probability.
#'
#' @section CRAN application:
#' \code{\link{cran_update_data}} and \code{\link{fit_cran_updates}} fit the
#' update law. \code{\link{fit_cran_timing}} fits the event-time model.
#' \code{\link{simulate_cran_updates}} generates updates at supplied times
#' and \code{\link{simulate_cran_joint}} generates times and updates.
#' Find the guide with \code{system.file("cran", "README.md", package =
#' "hawkesNet")}. The guide includes a self-contained example.
#'
#' @section Example:
#' Run \code{source(system.file("examples", "example_network_updates.R",
#' package = "hawkesNet"))} for a short simulation and fit.
#'
#' @importFrom stats ave setNames
#' @importFrom utils head tail
#' @keywords package
"_PACKAGE"
