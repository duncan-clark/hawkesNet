# Compare held-out complete-update log scores within each recording width.
args <- commandArgs(trailingOnly = TRUE)
usage <- "Usage: Rscript update_sensitivity.R WORK UPDATE_FITS OUTPUT.csv [MINUTES ...]"
if (identical(args, "--help")) {
  cat(usage, "\n")
  quit(save = "no")
}
if (length(args) < 3L) stop(usage, call. = FALSE)
widths <- c(10L, 60L, 180L, 720L, 1440L)
if (length(args) > 3L) widths <- as.integer(args[-(1:3)])
if (anyNA(widths) || any(widths <= 0L)) stop("Expected positive bin widths")
work <- args[1L]
fits <- args[2L]
output <- args[3L]
laws <- c("PA", "CS-1", "CS-pair")
years <- c(2024L, 2025L)

compare_width <- function(minutes) {
  path <- file.path(work, paste0("bin_", minutes), "marks", "batches.json")
  batches <- jsonlite::fromJSON(path)
  n_selected <- vapply(years, function(year) sum(batches$sources[batches$year == year]), 0)
  fits_by_law <- lapply(laws, function(law) {
    path <- file.path(fits, paste0("updates_", minutes, "_", law, "_train.rds"))
    fit <- readRDS(path)
    stopifnot(identical(fit$law, law), identical(fit$window, "train"),
              is.null(fit$upstream_edit_history))
    fit
  })
  held_out <- vapply(fits_by_law, function(fit) {
    vapply(as.character(years), function(year) fit$predictive[[year]]$update_loglik, 0)
  }, numeric(length(years)))
  data.frame(minutes = minutes, year = years, selected_major_versions = n_selected,
             PA = held_out[, 1L], CS = held_out[, 2L], CS_pair = held_out[, 3L],
             CS_minus_PA_per_selection = (held_out[, 2L] - held_out[, 1L]) / n_selected,
             CS_pair_minus_CS_per_selection = (held_out[, 3L] - held_out[, 2L]) / n_selected)
}

results <- do.call(rbind, lapply(widths, compare_width))
write.csv(results, output, row.names = FALSE)
gain <- range(results$CS_pair_minus_CS_per_selection[results$year == 2025L])
cat(sprintf("2025 CS-pair gain per selected major version: %.3f to %.3f\n", gain[1L], gain[2L]))
