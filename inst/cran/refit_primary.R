# Rscript refit_primary.R data.rds output-directory
# data.rds contains either cran_update_data() or its named input arguments.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the update data RDS and an output directory")
library(hawkesNet)
data <- readRDS(args[1])
if (!inherits(data, "cran_updates")) data <- do.call(cran_update_data, data)
if (!dir.exists(args[2])) dir.create(args[2], recursive = TRUE)
if (length(list.files(args[2]))) stop("Please choose an empty output directory")
primary <- fit_cran_updates(data)
scores <- lapply(c("CS-pair","CS-1","PA"), function(law) {
  fit <- if (law == "CS-pair") primary else fit_cran_updates(data, law, reference = primary)
  saveRDS(fit, file.path(args[2], paste0(law, ".rds")))
  data.frame(law = law, training = fit$loglik,
             year2024 = loglik_cran_updates(data, fit, "2024-01-01", "2025-01-01"),
             year2025 = loglik_cran_updates(data, fit, "2025-01-01", "2026-01-01"))
})
write.csv(do.call(rbind, scores), file.path(args[2], "scores.csv"), row.names = FALSE)
