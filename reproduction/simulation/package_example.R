# Exercise the installed package independently of the archival study engines.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
library(hawkesNet)
set.seed(20261128)
model <- network_update_model("PA", "M2", summary = "anchor_threshold")
path <- simulate_network_updates(model, horizon = 5)
likelihood <- loglik_network_updates(path, model)
fit <- fit_network_updates(path, model, fixed = setdiff(names(model$parameters), "mu"))
stopifnot(is.finite(likelihood$loglik), is.finite(fit$loglik), fit$convergence == 0L)
write.csv(data.frame(events = length(path$times), loglik = likelihood$loglik, mu = fit$parameters[["mu"]]),
          file.path(args[1L], "package_example.csv"), row.names = FALSE)
