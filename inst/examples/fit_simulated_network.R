# Simulate a growing network and estimate all nine parameters from one path.
# Requires only hawkesNet. Run the whole file in a fresh R session.
library(hawkesNet)

# All edits at an update involve one vertex, the anchor. If the anchor
# has at least five ties just afterwards, this update contributes twice
# as much excitation to the event rate because exp(gamma_B) = 2.
truth <- c(mu = 1, K = 0.5, beta = 1.5, gamma_B = log(2),
           omega_B = 0.5, omega_A = 1.5, omega_D = 1.5,
           theta_A = 1, theta_D = 0)
generator <- network_update_model(mark = "PA", timing = "M1",
                                  threshold = 5, parameters = truth)

# Start with two vertices joined by one edge. New vertices can arrive,
# and each update can add and delete several ties at the same time.
set.seed(12)
path <- simulate_network_updates(generator, horizon = 100)
print(length(path$times))
print(path$updates[[1]])

# Fit from different starting values, including zero degree feedback.
# The threshold and the anchor selection rule stay fixed.
start <- network_update_model(mark = "PA", timing = "M1",
                              threshold = 5, parameters = c(gamma_B = 0))
fit <- fit_network_updates(path, start)
print(summary(fit))

# Compare the estimates with the generating values. Exponentiating gamma_B
# gives the multiplier on excitation for an anchor with at least five ties.
results <- cbind(truth, start = start$parameters, estimate = coef(fit))
print(round(results, 3))
print(c(true_multiplier = exp(truth[["gamma_B"]]),
        fitted_multiplier = exp(coef(fit)[["gamma_B"]])))
print(exp(confint(fit, "gamma_B")))

# Count vertices and edges after each complete update, including time zero.
births <- vapply(path$updates, function(u) u$births, numeric(1))
net_change <- vapply(path$updates, function(u) length(u$add) - length(u$delete),
                     numeric(1))
size <- data.frame(time = c(0, path$times),
                   vertices = nrow(path$initial) + cumsum(c(0, births)),
                   edges = sum(path$initial) / 2 + cumsum(c(0, net_change)))
print(tail(size, 1))
if (interactive()) {
  matplot(size$time, size[c("vertices", "edges")], type = "s", lwd = 2,
          col = c("#00797B", "#AD4934"), lty = 1:2,
          xlab = "Time", ylab = "Count")
  legend("topleft", c("Vertices", "Edges"), col = c("#00797B", "#AD4934"),
         lty = 1:2, lwd = 2, bty = "n")
}
