args <- commandArgs(TRUE)
if (!length(args) || length(args) > 2L || (length(args) == 2L && args[2L] != "--smoke")) {
  stop("Usage: Rscript theory.R OUTPUT [--smoke]")
}
output <- args[1L]
smoke <- "--smoke" %in% args
dir.create(output, recursive = TRUE, showWarnings = FALSE)
end_exponent <- if (smoke) 3 else 6
repetitions <- if (smoke) 2L else 20L
chains <- if (smoke) 2L else 12L
set.seed(20261107)
colours <- c("#1F2937", "#0072B2", "#D55E00")
open_plot <- function(file, width = 6, height = 3.55) {
  pdf(file.path(output, file), width, height, family = "Helvetica")
  par(mar = c(3.8, 3.9, 0.8, 0.8), mgp = c(2.35, 0.6, 0), tcl = -0.25, las = 1)
}
open_plot("fig_m0m1m2.pdf")
lag <- seq(0, 4, length.out = 401)
plot(lag, exp(-lag), type = "n", ylim = c(0, 2.14),
     xlab = "Time since update", ylab = "Excitation from one update")
abline(v = c(1.2, 2.4), col = "grey80", lty = 3)
lines(lag, exp(-lag), col = colours[1], lwd = 1.6)
lines(lag, exp(.7 - lag), col = colours[2], lwd = 2.3)
m2_lag <- c(seq(0, 1.2, length.out = 121), seq(1.2, 2.4, length.out = 121),
            seq(2.4, 4, length.out = 161))
m2_amp <- c(rep(.7, 121), rep(.7 - 1.2, 121), rep(.7, 161))
lines(m2_lag, exp(m2_amp - m2_lag), col = colours[3], lwd = 1.7, lty = 2)
legend("topright", c("M0", "M1", "M2"), col = colours, lty = c(1, 1, 2),
       lwd = c(1.6, 2.3, 1.7), bty = "n", inset = .035)
dev.off()

Rcpp::sourceCpp(code = '
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>

// With beta=mu=1, invert w + excitation*(1-exp(-w)) = E.
// The rate decreases between events, so Newton steps from the lower
// bound E/(1+excitation) stay below the root.
double waiting_time(double E, double excitation) {
  double w = E / (1 + excitation);
  for (int i = 0; i < 50; ++i) {
    double delta = (E - w + excitation * std::expm1(-w)) /
      (1 + excitation * std::exp(-w));
    if (std::abs(delta) <= 1e-13 * w) return w;
    w += delta;
  }
  Rcpp::stop("Waiting-time inversion failed");
}

// [[Rcpp::export]]
Rcpp::NumericMatrix explosion_paths(Rcpp::IntegerVector checkpoints,
                                    int repetitions, double K, double gamma) {
  int end = checkpoints[checkpoints.size() - 1];
  Rcpp::NumericMatrix out(checkpoints.size(), repetitions);
  for (int r = 0; r < repetitions; ++r) {
    // Sampling an endpoint uniformly gives probability proportional to degree.
    std::vector<int> endpoints{0, 1}, degree(end + 2, 1);
    endpoints.reserve(2 * (end + 1));
    std::vector<double> memory(end + 2), last(end + 2);
    double t = 0, excitation = 0;
    int next = 0;
    for (int n = 1; n <= end; ++n) {
      double w = waiting_time(R::rexp(1), excitation);
      t += w;
      excitation *= std::exp(-w);
      int u = endpoints[static_cast<int>(R::runif(0, endpoints.size()))];
      double old_weight = std::pow(degree[u], gamma);
      double new_weight = std::pow(++degree[u], gamma);
      double old_memory = memory[u] * std::exp(last[u] - t);
      excitation += K * (new_weight + (new_weight - old_weight) * old_memory);
      memory[u] = old_memory + 1;
      last[u] = t;
      endpoints.push_back(u);
      endpoints.push_back(n + 1);
      if (n == checkpoints[next]) out(next++, r) = t;
    }
  }
  return out;
}

// [[Rcpp::export]]
Rcpp::NumericMatrix amplitude_chains(Rcpp::IntegerVector checkpoints, double chi,
                                    Rcpp::NumericVector gamma, int repetitions) {
  int end = checkpoints[checkpoints.size() - 1];
  Rcpp::NumericMatrix out(checkpoints.size(), gamma.size() * repetitions);
  // Cache weights by degree and exponent across chains.
  std::vector<std::vector<double>> power(2);
  power[1].assign(gamma.size(), 1.);
  for (int r = 0; r < repetitions; ++r) {
    // A Fenwick tree stores the attachment weights D+chi by vertex.
    std::vector<double> tree(end + 3);
    std::vector<int> degree(end + 3, 1), anchored(end + 3, 0);
    auto add = [&](int vertex, double amount) {
      for (int i = vertex; i < (int)tree.size(); i += i & -i) tree[i] += amount;
    };
    add(1, 1 + chi);
    add(2, 1 + chi);
    std::vector<double> amplitude(gamma.size());
    int next = 0;
    for (int n = 1; n <= end; ++n) {
      double draw = R::runif(0, (2 + chi) * n + chi);
      int u = 0;
      for (int bit = 1 << 20; bit > 0; bit >>= 1) {
        int i = u + bit;
        if (i <= n + 1 && tree[i] <= draw) {
          u = i;
          draw -= tree[i];
        }
      }
      ++u;
      int d = degree[u]++;
      if (d + 1 == (int)power.size()) {
        std::vector<double> p(gamma.size());
        for (int k = 0; k < gamma.size(); ++k) p[k] = std::pow(d + 1, gamma[k]);
        power.push_back(p);
      }
      int a = anchored[u]++;
      for (int k = 0; k < gamma.size(); ++k)
        amplitude[k] += (a + 1) * power[d + 1][k] - a * power[d][k];
      add(u, 1);
      add(n + 2, 1 + chi);
      if (n == checkpoints[next]) {
        for (int k = 0; k < gamma.size(); ++k) out(next, r * gamma.size() + k) = amplitude[k];
        ++next;
      }
    }
  }
  return out;
}
')

checkpoints <- unique(as.integer(round(10^seq(0, end_exponent, length.out = 91))))
paths <- list(explosion_paths(checkpoints, repetitions, .2, 2),
              explosion_paths(checkpoints, repetitions, 1, .5))
summary <- lapply(paths, function(x) t(apply(x, 1, quantile, probs = c(.25, .5, .75))))
open_plot("fig_explosion.pdf")
plot(checkpoints, summary[[1]][, 2], type = "n", log = "x",
     ylim = c(0, max(summary[[1]], summary[[2]])),
     xlab = expression("Event number " * n), ylab = expression("Time " * t[n]))
for (i in seq_along(summary)) {
  s <- summary[[i]]
  polygon(c(checkpoints, rev(checkpoints)), c(s[, 1], rev(s[, 3])),
          border = NA, col = adjustcolor(colours[i + 1L], .18))
  lines(checkpoints, s[, 2], col = colours[i + 1L], lwd = 2)
}
legend("topleft", c(expression(gamma == 2 * "," ~~ K == 0.2),
                    expression(gamma == 0.5 * "," ~~ K == 1)),
       col = colours[2:3], lwd = 2, bty = "n", inset = .035)
dev.off()

checkpoints <- as.integer(round(10^seq(end_exponent - 2, end_exponent, length.out = 31)))
gamma <- seq(0, 3, by = .25)
chis <- c(-.5, 0, 1)
growth <- lapply(chis, function(chi) {
  amplitudes <- amplitude_chains(checkpoints, chi, gamma, chains)
  stopifnot(all(abs(amplitudes[, seq(1, ncol(amplitudes), by = length(gamma))] - checkpoints) < 1e-8))
  slope <- matrix(qr.coef(qr(cbind(1, log(checkpoints))), log(amplitudes))[2, ], nrow = length(gamma))
  cbind(rowMeans(slope), 2 * apply(slope, 1, sd) / sqrt(ncol(slope)))
})
open_plot("fig_explosion_rates.pdf")
plot(gamma, gamma, type = "n", ylim = c(.9, 3),
     xlab = expression("Excitation exponent " * gamma), ylab = "Growth exponent")
for (i in seq_along(chis)) {
  chi <- chis[i]
  abline(v = 1 + chi, col = adjustcolor(colours[i], .48), lty = 3)
  lines(gamma, pmax(1, (1 + gamma) / (2 + chi)), col = colours[i], lwd = 1.5)
  s <- growth[[i]]
  segments(gamma, s[, 1] - s[, 2], gamma, s[, 1] + s[, 2], col = colours[i])
  points(gamma, s[, 1], col = colours[i], pch = c(16, 17, 15)[i], cex = .68)
}
legend("topleft", c(expression(chi == -0.5), expression(chi == 0), expression(chi == 1)),
       col = colours, lwd = 1.5, pch = c(16, 17, 15), bty = "n", inset = .035)
dev.off()
cat("Median explosive time at", 10^end_exponent, "events:", tail(summary[[1]][, 2], 1), "\n")
cat("Largest fitted excess growth exponent:",
    max(unlist(Map(function(s, chi) s[, 1] - pmax(1, (1 + gamma) / (2 + chi)), growth, chis))), "\n")
