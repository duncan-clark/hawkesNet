#include <Rcpp.h>
#include <cmath>

using Rcpp::NumericVector;

// Times and the exponential mean delay are measured in days. Baseline
// intensities are constant within each UTC hour.
// [[Rcpp::export]]
double edit_timing_ll(const NumericVector& times, const NumericVector& counts,
                      const NumericVector& baseline, const NumericVector& parameters,
                      double start, double end) {
  const double mass = std::exp(parameters[3]), tau = std::exp(parameters[4]);
  double memory = 0, last = 0, loglik = 0;
  for (int h = std::llround(start * 24); h < std::llround(end * 24); ++h)
    loglik -= baseline[h] / 24;

  for (int i = 0; i < times.size() && times[i] < end; ++i) {
    const double time = times[i], count = counts[i];
    memory *= std::exp(-(time - last) / tau);
    if (time >= start) {
      const int hour = std::floor(time * 24 + 1e-8);
      // All tied edits use the same intensity before this recorded second.
      loglik += count * std::log(baseline[hour] + mass * memory / tau);
    }
    const double left = std::max(start, time);
    loglik -= count * mass * std::exp(-(left - time) / tau) *
        (-std::expm1(-(end - left) / tau));
    memory += count;
    last = time;
  }
  return loglik;
}

// [[Rcpp::export]]
NumericVector hour_probs(const NumericVector& times, const NumericVector& counts,
                         const NumericVector& baseline, const NumericVector& parameters,
                         bool grouped) {
  const double mass = std::exp(parameters[3]), tau = std::exp(parameters[4]);
  const double excitation_integral = -std::expm1(-1 / (24 * tau));
  NumericVector result(baseline.size());
  int i = 0;
  double last = 0, memory = 0;
  for (int h = 0; h < result.size(); ++h) {
    const double now = h / 24.;
    while (i < times.size() && times[i] < now - 1e-10) {
      // A previous hourly bundle becomes available at its right endpoint.
      const double recorded = grouped ? (std::llround(times[i] * 24) + 1) / 24. : times[i];
      memory = memory * std::exp(-(recorded - last) / tau) + counts[i];
      last = recorded;
      ++i;
    }
    memory *= std::exp(-(now - last) / tau);
    last = now;
    result[h] = -std::expm1(-(baseline[h] / 24 + mass * memory * excitation_integral));
  }
  return result;
}
