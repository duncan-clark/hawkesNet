#include <Rcpp.h>
#include <cmath>
#include <vector>

using namespace Rcpp;

// [[Rcpp::export]]
DataFrame simulate_bundles(double horizon, double excitation, double size_effect) {
  std::vector<int> degree{1, 1}, choices{0, 0, 1, 1};
  std::vector<double> times;
  std::vector<int> sizes, before;
  double time = 0, memory = 0;
  while (time < horizon) {
    const double bound = 1 + excitation * memory;
    const double wait = R::rexp(1 / bound);
    time += wait;
    if (time >= horizon) break;
    memory *= std::exp(-2 * wait);
    if (R::runif(0, bound) > 1 + excitation * memory) continue;

    // An index appears in choices once for each unit of degree, plus one.
    const int anchor = choices[static_cast<int>(R::runif(0, choices.size()))];
    const int count = 1 + R::rpois(std::log1p(degree[anchor]));
    times.push_back(time);
    sizes.push_back(count);
    before.push_back(degree[anchor]);
    degree[anchor] += count;
    for (int edit = 0; edit < count; ++edit) {
      const int child = degree.size();
      degree.push_back(1);
      choices.push_back(child);
      choices.push_back(child);
      choices.push_back(anchor);
    }
    memory += std::pow(count, size_effect);
  }
  return DataFrame::create(_["time"] = times, _["size"] = sizes, _["degree_before"] = before);
}

// [[Rcpp::export]]
List bundle_likelihood(const NumericVector& parameters, const NumericVector& time,
                       const NumericVector& log_degree, const NumericVector& log_size,
                       const NumericVector& multiplicity, double horizon,
                       int kernels, bool size_effect) {
  const int degree_index = 2 * kernels + 1;
  const int size_index = degree_index + 1;
  const double mu = std::exp(parameters[0]);
  NumericVector score(parameters.size());
  score[0] = -mu * horizon;
  double loglik = score[0];
  double previous = 0, amplitude_sum = 0;
  std::vector<double> memory(kernels), decay_score(kernels), degree_score(kernels),
      size_score(kernels), excitation(kernels), beta(kernels);
  for (int k = 0; k < kernels; ++k) {
    excitation[k] = std::exp(parameters[1 + k]);
    beta[k] = std::exp(parameters[1 + kernels + k]);
  }

  // All entries at a tied time see the same predictable intensity.
  for (R_xlen_t first = 0; first < time.size();) {
    const double current = time[first];
    const double gap = current - previous;
    double rate = mu;
    for (int k = 0; k < kernels; ++k) {
      const double decay = std::exp(-beta[k] * gap);
      decay_score[k] = decay * (decay_score[k] - beta[k] * gap * memory[k]);
      memory[k] *= decay;
      degree_score[k] *= decay;
      size_score[k] *= decay;
      rate += excitation[k] * memory[k];
    }
    R_xlen_t end = first + 1;
    while (end < time.size() && time[end] == current) ++end;
    double count = 0;
    for (R_xlen_t i = first; i < end; ++i) count += multiplicity[i];
    loglik += count * std::log(rate);
    score[0] += count * mu / rate;
    for (int k = 0; k < kernels; ++k) {
      const double scale = count * excitation[k] / rate;
      score[1 + k] += scale * memory[k];
      score[1 + kernels + k] += scale * decay_score[k];
      score[degree_index] += scale * degree_score[k];
      if (size_effect) score[size_index] += scale * size_score[k];
    }

    for (R_xlen_t i = first; i < end; ++i) {
      const double amplitude = multiplicity[i] * std::exp(
          parameters[degree_index] * log_degree[i] +
          (size_effect ? parameters[size_index] * log_size[i] : 0));
      amplitude_sum += amplitude;
      const double remaining = horizon - current;
      for (int k = 0; k < kernels; ++k) {
        const double integral = -std::expm1(-beta[k] * remaining) / beta[k];
        const double mass = excitation[k] * amplitude * integral;
        loglik -= mass;
        score[1 + k] -= mass;
        score[1 + kernels + k] -= excitation[k] * amplitude *
            (remaining * std::exp(-beta[k] * remaining) - integral);
        score[degree_index] -= mass * log_degree[i];
        if (size_effect) score[size_index] -= mass * log_size[i];
        memory[k] += amplitude;
        degree_score[k] += amplitude * log_degree[i];
        size_score[k] += amplitude * log_size[i];
      }
    }
    previous = current;
    first = end;
  }
  double branching = 0;
  for (int k = 0; k < kernels; ++k) branching += excitation[k] / beta[k];
  return List::create(_["loglik"] = loglik, _["gradient"] = score,
                      _["branching"] = branching * amplitude_sum / sum(multiplicity));
}
