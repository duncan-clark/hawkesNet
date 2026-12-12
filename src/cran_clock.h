#pragma once
#include "cran_model.h"

namespace cran {
// Integrated baseline and exponential excitation over the first k seconds.
// There is no further risk in a bin once the first publication occurs.
struct Clock {
    double mu, breaks, reopening, alpha, delta, debut, major, decay;
    double baseline[601] = {}, excitation[601] = {};
    Clock(Rcpp::NumericVector par, Rcpp::NumericVector profile) {
        if (par.size() != 8 || profile.size() != 600) stop("Invalid clock dimensions");
        mu = std::exp(par[0]);
        breaks = std::exp(par[1]);
        reopening = std::exp(par[2]);
        alpha = std::exp(par[3]);
        double rate = 1 / (day * std::exp(par[4]));
        delta = par[5];
        debut = std::exp(par[6]);
        major = std::exp(par[7]);
        decay = std::exp(-600 * rate);
        for (int k = 0; k < 600; ++k) {
            baseline[k+1] = baseline[k] + mu * profile[k] / day;
            excitation[k+1] = excitation[k] + alpha * profile[k] *
                std::exp(-k * rate) * -std::expm1(-rate);
        }
    }
    double amplitude(double edits, double births, double majors) const {
        return std::pow(edits + births + majors, delta - 1) * (edits + debut * births + major * majors);
    }
    double hazard(double b, double memory, int k) const {
        return b * baseline[k] + memory * excitation[k];
    }
};
} // namespace cran
