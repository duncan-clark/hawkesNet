#include "cran_clock.h"
using namespace Rcpp;

// [[Rcpp::export]]
double cran_clock_loglik(NumericMatrix events, NumericVector calendar, IntegerVector phase,
                         NumericVector profile, NumericVector par, double from, double to) {
    cran::Clock clock(par,profile);
    if (events.ncol()!=4 || calendar.size()!=phase.size() || calendar.size()!=(to-from)/600)
        stop("Inconsistent time series");
    double value = 0, memory = 0;
    int j = 0;
    for (; j < events.nrow() && events(j,0) < from; ++j) {
        double lag = from - cran::opening(events(j,0)) - 600;
        memory += std::pow(clock.decay, lag / 600) *
            clock.amplitude(events(j,1), events(j,2), events(j,3));
    }
    for (int i = 0; i < calendar.size(); ++i) {
        double t = from + 600. * i;
        double base = calendar[i] * (phase[i]==2 ? clock.breaks : phase[i]==3 ? clock.reopening : 1);
        bool hit = j < events.nrow() && events(j,0) < t + 600;
        int k = hit ? int(events(j,0)-t) : 600;
        if (k < 0 || k > 600) stop("Invalid event order");
        double previous = clock.hazard(base, memory, k);
        value -= previous;
        if (hit) value += cran::log_present(clock.hazard(base, memory, k+1) - previous);
        memory *= clock.decay;
        if (hit) {
            memory += clock.amplitude(events(j,1), events(j,2), events(j,3));
            ++j;
        }
    }
    return value;
}
