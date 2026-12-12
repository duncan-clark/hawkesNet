#pragma once
#include <Rcpp.h>
#include <map>
#include <set>
#include <deque>
#include <memory>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace cran {
using std::string;
using std::vector;
using std::map;
using std::set;
using std::pair;
using Rcpp::stop;

constexpr double day = 86400, year = 365.25 * day;
inline double opening(double t) { return std::floor(t / 600) * 600; }
inline double log_present(double rate) { return std::log(-std::expm1(-rate)); }
inline double log_odds(double rate) { return rate + log_present(rate); }
inline double log_sum(double x, double y) {
    if (x < y) std::swap(x, y);
    return std::isinf(x) ? x : x + std::log1p(std::exp(y - x));
}

struct Parameters {
    bool paired, pa;
    double b, ellU, kappa, theta, beta, ellE, psi, eta, copy, xiA, xiD, xiP, higher, interaction, s, h;
    Parameters(Rcpp::NumericVector p, string law) : paired(law == "CS-pair"), pa(law == "PA"),
        b(p["b"]), ellU(p["ell_U"]), kappa(p["kappa"]), theta(p["theta"]),
        beta(p["beta"]), ellE(p["ell_E"]), psi(p["psi"]), eta(p["eta_A"]), copy(p["zeta"]),
        xiA(pa ? 0. : p["xi_A"]), xiD(pa ? 0. : p["xi_D"]), xiP(p["xi_P"]),
        higher(paired ? 0. : p["zeta_M"]), interaction(law == "CS-1" ? double(p["xi_HM"]) : 0.),
        s(p["s"]), h(p["h"]) {}
};

// x, y are log(1 + number of dependent and dependency packages).
struct Risk {
    int id;
    double birth, x, y, weekly;
    double weight(const Parameters& p, double t, bool existing) const {
        double lp = p.theta * x + (existing ? y + std::log1p(weekly) : p.theta * y);
        return std::exp(lp) / (1 + (t - birth) / year);
    }
};

struct Exposure {
    int source, old, target;
    double lag, count;
    bool shared;
    double rate(const Parameters& p) const {
        return p.s / 2 * std::exp2(-lag / p.h) * (shared ? std::exp(p.xiP) : 1) / std::sqrt(count);
    }
};

struct Target {
    int id;
    double degree, born;
    // The common age factor at the event cancels in the normalisation.
    double weight(const Parameters& p) const {
        return std::exp((1 + p.psi) * std::log1p(degree) + p.eta * born);
    }
};
struct Single {
    Target v;
    bool present, selected, shared, copy, higher;
};
struct Migration {
    int from, to, family;  // indices into the source's single-edit candidates
};
struct Source {
    int id, family, versions;
    bool existing, debut;
    double size, degree;
    vector<Single> singles;
    vector<Migration> pairs;
    // For each adoption proposal compatible with selection, identify its
    // prescribed addition. -1 means the observed edits rule it out.
    vector<pair<Exposure,int>> choices;
    double release = 0, log_edit = 0;
    vector<double> forced;
};
struct Event {
    double time;
    bool recent_debut;
    int debuts = 0;
    vector<Risk> changed;
    vector<Target> before, after;
    vector<Exposure> exposure;
    vector<Source> sources;
};
struct History {
    vector<Event> events;
    double last_theta = NAN;
    vector<pair<double,double>> denominators;
};

// Generate Poisson rates once for both the likelihood and forward draws.
// For scoring, base includes every vertex, and only exceptions to the
// common addition weight need to be visited. For simulation list them all.
struct Rates {
    vector<double> single, paired;
    double total = 0;
    Rates(const Source& u, const Parameters& p, double base, size_t vertices) {
        double add = base, del = 0, pair_sum = 0;
        for (const auto& e : u.singles) {
            if (e.present) {
                const double w = std::exp(-p.psi * std::log(e.v.degree + p.pa) + p.xiD * e.shared);
                del += w;
                single.push_back(w);
                add -= e.v.weight(p);
            } else if (e.v.id == u.id) {
                add -= e.v.weight(p);
                single.push_back(0);
            } else {
                const double w = e.v.weight(p);
                const double adjusted = w * std::exp(p.copy * e.copy + p.xiA * e.shared +
                    e.higher * (p.higher + p.interaction * e.shared));
                single.push_back(adjusted);
                add += adjusted - w;
            }
        }
        const double tau = std::exp(p.ellE);
        const double a = u.degree + 1 < vertices && add > 0 ? std::exp(p.beta * u.size) : 0;
        const double d = del > 0 ? tau * (1 + u.degree) / 2 : 0;
        total = a + d;
        for (size_t i = 0; i < single.size(); ++i) {
            single[i] *= u.singles[i].present ? d / del : (a ? a / add : 0);
        }
        if (!p.paired) return;
        for (const auto& m : u.pairs) {
            double w = std::exp(p.eta * u.singles[m.to].v.born);
            paired.push_back(w);
            pair_sum += w;
        }
        for (size_t j = 0; j < paired.size(); ++j) {
            paired[j] *= tau / pair_sum * std::exp(p.xiP * u.singles[u.pairs[j].to].shared);
            total += paired[j];
        }
    }

    // Sum over compatible paired proposals. Endpoints covered by a pair
    // can also be selected as singletons. Keep overlapping pairs exact.
    double score(Source& u) const {
        map<int,vector<int>> by_package;
        for (size_t j = 0; j < paired.size(); ++j) {
            auto m = u.pairs[j];
            if (u.singles[m.from].selected && u.singles[m.to].selected) by_package[m.family].push_back(j);
        }
        double value = -total;
        vector<int> covered(single.size());
        for (size_t i = 0; i < single.size(); ++i)
            if (u.singles[i].selected) value += log_odds(single[i]);
        if (u.existing) value -= log_present(total);
        for (const auto& group : by_package) {
            const auto& compatible = group.second;
            if (compatible.size() > 22) stop("Too many overlapping migration pairs for one target package");
            auto sum = [&](auto&& recur, size_t k) -> double {
                if (k == compatible.size()) return 0;
                int j = compatible[k];
                auto m = u.pairs[j];
                double absent = recur(recur, k + 1), extra = log_odds(paired[j]);
                for (int i : {m.from, m.to}) if (!covered[i]++) extra -= log_present(single[i]);
                double used = extra + recur(recur, k + 1);
                --covered[m.from];
                --covered[m.to];
                return log_sum(absent, used);
            };
            value += sum(sum, 0);
        }
        u.forced.clear();
        for (const auto& choice : u.choices) {
            int i = choice.second;
            u.forced.push_back(i < 0 ? -INFINITY : (u.existing ? 0 : value - log_present(single[i])));
        }
        return value;
    }
};
} // namespace cran
