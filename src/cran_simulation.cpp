#include "cran_graph.h"
#include <numeric>
#include "cran_clock.h"

using namespace Rcpp;
namespace cran {
void replay(Graph&, List, History*, double);

// The total count conditioned to be positive, followed by independent
// proposal labels, gives the required Poisson law even for small rates.
int proposals(double rate, bool nonempty) {
    if (!std::isfinite(rate) || rate < 0 || rate > 1e6)
        stop("Proposal mean is outside the simulation range");
    if (!nonempty) return int(R::rpois(rate));
    if (!rate) stop("A required edit has no eligible proposal");
    double tail = R::runif(0,1) * -std::expm1(-rate);
    return std::max(1, int(R::qpois(tail, rate, false, false)));
}
int draw(const vector<double>& cumulative) {
    double x = R::runif(0,cumulative.back());
    auto it = std::upper_bound(cumulative.begin(), cumulative.end(), x);
    if (it == cumulative.end()) stop("Invalid proposal weights");
    return it - cumulative.begin();
}
CharacterMatrix labels(const Graph& g, const vector<pair<int,int>>& edges) {
    CharacterMatrix ans(edges.size(),2);
    for (size_t i = 0; i < edges.size(); ++i) {
        ans(i,0) = g.v[edges[i].first].label;
        ans(i,1) = g.v[edges[i].second].label;
    }
    return ans;
}

List simulate_update(Graph& g, double t, const Parameters& par, double& amplitude, const Clock& clock) {
    g.advance(t, false);
    const int old_n = g.v.size(), old_p = g.pkg.size();
    double slot = opening(t);
    vector<double> major, edit, routes;
    double m = 0, e = 0, total = 0;
    for (int p = 0; p < old_p; ++p) {
        Risk f = g.risk(p);
        major.push_back(m += f.weight(par,slot,false));
        edit.push_back(e += f.weight(par,slot,true));
    }
    auto choices = g.opportunities(t);
    routes.push_back(total += std::exp(par.b + par.kappa * (slot - g.last_debut <= 3600)));
    routes.push_back(total += std::exp(par.b));
    routes.push_back(total += std::exp(par.ellU));
    for (const auto& a : choices) routes.push_back(total += 2 * a.rate(par));
    // emplace retains the first proposal for each selected source.
    int newborn = 0;
    map<int,int> majors, existing;
    for (int k = proposals(total,true); k > 0; --k) {
        int route = draw(routes);
        if (!route) ++newborn;
        else if (route == 1) majors.emplace(draw(major), -1);
        else if (route == 2) {
            const auto& versions = g.pkg[draw(edit)].versions;
            auto it = std::next(versions.begin(), int(R::runif(0, versions.size())));
            existing.emplace(it->second, -1);
        } else {
            const auto& a = choices[route-3];
            if (R::runif(0,1) < .5) majors.emplace(g.v[a.source].family, route-3);
            else existing.emplace(a.source, route-3);
        }
    }
    amplitude = clock.amplitude(existing.size(),newborn,majors.size());
    int next = old_p;
    for (int k = 0; k < newborn; ++k) {
        string name;
        do { name = "newpkg" + std::to_string(++next); } while (g.families.count(name));
        existing.emplace(g.birth(name + "@0",t), -1);
    }
    for (auto [p, route] : majors) {
        auto& f = g.pkg[p];
        string name = f.name + "@" + std::to_string(f.versions.rbegin()->first + 1);
        existing.emplace(g.birth(name,t), route);
    }
    double base = 0;
    for (int i = 0; i < int(g.v.size()); ++i) base += g.target(i).weight(par);
    map<int,Edits> changes;
    for (auto [u, route] : existing) {
        auto& obs = changes[u];
        if (route >= 0) {
            const auto& a = choices[route];
            obs.add.insert(a.target);
            if (u < old_n) {
                obs.drop.insert(a.old);
                continue;
            }
        }
        Source r = g.source(u,old_n,old_p,{},true);
        Rates rates(r,par,base,g.v.size());
        vector<double> weights = rates.single;
        weights.insert(weights.end(),rates.paired.begin(),rates.paired.end());
        std::partial_sum(weights.begin(),weights.end(),weights.begin());
        for (int k = proposals(rates.total, r.existing); k > 0; --k) {
            size_t j = draw(weights);
            if (j < r.singles.size()) {
                auto s = r.singles[j];
                (s.present ? obs.drop : obs.add).insert(s.v.id);
            } else {
                auto a = r.pairs[j-r.singles.size()];
                obs.drop.insert(r.singles[a.from].v.id);
                obs.add.insert(r.singles[a.to].v.id);
            }
        }
    }
    g.apply(t,changes,old_n,old_p);
    vector<string> born;
    for (int u = old_n; u < int(g.v.size()); ++u) born.push_back(g.v[u].label);
    vector<pair<int,int>> add, drop;
    for (const auto& [u,obs] : changes) {
        for (int z : obs.add) add.emplace_back(u,z);
        for (int z : obs.drop) drop.emplace_back(u,z);
    }
    return List::create(_["time"]=t, _["births"]=born, _["add"]=labels(g,add), _["delete"]=labels(g,drop));
}
} // namespace cran

// [[Rcpp::export]]
SEXP cran_origin(List data, double origin) {
    XPtr<cran::Graph> graph(new cran::Graph(data), true);
    cran::replay(*graph, data["updates"], nullptr, 0);
    graph->advance(origin-1);
    return graph;
}

// [[Rcpp::export]]
List cran_forward(SEXP initial, NumericVector par, std::string law, NumericVector times, double origin,
                  NumericVector calendar, NumericVector timing, NumericVector profile, NumericMatrix past) {
    // Each path starts from a private copy. Observed personnel stay fixed.
    XPtr<cran::Graph> state(initial);
    cran::Graph graph(*state);
    cran::Parameters p(par,law);
    cran::Clock clock(timing,profile);
    double memory = 0, amplitude = 0;
    for (int i = 0; i < past.nrow(); ++i) {
        double lag = origin - cran::opening(past(i,0)) - 600;
        memory += std::pow(clock.decay, lag / 600) * clock.amplitude(past(i,1),past(i,2),past(i,3));
    }
    List result;
    for (double t : times) {
        checkUserInterrupt();
        result.push_back(cran::simulate_update(graph,t,p,amplitude,clock));
    }
    for (int i = 0; i < calendar.size(); ++i) {
        if (i % 100 == 0) checkUserInterrupt();
        double threshold = R::rexp(1);
        if (threshold < clock.hazard(calendar[i],memory,600)) {
            int sec = 0;
            while (sec < 599 && clock.hazard(calendar[i],memory,sec+1) <= threshold) ++sec;
            double t = origin + 600. * i + sec;
            result.push_back(cran::simulate_update(graph,t,p,amplitude,clock));
        } else amplitude = 0;
        memory = memory * clock.decay + amplitude;
    }
    return result;
}
