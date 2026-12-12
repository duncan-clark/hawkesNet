#include "cran_graph.h"
using namespace Rcpp;
using namespace cran;

namespace cran {
void replay(Graph& g, List records, History* history = nullptr, double start = 0) {
    vector<Target> before, after;
    for (int j = 0; j < records.size(); ++j) {
        if (j % 200 == 0) checkUserInterrupt();
        List row = records[j];
        double t = row["time"];
        g.advance(t);
        const int old_n = g.v.size(), old_p = g.pkg.size();
        Event e;
        bool score = history && t >= start;
        if (score) {
            e.time = opening(t);
            e.recent_debut = e.time - g.last_debut <= 3600;
            e.exposure = g.opportunities(t);
            for (int p : g.changed) e.changed.push_back(g.risk(p));
            g.changed.clear();
        }
        map<int, Edits> edits;
        CharacterVector births = row["births"];
        NumericVector published = row["published"];
        Links born;
        for (int i = 0; i < births.size(); ++i) {
            int u = g.birth(as<string>(births[i]), published[i]);
            if (!born.insert(g.v[u].family).second) stop("Two new majors for one package in a bin");
            edits[u] = Edits{};
            e.debuts += g.v[u].family >= old_p;
        }
        Links touched;
        for (string key : {"add", "delete"}) {
            CharacterMatrix edges = row[key];
            bool add = key == "add";
            for (int i = 0; i < edges.nrow(); ++i) {
                int u = g.find(Rcpp::as<string>(edges(i,0))), z = g.find(Rcpp::as<string>(edges(i,1)));
                if (u == z || bool(g.v[u].out.count(z)) == add ||
                    !(add ? edits[u].add : edits[u].drop).insert(z).second)
                    stop("Invalid or duplicate %s at time %.0f", key, t);
                touched.insert(z);
            }
        }
        if (score) {
            for (const auto& [u, obs] : edits) {
                Source r = g.source(u, old_n, old_p, obs);
                for (auto a : e.exposure) {
                    if (r.existing ? a.source != u : g.v[a.source].family != r.family) continue;
                    int hit = -1;
                    if (obs.add.count(a.target) &&
                        (!r.existing || (obs.add.size() == 1 && obs.drop == Links{a.old}))) {
                        for (size_t k = 0; k < r.singles.size(); ++k)
                            if (r.singles[k].v.id == a.target) hit = k;
                    }
                    r.choices.emplace_back(a, hit);
                }
                e.sources.push_back(std::move(r));
            }
            // Changes to the global addition normaliser since the last draw.
            if (history->events.empty()) {
                for (int z = 0; z < old_n; ++z) e.after.push_back(g.target(z));
            } else {
                e.before.swap(before);
                e.after.swap(after);
            }
            for (int z = old_n; z < int(g.v.size()); ++z) e.after.push_back(g.target(z));
        }
        if (score) for (int z : touched) before.push_back(g.target(z));
        g.apply(t, edits, old_n, old_p);
        if (score) {
            for (int z : touched) after.push_back(g.target(z));
            history->events.push_back(std::move(e));
        }
    }
}
} // namespace cran

// [[Rcpp::export]]
SEXP cran_prepare(List data, double start) {
    Graph g(data);
    XPtr<History> h(new History(), true);
    replay(g, data["updates"], h.get(), start);
    return h;
}

// Rebuild the two release denominators only when theta changes.
// [[Rcpp::export]]
NumericVector cran_sources(SEXP ptr, NumericVector par, std::string law) {
    XPtr<History> h(ptr);
    Parameters p(par,law);
    bool refresh = p.theta != h->last_theta;
    struct Weight { double birth, major, edit; };
    vector<Weight> w;
    if (refresh) h->last_theta = NAN;
    h->denominators.resize(h->events.size());
    NumericVector out(h->events.size());
    for (size_t j = 0; j < h->events.size(); ++j) {
        if (j % 500 == 0) checkUserInterrupt();
        auto& e = h->events[j];
        for (auto x : e.changed) {
            if (x.id >= int(w.size())) w.resize(x.id + 1);
            w[x.id] = {x.birth, x.weight(p, x.birth, false), x.weight(p, x.birth, true)};
        }
        auto& [major, edit] = h->denominators[j];
        if (refresh) {
            major = edit = 0;
            for (auto f : w) {
                double fac = 1 / (1 + (e.time - f.birth) / year);
                major += f.major * fac;
                edit += f.edit * fac;
            }
        }
        double log_new = p.b + p.kappa * e.recent_debut;
        double total = std::exp(log_new) + std::exp(p.b) + std::exp(p.ellU);
        double value = e.debuts * log_new - std::lgamma(1 + e.debuts);
        for (auto& u : e.sources) if (!u.debut) {
            auto f = w.at(u.family);
            double rate = u.existing ? std::exp(p.ellU) * f.edit / edit / u.versions :
                std::exp(p.b) * f.major / major;
            u.release = rate / (1 + (e.time - f.birth) / year);
            value += log_odds(u.release);
        }
        out[j] = value - total - log_present(total);
    }
    h->last_theta = p.theta;
    return out;
}

// [[Rcpp::export]]
NumericVector cran_edits(SEXP ptr, NumericVector par, std::string law) {
    XPtr<History> h(ptr);
    Parameters p(par,law);
    NumericVector out(h->events.size());
    long double base = 0;
    size_t n = 0;
    for (size_t j = 0; j < h->events.size(); ++j) {
        if (j % 500 == 0) checkUserInterrupt();
        auto& e = h->events[j];
        for (auto z : e.before) base -= z.weight(p);
        for (auto z : e.after) base += z.weight(p);
        n += e.after.size() - e.before.size();
        for (auto& u : e.sources) {
            Rates rates(u,p,base,n);
            u.log_edit = rates.score(u);
            out[j] += u.log_edit;
        }
    }
    return out;
}

// Add the two adoption routes to the same draw, integrating over the
// first proposal for each source. Return corrections to the two log terms.
// [[Rcpp::export]]
NumericMatrix cran_adoption(SEXP ptr, NumericVector par, std::string law) {
    XPtr<History> h(ptr);
    Parameters p(par,law);
    NumericMatrix out(h->events.size(),2);
    for (size_t j = 0; j < h->events.size(); ++j) {
        auto& e = h->events[j];
        if (e.exposure.empty()) continue;
        double base = std::exp(p.b + p.kappa * e.recent_debut) + std::exp(p.b) + std::exp(p.ellU);
        double extra = 0;
        for (const auto& a : e.exposure) extra += 2 * a.rate(p);
        out(j,0) = -extra + log_present(base) - log_present(base + extra);
        for (auto& u : e.sources) if (!u.choices.empty()) {
            double rate = u.release, joint = std::log(rate) + u.log_edit;
            for (size_t i = 0; i < u.choices.size(); ++i) {
                double r = u.choices[i].first.rate(p);
                rate += r;
                joint = log_sum(joint, std::log(r) + u.forced.at(i));
            }
            out(j,0) += log_odds(rate) - log_odds(u.release);
            out(j,1) += joint - std::log(rate) - u.log_edit;
        }
    }
    return out;
}
