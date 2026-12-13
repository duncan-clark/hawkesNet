#pragma once
#include "cran_model.h"
#include <climits>

namespace cran {
using Links = set<int>;
struct Vertex {
    string label;
    int family, major;
    double born;
    Links out, in;
};
struct Package {
    string name;
    map<int,int> versions;
    map<int,int> upstream;
    Links downstream;
    double latest = -INFINITY;
    int hours = 0, weekly = 0, last = INT_MIN;
};
struct Edits {
    Links add, drop;
};
struct Graph {
    vector<Vertex> v;
    vector<Package> pkg;
    map<string,int> ids, families;
    map<string,Links> staff;
    map<int,set<string>> employers;
    Links changed, recent;
    std::deque<pair<int,int>> pending, active;
    double last_debut = -INFINITY, sum_size = 0;
    int staff_row = 0;
    Rcpp::DataFrame people;
    Rcpp::NumericVector bins;
    Rcpp::CharacterVector names;
    Rcpp::List persons;

    explicit Graph(Rcpp::List data) : people(data["people"]), bins(people["bin"]),
        names(people["package"]), persons(people["people"]) {
        Rcpp::NumericVector births = data["births"];
        Rcpp::CharacterVector labels = births.names();
        for (int i = 0; i < births.size(); ++i) birth(Rcpp::as<string>(labels[i]), births[i]);
        // The starting graph can already contain a recent major or debut.
        for (const auto& f : pkg) {
            double first = INFINITY;
            for (auto [major, i] : f.versions) first = std::min(first, v[i].born);
            last_debut = std::max(last_debut, first);
            int high = f.versions.rbegin()->second;
            if (v[high].born > first) recent.insert(high);
        }
        Rcpp::CharacterMatrix edges = data["edges"];
        for (int i = 0; i < edges.nrow(); ++i)
            edge(find(Rcpp::as<string>(edges(i,0))), find(Rcpp::as<string>(edges(i,1))), true);
    }

    int find(const string& name) const {
        auto it = ids.find(name);
        if (it == ids.end()) stop("Unknown version '%s'", name);
        return it->second;
    }
    int birth(const string& name, double time) {
        auto at = name.rfind('@');
        if (at == string::npos) stop("Expected package@major");
        string family = name.substr(0, at);
        int major = std::stoi(name.substr(at + 1));
        int id = v.size(), p = families.emplace(family, pkg.size()).first->second;
        if (p == int(pkg.size())) {
            pkg.emplace_back();
            pkg[p].name = family;
        }
        auto& f = pkg[p];
        if (!f.versions.emplace(major, id).second) stop("Reused version '%s'", name);
        f.latest = std::max(f.latest, time);
        ids[name] = id;
        v.push_back({name, p, major, opening(time), {}, {}});
        changed.insert(p);
        return id;
    }
    void edge(int u, int z, bool adding) {
        if (u == z || bool(v[u].out.count(z)) == adding)
            stop("Invalid edge change from '%s' to '%s'", v[u].label, v[z].label);
        sum_size -= std::log1p(v[u].out.size());
        if (adding) {
            v[u].out.insert(z);
            v[z].in.insert(u);
        } else {
            v[u].out.erase(z);
            v[z].in.erase(u);
        }
        sum_size += std::log1p(v[u].out.size());
        int p = v[u].family, q = v[z].family;
        if (p == q) return;
        auto& f = pkg[p];
        if (adding && ++f.upstream[q] == 1) {
            pkg[q].downstream.insert(p);
            f.weekly += pkg[q].hours;
        } else if (!adding && --f.upstream[q] == 0) {
            f.upstream.erase(q);
            pkg[q].downstream.erase(p);
            f.weekly -= pkg[q].hours;
        }
        changed.insert(p);
        changed.insert(q);
    }
    void activity(int q, int by) {
        pkg[q].hours += by;
        for (int p : pkg[q].downstream) {
            pkg[p].weekly += by;
            changed.insert(p);
        }
    }
    void advance(double time, bool update_staff = true) {
        int hour = std::floor(time / 3600);
        while (!pending.empty() && pending.front().first < hour) {
            activity(pending.front().second, 1);
            active.push_back(pending.front());
            pending.pop_front();
        }
        while (!active.empty() && active.front().first < hour - 168) {
            activity(active.front().second, -1);
            active.pop_front();
        }
        while (update_staff && staff_row < bins.size() && bins[staff_row] * 600 <= time) {
            string name = Rcpp::as<string>(names[staff_row]);
            auto& group = staff[name];
            for (int k : group) employers[k].erase(name);
            group.clear();
            Rcpp::IntegerVector current = persons[staff_row++];
            for (int k : current) {
                employers[k].insert(name);
                group.insert(k);
            }
        }
    }
    bool shared(int p, int q) const {
        auto a = staff.find(pkg[p].name), b = staff.find(pkg[q].name);
        if (a == staff.end() || b == staff.end()) return false;
        for (int k : a->second) if (b->second.count(k)) return true;
        return false;
    }
    Risk risk(int p) const {
        const auto& f = pkg[p];
        return {p, f.latest, std::log1p(f.downstream.size()), std::log1p(f.upstream.size()), double(f.weekly)};
    }
    Target target(int i) const {
        return {i, double(v[i].in.size()), (v[i].born - 1577836800.) / year};
    }
    // Keep the highest eligible (source, old target) per downstream package.
    vector<Exposure> opportunities(double time) {
        vector<Exposure> ans;
        for (auto it = recent.begin(); it != recent.end();) {
            int z = *it, q = v[z].family;
            double lag = (time - v[z].born - 600) / day;
            if (lag >= 14 || pkg[q].versions.rbegin()->second != z) {
                it = recent.erase(it);
                continue;
            }
            ++it;
            map<int, pair<int,int>> eligible;
            for (auto [major, old] : pkg[q].versions) {
                if (old == z) continue;
                for (int u : v[old].in) {
                    int p = v[u].family;
                    if (p == q) continue;
                    auto j = eligible.find(p);
                    if (j == eligible.end() || v[u].major >= v[j->second.first].major)
                        eligible[p] = {u, old};
                }
            }
            for (int u : v[z].in) eligible.erase(v[u].family);
            for (auto [p, choice] : eligible)
                ans.push_back({choice.first, choice.second, z, lag, double(eligible.size()), shared(p,q)});
        }
        return ans;
    }
    // All births have been made, but no dependencies have yet changed.
    Source source(int u, int old_n, int old_p, const Edits& edits, bool all = false) {
        int p = v[u].family;
        auto& f = pkg[p];
        Source r;
        r.id = u;
        r.family = p;
        r.existing = u < old_n;
        r.debut = p >= old_p;
        r.versions = 0;
        for (auto [major, i] : f.versions) r.versions += i < old_n;
        r.degree = v[u].out.size();
        int pred = -1;
        auto prev = f.versions.find(v[u].major);
        while (prev != f.versions.begin()) {
            --prev;
            if (prev->second < old_n) { pred = prev->second; break; }
        }
        r.size = r.existing ? 0 : r.debut ? sum_size / old_n :
            (pred < 0 ? 0 : std::log1p(v[pred].out.size()));

        Links candidates = v[u].out, higher, copy;
        candidates.insert(u);
        candidates.insert(edits.add.begin(), edits.add.end());
        if (!r.degree && pred >= 0) {
            copy = v[pred].out;
            candidates.insert(copy.begin(), copy.end());
        }
        for (int old : v[u].out) {
            for (auto [major, z] : pkg[v[old].family].versions)
                if (major > v[old].major && z != u && !v[u].out.count(z)) higher.insert(z);
        }
        candidates.insert(higher.begin(), higher.end());
        // Simulation visits every target. Look up the packages sharing
        // personnel once per source, including any new majors of those packages.
        vector<unsigned char> shares(all ? pkg.size() : 0);
        for (int k : staff[f.name]) for (const string& name : employers[k]) {
            auto it = families.find(name);
            if (it == families.end()) continue;
            if (all) shares[it->second] = 1;
            else for (auto [major,z] : pkg[it->second].versions) candidates.insert(z);
        }
        map<int,int> index;
        auto add_candidate = [&](int z) {
            bool present = v[u].out.count(z);
            if (present || higher.count(z)) index[z] = r.singles.size();
            r.singles.push_back({target(z), present, bool((present ? edits.drop : edits.add).count(z)),
                                 all ? bool(shares[v[z].family]) : shared(p, v[z].family),
                                 bool(copy.count(z)), bool(higher.count(z))});
        };
        r.singles.reserve(all ? v.size() : candidates.size());
        if (all) {
            for (int z = 0; z < int(v.size()); ++z) add_candidate(z);
        } else {
            for (int z : candidates) add_candidate(z);
        }
        for (int old : v[u].out) for (int z : higher) {
            if (v[old].family == v[z].family && v[old].major < v[z].major)
                r.pairs.push_back({index.at(old), index.at(z), v[old].family});
        }
        return r;
    }
    void apply(double t, const map<int,Edits>& updates, int old_n, int old_p) {
        int hour = std::floor(t / 3600);
        for (const auto& [u,e] : updates) {
            int p = v[u].family;
            if (p >= old_p) last_debut = opening(t);
            else if (u >= old_n) recent.insert(u);
            if ((!e.add.empty() || !e.drop.empty()) && pkg[p].last != hour) {
                pending.emplace_back(hour, p);
                pkg[p].last = hour;
            }
            for (int z : e.drop) edge(u,z,false);
            for (int z : e.add) edge(u,z,true);
        }
    }
};
} // namespace cran
