#pragma once
#include "split.hpp"
#include <numeric>
#include <set>
#include <unordered_map>
namespace GanakInt::guarded::generic {
using Clause = std::vector<int>;
using Clauses = std::vector<Clause>;
struct CNF {
    unsigned n = 0;
    Clauses cls;
};
struct System {
    unsigned rows = 0;
    std::map<Hist, unsigned> types;
    mpz_class independent = 1;
};
inline CNF read(std::istream &input) {
    CNF cnf;
    bool header = false;
    unsigned expected = 0;
    std::string line;
    Clause c;
    size_t bytes = 0;
    while (std::getline(input, line)) {
        bytes += line.size() + 1;
        need(bytes <= 8000000, "file size");
        std::istringstream ss(line);
        ss >> std::ws;
        if (ss.eof())
            continue;
        if (ss.peek() == 'c') {
            std::string tag, name, mode, extra;
            ss >> tag >> name >> mode;
            need(tag == "c" && (name.empty() || (name == "t" && mode == "mc" && !(ss >> extra)) ||
                                name == "file" || name == "comment"),
                 "metadata or unsupported comment");
            continue;
        }
        if (ss.peek() == 'p') {
            std::string p, t, extra;
            need(!header && (ss >> p >> t >> cnf.n >> expected) && p == "p" && t == "cnf" && cnf.n >= 1 &&
                     cnf.n <= 8192 && expected >= 1 && expected <= 150000 && !(ss >> extra),
                 "DIMACS header");
            header = true;
            continue;
        }
        need(header, "missing header");
        while (ss >> std::ws && !ss.eof()) {
            int lit;
            need((ss >> lit) && lit >= -int(cnf.n) && lit <= int(cnf.n), "literal error");
            if (lit) {
                c.push_back(lit);
                need(c.size() <= 128, "long clause");
            } else {
                need(!c.empty() && cnf.cls.size() < expected, "empty or extra clause");
                cnf.cls.push_back(std::move(c));
                c.clear();
            }
        }
    }
    need(input.eof() && c.empty() && cnf.cls.size() == expected && header, "incomplete input");
    return cnf;
}
struct Partition {
    std::vector<unsigned> parent;
    explicit Partition(unsigned n) : parent(n + 1) { std::iota(parent.begin(), parent.end(), 0); }
    unsigned root(unsigned x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    }
    void link(unsigned x, unsigned y) { parent[root(x)] = root(y); }
};
struct Guard {
    int active; // local selector slot or -1 for unconditional CNF clauses
    Clause terms;
};
struct Part {
    std::vector<unsigned> local;
    std::vector<unsigned> rows;
    std::vector<Guard> guards;
};
inline U truth(unsigned var, unsigned base) {
    constexpr U pattern[6] = {0xAAAAAAAAAAAAAAAAULL, 0xCCCCCCCCCCCCCCCCULL, 0xF0F0F0F0F0F0F0F0ULL,
                              0xFF00FF00FF00FF00ULL, 0xFFFF0000FFFF0000ULL, 0xFFFFFFFF00000000ULL};
    if (var < 6)
        return pattern[var];
    return -U((base >> var) & 1);
}
// Arbitrary local constraints, with implication guards allowing optional
// private witnesses. Enumerate 64 assignments per word. No assumption of
// pair variables, literal signs, uniform block width or row duplication.
inline Hist enumerate(const Part &p, const Clock &timer, U &cost) {
    unsigned n = p.local.size();
    need(n <= 24, "private width");
    unsigned count = 1u << n;
    U work = U(count) * (1 + p.rows.size());
    for (const auto &g : p.guards)
        work += U(1 + g.terms.size()) * ((count + 63) / 64);
    need(work <= cost, "private work cap");
    cost -= work;
    Hist h;
    std::vector<U> active(p.rows.size());
    for (unsigned base = 0; base < count; base += 64) {
        if (!(base & 16383)) {
            timer.check();
            need(h.size() <= 250000, "support count");
        }
        U valid = count < 64 ? (U(1) << count) - 1 : ~U(0);
        std::fill(active.begin(), active.end(), valid);
        for (const auto &g : p.guards) {
            U sat = 0;
            for (int lit : g.terms) {
                auto word = truth(std::abs(lit) - 1, base);
                sat |= lit < 0 ? ~word : word;
            }
            if (g.active == -1)
                valid &= sat;
            else
                active[g.active] &= sat;
            if (!valid)
                break;
        }
        if (p.rows.empty()) {
            h[0] += std::popcount(valid);
            continue;
        }
        for (; valid; valid &= valid - 1) {
            U bit = valid & -valid;
            Mask s = 0;
            for (unsigned j = 0; j < p.rows.size(); j++)
                if (active[j] & bit)
                    s |= Mask(1) << p.rows[j];
            ++h[s];
        }
    }
    return h;
}
// A bridge clause requires at least one active selector literal. Every
// selector must occur once there, then only with the opposite sign in
// local clauses containing no other selector. The threshold affects
// detection only. All occurrences are checked after choosing bridges.
struct Layout {
    unsigned rows;
    std::map<unsigned, Part> parts;
};
inline Layout extract(const CNF &cnf, unsigned threshold = 2) {
    const int n = cnf.n;
    need(n > 0 && n <= 8192 && !cnf.cls.empty() && cnf.cls.size() <= 150000, "CNF dimensions");
    std::vector<unsigned> counts(2 * n + 1);
    for (auto &c : cnf.cls) {
        need(!c.empty() && c.size() <= 128, "clause size");
        for (int t : c) {
            need(t && t >= -n && t <= n, "bad literal");
            ++counts[n + t];
        }
    }
    std::vector<int> active(n + 1), row(n + 1, -1), slot(n + 1, -1);
    unsigned rows = 0;
    std::vector<bool> bridge;
    Partition part(n);
    for (auto &c : cnf.cls) {
        bool is = std::all_of(c.begin(), c.end(),
                              [&](int t) { return counts[n + t] == 1 && counts[n - t] >= threshold; });
        bridge.push_back(is);
        if (is) {
            for (int t : c) {
                unsigned x = std::abs(t);
                need(row[x] == -1, "ambiguous selector");
                active[x] = t;
                row[x] = int(rows);
            }
            ++rows;
        } else {
            for (int t : c)
                part.link(std::abs(c.front()), std::abs(t));
        }
    }
    need(rows >= 1 && rows <= 256, "coverage row limit");
    std::map<unsigned, Part> groups;
    for (int x = 1; x <= n; x++) {
        auto &g = groups[part.root(x)];
        if (active[x]) {
            need(std::find(g.rows.begin(), g.rows.end(), row[x]) == g.rows.end(),
                 "shared-row selectors within one component");
            slot[x] = g.rows.size();
            g.rows.push_back(row[x]);
        } else {
            slot[x] = g.local.size() + 1;
            g.local.push_back(x);
        }
    }
    for (size_t j = 0; j < cnf.cls.size(); j++)
        if (!bridge[j]) {
            auto &c = cnf.cls[j];
            auto &g = groups.at(part.root(std::abs(c.front())));
            Guard guard{-1, {}};
            for (int t : c) {
                unsigned x = std::abs(t);
                if (!active[x])
                    guard.terms.push_back(t < 0 ? -slot[x] : slot[x]);
                else {
                    need(active[x] == -t && guard.active == -1, "nonlocal selector dependency");
                    guard.active = slot[x];
                }
            }
            g.guards.push_back(std::move(guard));
        }
    return {rows, std::move(groups)};
}
inline System decode(const Layout &layout, const Clock &timer) {
    need(layout.rows <= 128, "coverage row limit");
    System system;
    system.rows = layout.rows;
    U remaining = 250000000;
    for (auto &[_, group] : layout.parts) {
        auto h = enumerate(group, timer, remaining);
        if (group.rows.empty())
            system.independent *= as_mpz(h[0]);
        else if (h.empty())
            system.independent = 0;
        else
            ++system.types[std::move(h)];
    }
    return system;
}
inline System decode(const CNF &cnf, const Clock &timer, unsigned threshold = 2) {
    return decode(extract(cnf, threshold), timer);
}
} // namespace GanakInt::guarded::generic
