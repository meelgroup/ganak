// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"

#include <bit>
#include <map>
#include <array>
#include <unordered_map>

namespace GanakInt::finite_domain::activated {

// A signed variable is an option. Binary clauses must encode disjoint
// at-most-one groups. Every other row either demands a disjunction of
// options, or requires that disjunction only when one option is taken.
// An assignment can leave a group idle. Each group is processed once,
// after every group which can satisfy one of its guards.
using Mask = uint64_t;
struct Option {
    Mask hits = 0;
    Mask needs = 0;
};

struct Group {
    std::vector<unsigned> members, next;
    unsigned parents = 0;
    Mask finish = 0; // no more occurrences, as either a hit or a guard
};

class Transfer {
    circuit::Budget &work;
    std::vector<Group> groups;
    std::vector<Option> options;
    std::vector<unsigned> group, order;
    Mask required = 0, guards = 0;

    bool partition(unsigned n, const circuit::Clauses &rows, std::vector<int> &positive,
                   std::string &detail) {
        std::vector<std::vector<unsigned>> adjacent(n + 1);
        bool any_pairs = false;
        for (const auto &row : rows) {
            if (row.size() < 2) {
                detail = "unit or empty row";
                return false;
            }
            if (row.size() != 2) continue;
            unsigned a = circuit::var_of(row[0]), b = circuit::var_of(row[1]);
            if (a == b) {
                detail = "repeated binary variable";
                return false;
            }
            for (int l : row) {
                int &p = positive[circuit::var_of(l)];
                if (p && p != -l) {
                    detail = "inconsistent binary orientation";
                    return false;
                }
                p = -l;
            }
            any_pairs = true;
            adjacent[a].push_back(b);
            adjacent[b].push_back(a);
        }
        // Reject duplicate edges. With a simple graph, checking all
        // neighbor lists proves the complete clique, not just its size.
        if (!any_pairs) {
            detail = "no binary rows";
            return false;
        }
        detail = "binary rows not a clique";
        group.assign(n + 1, n);
        std::vector<unsigned> seen(n + 1);
        for (unsigned v = 1; v <= n; ++v) {
            if (group[v] != n) continue;
            auto id = unsigned(groups.size());
            auto &members = groups.emplace_back().members;
            members.push_back(v);
            members.insert(members.end(), adjacent[v].begin(), adjacent[v].end());
            for (unsigned u : members) {
                if (group[u] != n || adjacent[u].size() + 1 != members.size()) return false;
                group[u] = id;
            }
            work.charge(members.size() * members.size());
            for (unsigned u : members)
                for (unsigned x : adjacent[u]) {
                    if (group[x] != id || seen[x] == u) return false;
                    seen[x] = u;
                }
        }
        return true;
    }

    struct Pending {
        std::vector<std::pair<unsigned, int>> uses;
        unsigned signs[2]{};
        bool queued = false;
    };

    // When every occurrence is a support, a singleton used at most once
    // per row may be flipped and put last. This keeps the guarded route
    // independent of whether the singleton or a clique was numbered first.
    void choose_guard(const std::vector<Pending> &pending, std::vector<int> &positive) const {
        unsigned candidate = 0;
        for (unsigned id = 0; id < groups.size(); ++id) {
            const auto &uses = pending[id].uses;
            bool unique = true;
            unsigned previous = UINT32_MAX;
            for (auto [i, l] : uses) {
                if (positive[circuit::var_of(l)] == -l) return;
                if (i == previous) unique = false;
                previous = i;
            }
            if (unique && !uses.empty() && groups[id].members.size() == 1)
                candidate = groups[id].members.front();
        }
        if (candidate) positive[candidate] *= -1;
    }

    // In a valid ordering a trigger is the last literal of its row.
    // Peel source groups: every occurrence in a still multi-literal row
    // must be a support. For a singleton this determines the option sign.
    // A row with one literal left permits either sign, since all its other
    // members are earlier. Decode and schedule still check the final graph.
    bool orient(const circuit::Clauses &rows, std::vector<int> &positive, std::string &detail) {
        if (std::find(positive.begin() + 1, positive.end(), 0) == positive.end()) return true;
        work.charge(groups.size() + rows.size());
        std::vector<Pending> pending(groups.size());
        std::vector<unsigned> left(rows.size());
        std::vector<int> last(rows.size());
        auto side = [&](int l) {
            unsigned v = circuit::var_of(l);
            return groups[group[v]].members.size() == 1 ? l < 0 : positive[v] == -l;
        };
        for (unsigned i = 0; i < rows.size(); ++i) {
            if (rows[i].size() == 2) continue;
            work.charge(8 * rows[i].size());
            bool trigger = false;
            for (int l : rows[i]) {
                unsigned v = circuit::var_of(l);
                if (positive[v] == -l) {
                    if (trigger) {
                        detail = "two triggers in one row";
                        return false;
                    }
                    trigger = true;
                }
                auto &p = pending[group[v]];
                p.uses.emplace_back(i, l);
                ++p.signs[side(l)];
                ++left[i];
                last[i] ^= l;
            }
        }
        std::vector<unsigned> ready;
        auto enqueue = [&](unsigned id) {
            auto &p = pending[id];
            bool flexible = groups[id].members.size() == 1 && !p.signs[0];
            if (!p.queued && (flexible || !p.signs[1])) {
                p.queued = true;
                ready.push_back(id);
            }
        };
        for (unsigned id = 0; id < groups.size(); ++id) enqueue(id);
        for (size_t j = 0; j < ready.size(); ++j) {
            auto &p = pending[ready[j]];
            int v = int(groups[ready[j]].members.front());
            if (!positive[v]) positive[v] = p.signs[1] ? -v : v;
            for (auto [i, l] : p.uses) {
                // XOR removes the processed occurrence, leaving the signed
                // literal itself exactly when one occurrence is left.
                last[i] ^= l;
                if (--left[i] != 1) continue;
                unsigned id = group[circuit::var_of(last[i])];
                --pending[id].signs[side(last[i])];
                enqueue(id);
            }
        }
        if (ready.size() != groups.size()) {
            detail = "cycle";
            return false;
        }
        choose_guard(pending, positive);
        return true;
    }

    bool decode(unsigned n, const circuit::Clauses &rows, std::string &detail) {
        std::vector<int> positive(n + 1);
        if (!partition(n, rows, positive, detail) || !orient(rows, positive, detail)) return false;
        options.resize(n + 1);
        std::map<std::vector<unsigned>, Mask> ids;
        bool guarded = false;
        for (const auto &row : rows) {
            if (row.size() == 2) continue;
            unsigned trigger = 0;
            std::vector<unsigned> support;
            for (int l : row) {
                auto v = unsigned(circuit::var_of(l));
                if (positive[v] == l) support.push_back(v);
                else if (!trigger) trigger = v;
                else {
                    detail = "two triggers in one row";
                    return false;
                }
            }
            work.charge(support.size() * (16 + std::bit_width(support.size())));
            std::sort(support.begin(), support.end());
            auto [it, fresh] = ids.try_emplace(support, 0);
            if (fresh) {
                if (ids.size() > 64) {
                    detail = "over 64 disjunctions";
                    return false;
                }
                it->second = Mask(1) << (ids.size() - 1);
                for (unsigned v : support) options[v].hits |= it->second;
            }
            if (!trigger) {
                required |= it->second;
                continue;
            }
            guarded = true;
            guards |= it->second;
            options[trigger].needs |= it->second;
            for (unsigned v : support) {
                groups[group[v]].next.push_back(group[trigger]);
                ++groups[group[trigger]].parents;
            }
        }
        if (!guarded) detail = "no guards";
        return guarded;
    }

    bool schedule(bool reverse) {
        std::vector<unsigned> ready;
        for (unsigned i = 0; i < groups.size(); ++i)
            if (!groups[i].parents) ready.push_back(i);
        // A second order can be selected with an odd solver seed.
        for (size_t j = 0; j < ready.size(); ++j) {
            work.charge(ready.size() - j);
            auto pos = reverse ? std::max_element(ready.begin() + j, ready.end())
                               : std::min_element(ready.begin() + j, ready.end());
            std::iter_swap(ready.begin() + j, pos);
            order.push_back(ready[j]);
            for (unsigned k : groups[ready[j]].next)
                if (--groups[k].parents == 0) ready.push_back(k);
        }
        if (order.size() != groups.size()) return false;
        // Forget each support immediately after its last hit or use.
        Mask later = 0;
        for (auto it = order.rbegin(); it != order.rend(); ++it) {
            auto &g = groups[*it];
            Mask here = 0;
            for (unsigned v : g.members) here |= options[v].hits | options[v].needs;
            g.finish = here & ~later;
            later |= here;
        }
        return true;
    }

    // A group may offer one or more options per final requirement.
    // If these menus are identical under all requirement permutations,
    // a partial mask is characterized by how many have been hit. The
    // bijection is local to each group and preserves the other hit bits
    // and guards. In particular all these bits expire at the same time.
    Mask interchangeable() {
        Mask sinks = required & ~guards;
        if (std::popcount(sinks) < 2) return 0;
        work.charge(groups.size() * 128 + options.size());
        for (const Group &g : groups) {
            Option first{};
            std::array<unsigned, 64> count{};
            for (unsigned v : g.members) {
                Option x = options[v];
                Mask sink = x.hits & sinks;
                if (!sink) continue;
                if (!std::has_single_bit(sink)) return 0;
                if (!first.hits) first = x;
                if (first.needs != x.needs || ((first.hits ^ x.hits) & ~sinks)) return 0;
                ++count[std::countr_zero(sink)];
            }
            if (!first.hits) continue;
            for (Mask m = sinks; m; m &= m - 1)
                if (count[std::countr_zero(m)] != count[std::countr_zero(sinks)]) return 0;
        }
        return sinks;
    }

public:
    explicit Transfer(circuit::Budget &budget) : work(budget) {}

    std::optional<mpz_class> count(unsigned n, const circuit::Clauses &rows,
                                   bool reverse, std::string &detail, bool compress = true) {
        detail = "input limits";
        if (!groups.empty() || !n || n > 2048 || rows.size() > 100000) return {};
        detail = "invalid literal";
        work.charge(8 * n + 4 * rows.size());
        for (const auto &row : rows) {
            work.charge(6 * row.size());
            for (int l : row)
                if (!l || l < -int(n) || l > int(n)) return {};
        }
        if (!decode(n, rows, detail)) return {};
        if (!schedule(reverse)) {
            detail = "cycle";
            return {};
        }
        Mask sinks = compress ? interchangeable() : 0;
        std::array<Mask, 65> representative{};
        unsigned rank = 0;
        for (Mask m = sinks; m; m &= m - 1) {
            representative[rank + 1] = representative[rank] | (m & -m);
            ++rank;
        }
        detail = std::to_string(groups.size()) + " groups, interchangeable " + std::to_string(rank);
        // An entry counts exactly the prefixes whose live disjunctions
        // have these truth values. All tests read only earlier groups,
        // so merging equal masks preserves every continuation.
        using Table = std::unordered_map<Mask, mpz_class>;
        Table states{{0, 1}};
        size_t peak = 1;
        uint64_t bits = 0;
        for (unsigned i : order) {
            const Group &g = groups[i];
            bits += std::bit_width(g.members.size());
            work.charge(states.size() * (1 + g.members.size()) * (1 + bits / 64));
            Table next;
            for (const auto &[mask, ways] : states) {
                auto add = [&](Option x) {
                    if (x.needs & ~mask) return;
                    Mask after = mask | x.hits;
                    if (g.finish & required & ~after) return;
                    if (sinks)
                        after = (after & ~sinks) | representative[std::popcount(after & sinks)];
                    next[after & ~g.finish] += ways;
                };
                add({}); // all variables in this group off
                for (unsigned v : g.members) add(options[v]);
                // A prefix has at most 2^n assignments, n <= 2048.
                if (next.size() > 750000) {
                    detail = "state limit";
                    return {};
                }
            }
            peak = std::max(peak, next.size());
            if (next.empty()) return mpz_class(0);
            states.swap(next);
        }
        detail += " peak states " + std::to_string(peak);
        return states.at(0);
    }
};

inline std::optional<mpz_class> count(unsigned n, const circuit::Clauses &rows, circuit::Budget &work,
                                      bool reverse, std::string &detail) {
    return Transfer(work).count(n, rows, reverse, detail);
}

} // namespace GanakInt::finite_domain::activated
