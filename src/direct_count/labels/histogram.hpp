// SPDX-License-Identifier: MIT
#pragma once

#include "count.hpp"

#include <bit>
#include <bitset>
#include <numeric>
#include <tuple>
#include <unordered_map>

namespace GanakInt::labels::hist {

struct Decline {};
inline void require(bool ok) {
    if (!ok) throw Decline{};
}

using List = std::vector<unsigned>;
using Bin = std::pair<unsigned, unsigned>; // signature ID, population
using Histogram = std::vector<Bin>;

template <size_t N> class Search {
    using Mask = std::bitset<N>;

    // Each named label has a ternary status per remaining row. A blocked
    // cell cannot satisfy a list, so forget its original eligibility.
    struct Signature {
        Mask allowed, hits;
        bool operator==(const Signature &) const = default;
    };
    struct State {
        Mask live;
        Histogram bins;
        bool operator==(const State &) const = default;
    };
    struct Hash {
        size_t operator()(const Signature &s) const {
            return std::hash<Mask>{}(s.allowed) * 31 + std::hash<Mask>{}(s.hits);
        }
        size_t operator()(const State &s) const {
            size_t h = std::hash<Mask>{}(s.live);
            for (auto [id, m] : s.bins) h = h * 1000003 + 1025 * id + m;
            return h;
        }
    };

    const Problem &p;
    circuit::Budget &budget;
    const unsigned n, q;
    std::vector<Mask> edges;
    Mask tight;
    std::unordered_map<Signature, unsigned, Hash> pool;
    std::vector<const Signature *> signatures;
    std::unordered_map<State, mpz_class, Hash> memo;
    uint64_t bytes = 0, steps = 0;

    // Include hash nodes, buckets and at most one result bit per cell.
    void reserve(size_t amount) {
        bytes += amount;
        require(bytes <= 192ULL << 20);
    }

    unsigned intern(Signature s) {
        budget.charge(N / 32);
        auto [it, fresh] = pool.emplace(s, signatures.size());
        if (fresh) {
            reserve(sizeof(Signature) + 128);
            signatures.push_back(&it->first);
        }
        return it->second;
    }

    void normalize(Histogram &h) {
        budget.charge(1 + h.size() * (1 + std::bit_width(h.size())));
        std::sort(h.begin(), h.end());
        size_t used = 0;
        for (auto [id, m] : h) {
            if (!m || signatures[id]->allowed.none()) continue;
            if (used && h[used - 1].first == id)
                h[used - 1].second += m;
            else
                h[used++] = {id, m};
        }
        h.resize(used);
    }

    // A q-clique of nonempty pairwise disjoint sets consists entirely of
    // singletons. A vertex adjacent to q-1 of them is also a singleton.
    bool tighten() {
        List order(n);
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](unsigned i, unsigned j) {
            return p.neighbors[i].size() > p.neighbors[j].size();
        });
        unsigned trials = 0;
        for (unsigned seed : order) {
            if (p.neighbors[seed].size() + 1 < q || trials == 16) break;
            if (tight[seed]) continue;
            ++trials;
            Mask clique;
            clique.set(seed);
            Mask candidates = edges[seed];
            unsigned size = 1;
            for (unsigned u : order) {
                if (size == q) break;
                if (!candidates[u]) continue;
                size++;
                clique.set(u);
                candidates &= edges[u];
            }
            budget.charge(2 * n * (N / 64));
            if (size != q) continue;
            if (candidates.any()) return false;
            for (unsigned u : order)
                if ((edges[u] & clique).count() + 1 == q) tight.set(u);
        }
        return true;
    }

    // Independent components share no choices, even if they use the same
    // named labels. Project away all irrelevant signature bits.
    mpz_class restrict_to(Mask live, const Histogram &h) {
        Histogram projected;
        for (auto [id, m] : h) {
            auto &s = *signatures[id];
            projected.emplace_back(intern({s.allowed & live, s.hits & live}), m);
        }
        normalize(projected);
        return solve({live, std::move(projected)});
    }

    // Fully eligible clique. First inject the singleton rows, then
    // exclude empty set-valued rows.
    mpz_class clique(unsigned labels, unsigned singles, unsigned rows) {
        mpz_class result = 1, total = 0, choose = 1, term;
        for (unsigned i = 0; i < singles; ++i) result *= labels - i;
        rows -= singles;
        for (unsigned j = 0; j <= rows; ++j) {
            budget.charge(labels + 1);
            mpz_ui_pow_ui(term.get_mpz_t(), rows + 1 - j, labels - singles);
            if (j % 2)
                total -= choose * term;
            else
                total += choose * term;
            choose = choose * (rows - j) / (j + 1);
        }
        return result * total;
    }

    mpz_class solve(const State &state) {
        const auto &[live, h] = state;
        if (live.none()) return 1;
        if (h.empty()) return 0;
        const unsigned rows = live.count();
        budget.charge(1 + h.size() + N / 64);
        if (auto it = memo.find(state); it != memo.end()) return it->second;
        require(memo.size() < 500000);
        reserve(144 + sizeof(State) + 2 * h.size() * sizeof(Bin) + (rows * q + 8) / 8);
        auto result = expand(live, h, rows);
        memo.emplace(state, result);
        return result;
    }

    mpz_class expand(Mask live, const Histogram &h, unsigned rows) {
        budget.charge(n + rows * (2 * h.size() + N / 32));
        unsigned row = n, hits = 0, available = 0;
        std::tuple<unsigned, unsigned, unsigned> best;
        bool complete = true;
        for (unsigned i = 0; i < n; ++i)
            if (live[i]) {
                unsigned good = 0, may = 0;
                for (auto [id, m] : h) {
                    good += signatures[id]->hits[i] ? m : 0;
                    may += signatures[id]->allowed[i] ? m : 0;
                }
                if (!good) return 0;
                unsigned degree = (edges[i] & live).count();
                complete &= degree + 1 == rows;
                // Keep lists restrictive, and start set-valued paths at an end.
                auto score = std::tuple{good, may, tight[i] ? rows - degree : degree};
                if (row == n || score < best) {
                    row = i;
                    hits = good;
                    available = may;
                    best = score;
                }
            }
        if (rows == 1) {
            if (tight[row]) return hits;
            return (mpz_class(1) << available) - (mpz_class(1) << (available - hits));
        }
        if (complete) {
            unsigned labels = 0;
            for (auto [id, m] : h) labels += m;
            if (labels < rows) return 0;
            if (h.size() == 1 && signatures[h.front().first]->hits == live)
                return clique(labels, (tight & live).count(), rows);
        } else {
            List component{row};
            Mask seen;
            seen.set(row);
            for (size_t j = 0; j < component.size() && component.size() < rows; ++j) {
                const auto &adj = p.neighbors[component[j]];
                budget.charge(1 + adj.size());
                for (auto u : adj)
                    if (live[u] && !seen[u]) {
                        component.push_back(u);
                        seen.set(u);
                    }
            }
            if (seen != live) {
                auto a = restrict_to(seen, h);
                if (a == 0) return 0;
                return a * restrict_to(live ^ seen, h);
            }
        }
        live.reset(row);
        return branch(row, live, h);
    }

    struct Split {
        unsigned skip, pick, m;
        bool eligible;
        unsigned taken = 0;
        mpz_class ways = 1;
    };

    mpz_class branch(unsigned row, Mask future, const Histogram &h) {
        Histogram next;
        std::vector<Split> choices;
        unsigned local = 0, local_hits = 0;
        for (auto [id, m] : h) {
            const auto &s = *signatures[id];
            Signature skip{s.allowed & future, s.hits & future};
            unsigned a = intern(skip);
            if (!s.allowed[row]) {
                next.emplace_back(a, m);
                continue;
            }
            unsigned b = intern({skip.allowed & ~edges[row], skip.hits & ~edges[row]});
            if (a == b) {
                // Both choices have identical effects. Sum their weights
                // analytically, conditioning on whether the list was hit.
                next.emplace_back(a, m);
                local += m;
                if (s.hits[row]) local_hits += m;
            } else
                choices.push_back({a, b, m, s.hits[row]});
        }
        mpz_class total = 0;
        const size_t fixed = next.size();
        auto visit = [&](mpz_class ways) {
            budget.charge(1 + choices.size() + future.count() * q / 64);
            require(++steps <= 30000000);
            next.resize(fixed);
            for (auto &s : choices) {
                if (s.taken < s.m) next.emplace_back(s.skip, s.m - s.taken);
                if (s.taken) next.emplace_back(s.pick, s.taken);
            }
            Histogram key = next;
            normalize(key);
            total += ways * solve({future, std::move(key)});
        };
        if (tight[row]) {
            if (local_hits) visit(local_hits);
            for (auto &s : choices)
                if (s.eligible) {
                    s.taken = 1;
                    visit(s.m);
                    s.taken = 0;
                }
            return total;
        }
        // Mixed-radix iteration avoids recursion per label class. Each
        // bucket contributes C(m,t) named choices, charged exactly once.
        const mpz_class all = mpz_class(1) << local;
        const mpz_class hit_local = all - (mpz_class(1) << (local - local_hits));
        for (;;) {
            budget.charge(1 + choices.size());
            bool hit = false;
            mpz_class ways = 1;
            for (auto &s : choices) {
                hit |= s.eligible && s.taken;
                ways *= s.ways;
            }
            if (hit || local_hits) visit(ways * (hit ? all : hit_local));
            size_t i = 0;
            while (i < choices.size() && choices[i].taken == choices[i].m) {
                choices[i].taken = 0;
                choices[i++].ways = 1;
            }
            if (i == choices.size()) return total;
            auto &s = choices[i];
            s.ways *= s.m - s.taken;
            s.ways /= ++s.taken;
        }
    }

  public:
    Search(const Problem &problem, circuit::Budget &b)
        : p(problem), budget(b), n(p.neighbors.size()), q(p.q), edges(n) {}

    mpz_class run(std::string &detail) {
        budget.charge(1 + uint64_t(n) * (n + q + 16));
        Mask live;
        for (unsigned i = 0; i < n; ++i) {
            live.set(i);
            require(p.eligible[i].size() == q && p.tight[i] <= 1 && p.neighbors[i].size() < n);
            for (auto e : p.eligible[i]) require(e <= 1);
            tight[i] = p.tight[i];
            for (unsigned j : p.neighbors[i]) {
                require(i != j && j < n && !edges[i][j]);
                edges[i].set(j);
            }
        }
        for (unsigned i = 0; i < n; ++i)
            for (unsigned j : p.neighbors[i]) require(edges[j][i]);
        if (!tighten()) {
            detail = "oversized label clique";
            return 0;
        }
        Histogram initial;
        for (unsigned j = 0; j < q; ++j) {
            Mask hits;
            for (unsigned i = 0; i < n; ++i) {
                hits[i] = p.eligible[i][j];
            }
            initial.emplace_back(intern({(live & ~tight) | hits, hits}), 1);
        }
        normalize(initial);
        auto answer = solve({live, std::move(initial)});
        detail = "label histogram rows=" + std::to_string(n) + " labels=" + std::to_string(q) +
                 " states=" + std::to_string(memo.size()) + " transitions=" + std::to_string(steps);
        return answer;
    }
};

} // namespace GanakInt::labels::hist

namespace GanakInt::labels {

inline std::optional<mpz_class> histogram(const Problem &p, circuit::Budget &budget, std::string &detail) {
    detail = "unsupported label problem or histogram limit";
    size_t n = p.neighbors.size();
    if (!p.q || p.q > 1024 || n > 1024 || p.eligible.size() != n || p.tight.size() != n) return {};
    try {
        if (n <= 128) return hist::Search<128>(p, budget).run(detail);
        return hist::Search<1024>(p, budget).run(detail);
    } catch (const hist::Decline &) {
        return {};
    }
}

} // namespace GanakInt::labels
