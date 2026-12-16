// SPDX-License-Identifier: MIT
#pragma once

// A small exact fallback for nonuniform coverage and conflict systems.
// No family of repeated graph copies or disjoint row partition is required.
#include "weighted_data.hpp"
#include "../structural/indicators.hpp"
#if defined(__SIZEOF_INT128__)
#include "../structural/guarded/incidence.hpp"
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <new>
#include <optional>
#include <vector>

namespace Petri {
struct FrontierCount {
    mpq_class value;
    int auxiliaries = 0, width = 0;
    size_t peak = 0, visited = 0;
};

// Whole unprojected CNF only. Weights are [false,true] on the original
// variables. A global multiplier, if present, stays with the caller.
inline std::optional<FrontierCount> frontier_count(
        uint32_t nv, const std::vector<std::vector<int>>& clauses,
        const std::vector<std::array<mpq_class,2>>& weights,Deadline end=Deadline::max()) {
    using Word = uint64_t;
    using Pair = std::array<mpz_class,2>;
    using State = std::array<Word,2>;
    using Table = std::map<State,mpz_class>;
    using GanakInt::setcover::check;
    using GanakInt::setcover::check_time;
    constexpr int max_vertices = 3072;
    if (!nv || nv > max_vertices || clauses.empty() || clauses.size() > 16384 ||
        (!weights.empty() && weights.size() != nv)) return {};
    try {
        check_time(end);
        FrontierCount stats;
        size_t used = 0;
        for (const auto& c : clauses) {
            check(!c.empty() && (used += c.size()) <= 65536);
            if (c.size() > 2) ++stats.auxiliaries;
            for (int x : c) check(x && x >= -int(nv) && x <= int(nv));
        }
        const int n = int(nv) + stats.auxiliaries;
        check(n <= max_vertices);
        std::vector<Pair> w(n, Pair{1,1});
        mpz_class denominator = 1;
        size_t bits = n+1;
        for (size_t v = 0; v < weights.size(); ++v) {
            if (!(v&63)) check_time(end);
            denominator *= integer_pair(weights[v],w[v]);
            bits += std::max(Weights::width(w[v][0]),Weights::width(w[v][1]));
            check(bits <= 65536 && mpz_sizeinbase(denominator.get_mpz_t(),2) <= 65536);
        }
        struct Edge { int to; bool here, there; };
        std::vector<std::vector<Edge>> edges(n);
        auto forbid = [&](int v, bool a, int u, bool b) {
            if (v == u) {
                if (a == b) w[v][a] = 0;
                return;
            }
            edges[v].push_back({u,a,b});
            edges[u].push_back({v,b,a});
        };
        for (int z=int(nv);z<n;++z) w[z][1]=-1;
        Structural::indicators(nv,clauses,2,[&](std::span<const int> c){
            if (c.size()==1) w[std::abs(c[0])-1][c[0]<0]=0;
            else forbid(std::abs(c[0])-1,c[0]<0,std::abs(c[1])-1,c[1]<0);
        });

        // A live bit denotes a future vertex already touched by a processed
        // neighbor. Grow each connected component from a peripheral vertex.
        // On wide layers also try greedily minimizing newly exposed vertices.
        std::vector<int> sequence;
        std::vector<bool> reached(n);
        auto bfs = [&](int start, bool mark) {
            std::vector<int> result{start};
            reached[start] = mark;
            for (size_t i = 0; i < result.size(); ++i)
                for (const auto& e : edges[result[i]]) {
                    if (reached[e.to] == mark) continue;
                    reached[e.to] = mark;
                    result.push_back(e.to);
                }
            return result;
        };
        std::vector<bool> found(n);
        for (int v = 0; v < n; ++v) if (!found[v]) {
            int far = bfs(v, true).back();
            for (int u : bfs(far, false)) {
                found[u] = true;
                sequence.push_back(u);
            }
        }
        auto width = [&](const std::vector<int>& path) {
            std::vector<bool> touched(n);
            int active = 0, peak = 0;
            for (int v : path) {
                if (touched[v]) --active;
                touched[v] = true;
                for (const auto& e : edges[v]) if (!touched[e.to]) {
                    ++active;
                    touched[e.to] = true;
                }
                peak = std::max(peak, active);
            }
            return peak;
        };
        stats.width = width(sequence);
        if (stats.width > 8) {
            std::vector<int> greedy, fresh(n);
            std::vector<bool> touched(n), processed(n);
            for (int v = 0; v < n; ++v) fresh[v] = int(edges[v].size());
            auto touch = [&](int v) {
                if (touched[v]) return;
                touched[v] = true;
                for (const auto& e : edges[v]) --fresh[e.to];
            };
            for (int i = 0; i < n; ++i) {
                if (!(i&31)) check_time(end);
                int v = -1, score = 0;
                for (int u = 0; u < n; ++u) if (!processed[u]) {
                    int s = 2*fresh[u] - 3*int(touched[u]);
                    if (v < 0 || s < score) { v = u; score = s; }
                }
                processed[v] = true;
                greedy.push_back(v);
                touch(v);
                for (const auto& e : edges[v]) touch(e.to);
            }
            int alternative = width(greedy);
            if (alternative < stats.width) {
                sequence.swap(greedy);
                stats.width = alternative;
            }
        }
        check(stats.width <= 64);

        struct Step {
            int v;
            Word old;
            std::array<State,2> deny{};
        };
        std::vector<Step> order;
        std::vector<Word> slot(n);
        std::vector<bool> done(n);
        Word live = 0;
        for (int v : sequence) {
            done[v] = true;
            Step step{v,slot[v]};
            live &= ~step.old;
            for (const auto& e : edges[v]) if (!done[e.to]) {
                if (!slot[e.to]) {
                    check(~live != 0);
                    slot[e.to] = Word(1) << std::countr_zero(~live);
                    live |= slot[e.to];
                }
                step.deny[e.here][e.there] |= slot[e.to];
            }
            order.push_back(step);
        }
        // State[h] is the set of live vertices forbidden to take value h.
        // Releasing the old bit before adding restrictions permits slot
        // reuse at width 64. No division by a weight is ever needed.
        Table table{{State{},1}};
        const size_t limit = std::min<size_t>(32768, (16u<<20)/(128 + bits/8));
        size_t transitions=0;
        for (const auto& step : order) {
            Table out;
            stats.peak = std::max(stats.peak, table.size());
            stats.visited += table.size();
            check(stats.visited <= limit*6);
            for (const auto& [state,total] : table) {
                if (!(transitions++&1023)) check_time(end);
                if (total == 0) continue;
                for (int h = 0; h < 2; ++h) {
                    const auto& a = w[step.v][h];
                    if (a == 0 || (step.old & state[h])) continue;
                    State target = step.deny[h];
                    for (int k = 0; k < 2; ++k) target[k] |= state[k] & ~step.old;
                    if (target[0] & target[1]) continue;
                    mpz_addmul(out[target].get_mpz_t(), total.get_mpz_t(), a.get_mpz_t());
                    check(out.size() <= limit);
                }
            }
            table.swap(out);
            if (table.empty()) break;
        }
        stats.value = mpq_class(table[State{}], denominator);
        stats.value.canonicalize();
        check_time(end);
        return stats;
    } catch (const GanakInt::setcover::Decline&) {
        return {};
    } catch (const std::bad_alloc&) {
        return {};
    }
}
#if defined(__SIZEOF_INT128__)
// A wide linear frontier can still have a narrow elimination tree.
// The incidence evaluator also supports arbitrary literal weights once
// their denominators have been removed. Keep the two attempts independent.
inline std::optional<mpq_class> weighted_incidence(
        unsigned n,const Structural::Clauses& cs,const std::vector<std::array<mpq_class,2>>& w,
        Structural::Deadline deadline,std::string& detail) {
    using namespace Structural::witness;
    if (n<4 || n>4096 || w.size()!=n || cs.empty() || cs.size()>12000) return {};
    try {
        const Clock timer{deadline};
        timer.check();
        incidence::Prices prices(n);
        mpz_class denominator=1;
        for (unsigned v=0;v<n;++v) {
            if (!(v&63)) timer.check();
            denominator*=integer_pair(w[v],prices[v]);
            if (Weights::width(denominator)>65536) return {};
        }
        auto value=incidence::solve({n,cs},timer,detail,prices);
        if (!value) return {};
        mpq_class z(*value,denominator);
        z.canonicalize();
        timer.check();
        return z;
    } catch (const Unsupported&) {
    } catch (const GanakInt::setcover::Decline&) {
    } catch (const std::bad_alloc&) {}
    return {};
}
#endif
} // namespace Petri
