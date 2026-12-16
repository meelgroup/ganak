// Inclusion-exclusion for ordinary (unweighted, unprojected) set-valued coloring.
// Include after set_cover_count.hpp. Decoder/caller must certify the whole CNF.
#pragma once
#include "set_cover_count.hpp"
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <new>
#include <optional>
#include <unordered_map>
#include <utility>
#include <vector>

namespace Petri {
struct TransferStats {
    size_t rows = 0, peak = 0, processed = 0, clique_cache = 0;
    uint64_t work = 0;
    const char* reason = "unstarted";
};
namespace transfer_detail {
using Word = uint64_t;
using Entry = std::pair<Word, Word>;  // future common neighborhood, multiplicity
using Key = std::vector<Entry>;
using Moments = std::vector<mpz_class>;
using Problem = GanakInt::setcover::Problem;
struct Declined { const char* message; };
inline void require(bool test, const char* message) {
    if (!test) throw Declined{message};
}
inline Word bit(int i) { return Word(1) << i; }
inline mpz_class integer(Word n) {
    if constexpr (sizeof(unsigned long) >= sizeof(Word)) {
        return mpz_class(static_cast<unsigned long>(n));
    } else {
        mpz_class z;
        mpz_import(z.get_mpz_t(), 1, 1, sizeof(n), 0, 0, &n);
        return z;
    }
}
struct Hash {
    size_t operator()(const Key& k) const noexcept {
        Word h = 14695981039346656037ULL;
        for (auto [x, w] : k) {
            h = (h ^ x) * 1099511628211ULL;
            h = (h ^ w) * 1099511628211ULL;
            h ^= h >> 29;
        }
        return size_t(h ^ (h >> 33));
    }
};
using Table = std::unordered_map<Key, Moments, Hash>;
struct Engine {
    TransferStats& stats;
    Word neighbors[63]{}; // complement compatibility graph
    std::unordered_map<Word, Word> cache;
    std::vector<std::vector<mpz_class>> binom;
    size_t layer_entries = 0;
    const GanakInt::setcover::Deadline end;
    Engine(TransferStats& s,GanakInt::setcover::Deadline stop) : stats(s),end(stop) {}

    void check_time() const {
        require(!GanakInt::setcover::expired(end),"deadline");
    }

    void spend(size_t n) {
        if ((stats.work>>12)!=((stats.work+n)>>12)) check_time();
        stats.work += n;
        require(stats.work <= 60000000, "transfer work cap");
    }
    // Counts include the empty clique. Each count is at most 2^63.
    Word cliques(Word S) {
        if (!S) return 1;
        if (auto h = cache.find(S); h != cache.end()) return h->second;
        if (!(stats.clique_cache&1023)) check_time();
        require(++stats.clique_cache <= 300000, "clique cache cap");
        int x = std::countr_zero(S);
        Word count = cliques(S ^ bit(x)) + cliques(S & neighbors[x]);
        cache.emplace(S, count);
        return count;
    }

    // Sort and combine duplicate keys. Empty-neighborhood mass has no further
    // extensions and is retained algebraically as the moment shift delta.
    void emit(Key& key, const Moments& m, int sign, Table& out) {
        size_t used = 0;
        Word delta = 0;
        std::sort(key.begin(), key.end());
        for (auto [x, z] : key) {
            if (!x) delta += z;
            else if (used && key[used - 1].first == x) key[used - 1].second += z;
            else key[used++] = {x, z};
        }
        key.resize(used);
        size_t d = m.size();
        spend(1 + key.size() + (delta ? d*(d+1)/2 : d));
        auto [it, created] = out.try_emplace(key);
        auto& dst = it->second;
        if (created) {
            layer_entries += used;
            require(out.size() <= 30000 && out.size()*d <= 240000, "profile cap");
            require(layer_entries <= 400000, "profile entry cap");
            dst.resize(d);
        }
        bool any = false;
        const mpz_class shift = integer(delta);
        for (size_t k = 0; k < d; ++k) {
            if (delta == 0) {
                if (sign > 0) dst[k] += m[k]; else dst[k] -= m[k];
            } else {
                // Binomial shift: sum_j choose(k,j) * E^j * delta^(k-j).
                mpz_class val = m[0];
                for (size_t j = 1; j <= k; ++j) {
                    val *= shift;
                    mpz_addmul(val.get_mpz_t(), binom[k][j].get_mpz_t(), m[j].get_mpz_t());
                }
                if (sign > 0) dst[k] += val; else dst[k] -= val;
            }
            if (dst[k] != 0) any = true;
        }
        if (!any) {layer_entries -= used; out.erase(it);}
    }

    mpz_class run(const Problem& p) {
        const int n = p.n, q = p.q;
        require(1 <= n && n <= 63 && 1 <= q && q <= 63, "dimensions");
        require(p.adj.size() == size_t(n) && p.eligible.size() == size_t(n), "layout");
        const Word all = bit(n)-1;
        std::vector<int> order(n);
        for (int i = 0; i < n; ++i) {
            require(p.eligible[i] && p.eligible[i] < bit(q), "eligibility");
            neighbors[i] = all ^ bit(i);
            for (int j : p.adj[i]) {
                require(0 <= j && j < n && i != j, "conflict edge");
                neighbors[i] &= ~bit(j);
            }
            order[i] = i;
        }
        for (int i = 0; i < n; ++i) for (int j = 0; j < i; ++j)
            require(bool(neighbors[i] & bit(j)) == bool(neighbors[j] & bit(i)), "asymmetry");
        // A chain under inclusion admits a simultaneous prefix ordering of
        // labels. Only prefix lengths are needed, even for permuted labels.
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
            int da=std::popcount(p.eligible[a]), db=std::popcount(p.eligible[b]);
            if (da != db) return da > db;
            return std::popcount(neighbors[a]) < std::popcount(neighbors[b]);
        });
        Word prior = bit(q)-1;
        for (int i : order) {
            require(!(p.eligible[i] & ~prior), "non-nested eligibility");
            prior = p.eligible[i];
        }
        binom.resize(q+1);
        for (int k=0; k<=q; ++k) {
            binom[k] = std::vector<mpz_class>(k+1, 1);
            for (int j=1; j<k; ++j) binom[k][j]=binom[k-1][j-1]+binom[k-1][j];
        }
        Table states;
        Moments init(q+1);
        init[0] = 1;
        states.emplace(Key{{all,1}}, std::move(init));
        int pos = 0;
        Word future = all;
        for (int t = q; t > 0; --t) {
            while (pos<n && std::popcount(p.eligible[order[pos]]) == t) {
                int v=order[pos++];
                future ^= bit(v);
                Table out;
                layer_entries = 0;
                Key omit, keep;
                for (const auto& [key, m] : states) {
                    require(key.size()<=10000, "single profile cap");
                    omit.clear(); keep.clear();
                    for (auto [x,z] : key) {
                        omit.emplace_back(x & future, z);
                        keep.emplace_back(x & future, z);
                        if (x & bit(v)) keep.emplace_back(x & neighbors[v] & future, z);
                    }
                    emit(omit, m, -1, out); // violate this row's OR
                    emit(keep, m, +1, out); // no extra restriction
                }
                states.swap(out);
                ++stats.rows;
                stats.peak = std::max(stats.peak, states.size());
                stats.processed += states.size();
            }
            // One label can choose any clique, including empty. Its count
            // E+z reduces the remaining polynomial degree by one.
            for (auto& [key, m] : states) {
                spend(key.size()+t);
                Word z = 0;
                for (auto [x,w] : key) z += w * cliques(x);
                const mpz_class c = integer(z);
                for (int j=0; j<t; ++j) {
                    m[j] *= c;
                    m[j] += m[j+1];
                }
                m.pop_back();
            }
        }
        mpz_class ans=0;
        for (const auto& state : states) ans+=state.second[0];
        require(ans>=0, "negative result");
        return ans;
    }
};
} // namespace transfer_detail
inline std::optional<mpz_class> transfer(const GanakInt::setcover::Problem& p,
                                         TransferStats& stats,
                                         Deadline end=Deadline::max()) {
    stats = {};
    try {
        transfer_detail::Engine engine(stats,end);
        engine.check_time();
        mpz_class ans=engine.run(p);
        engine.check_time();
        stats.reason="count";
        return ans;
    } catch (const transfer_detail::Declined& e) { stats.reason=e.message; }
      catch (const std::bad_alloc&) { stats.reason="allocation"; }
    return {};
}
inline std::optional<mpz_class> transfer(const GanakInt::setcover::Problem& p,
                                         Deadline end=Deadline::max()) {
    TransferStats stats;
    return transfer(p,stats,end);
}
} // namespace Petri
