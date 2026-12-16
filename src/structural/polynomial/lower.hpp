// SPDX-License-Identifier: MIT
#pragma once
#include "../products/common.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <set>
#include <utility>

namespace Structural::polynomial {
using Cube = products::Row;  // conjunction of signed, one-based literals
using products::Sum;
using products::Decline;
using products::require;
using products::Limit;
using products::index;
using products::canonical;
using System = std::vector<Sum>;

// A candidate output may have occurrences beyond its defining constraints.
// Accept only a total, single-valued truth table over uneliminated inputs.
// Both polarities of the output can then be substituted in every other sum.
struct Lower {
    const Clauses& cs;
    Limit& limit;
    std::vector<Cube> incident;
    std::vector<Sum> table;
    std::vector<bool> used, input, defined;
    unsigned gates = 0;
    size_t cells = 0;

    Lower(unsigned n, const Clauses& clauses, Limit& budget)
        : cs(clauses), limit(budget), incident(2*n+2), table(2*n+2),
          used(cs.size()), input(n+1), defined(n+1) {
        for (size_t j=0; j<cs.size(); ++j) {
            limit.tick(cs[j].size());
            if (cs[j].size()<=7)
                for (int l:cs[j]) incident[index(l)].push_back(int(j));
        }
    }

    bool define(int v) {
        const auto& left = incident[index(v)];
        const auto& right = incident[index(-v)];
        if (left.empty() || right.empty() || left.size()+right.size()>96) return false;
        Cube args, ids;
        for (int j:left) {
            if (used[j]) return false;
            for (int x:cs[j]) if (x!=v) {
                if (defined[std::abs(x)]) return false;
                args.push_back(std::abs(x));
            }
        }
        canonical(args);
        if (args.empty() || args.size()>truth::inputs_per_word) return false;
        truth::Cofactors relation(v,args);
        for (int j:left) if (!relation.include(cs[j])) return false;
        ids=left;
        for (int j:right) {
            if (!used[j] && relation.include(cs[j])) ids.push_back(j);
        }
        if (ids.size()==left.size()) return false;
        const unsigned width = 1u << args.size();
        limit.tick(width*ids.size());
        if (!relation.functional()) return false;
        for (unsigned a=0; a<width; ++a) {
            Cube term;
            for (size_t k=0; k<args.size(); ++k) term.push_back((a>>k)&1 ? args[k] : -args[k]);
            table[index((relation.when_true>>a)&1 ? v : -v)].push_back(std::move(term));
        }
        require((cells+=width)<=600000);
        for (int j:ids) used[j]=true;
        for (int x:args) input[x]=true;
        defined[std::abs(v)]=true;
        ++gates;
        return true;
    }

    System compile() {
        for (int v=1; v<int(input.size()); ++v) {
            limit.tick();
            if (!input[v] && !define(v)) define(-v);
        }
        require(gates>0);
        System result;
        size_t volume=0;
        for (size_t j=0; j<cs.size(); ++j) if (!used[j]) {
            Sum sum;
            for (int x:cs[j]) {
                if (!defined[std::abs(x)]) sum.push_back({x});
                else {
                    auto& terms=table[index(x)];
                    sum.insert(sum.end(),terms.begin(),terms.end());
                }
                require(sum.size()<=50000);
                limit.tick(1+table[index(x)].size());
            }
            require((volume+=sum.size())<=600000);
            for (auto& t:sum) canonical(t);
            canonical(sum);
            result.push_back(std::move(sum));
        }
        return result;
    }
};

// For a sum x OR R, prove each product in R implies !x using
// remaining flat clauses. Equal right sides then force equal literals.
// Only one definition per variable is needed and all sums are retained.
inline unsigned aliases(System& sums, unsigned n, Limit& limit) {
    std::set<Cube> clauses;
    for (auto& s:sums) {
        Cube flat;
        for (auto& t:s) {
            if (t.size()!=1) { flat.clear(); break; }
            flat.push_back(t.front());
        }
        if (!flat.empty()) clauses.insert(std::move(flat));
        limit.tick(s.size()+1);
    }
    std::map<Sum,int> known;
    std::vector<int> alias(n+1);
    unsigned count=0;
    for (auto& s:sums) {
        if (s.size()<2) continue;
        int x=0;
        for (auto& t:s) if (t.size()==1) {
            if (x) { x=0; break; }
            x=t.front();
        }
        if (!x || alias[std::abs(x)]) continue;
        limit.tick(s.size());
        Sum rhs;
        for (auto& t:s) if (t.size()!=1) {
            Cube c{-x};
            for (int l:t) c.push_back(-l);
            canonical(c);
            if (!clauses.count(c)) break;
            rhs.push_back(t);
        }
        if (rhs.size()+1!=s.size()) continue;
        auto [it,inserted]=known.emplace(std::move(rhs),x);
        alias[std::abs(x)]=x>0?it->second:-it->second;
        if (!inserted) ++count;
    }
    if (count) for (auto& s:sums) {
        for (auto& t:s) {
            for (int& l:t) if (int a=alias[std::abs(l)]) l=l>0?a:-a;
            canonical(t);
        }
        canonical(s);
        limit.tick(s.size()+1);
    }
    return count;
}
} // namespace Structural::polynomial
