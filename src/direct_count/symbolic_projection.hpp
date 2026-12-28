// SPDX-License-Identifier: MIT
#pragma once
#include "circuit/bdd.hpp"
#include <array>

namespace GanakInt::symbolic_projection {
using namespace circuit;
using Ref = Bdd::Ref;
using Key = std::array<Ref, 6>;
using Count = __uint128_t;

// Count a small CNF over BDD roots by simultaneous Shannon expansion.
// Avoid constructing the (possibly much larger) final conjunction.
class Join {
    const Bdd &bdd;
    Budget &budget;
    struct Cell { Key key; Count models; };
    std::vector<Cell> memo;
    size_t width = 0;
    std::vector<unsigned> masks;

    Count visit(Key roots, unsigned from) {
        budget.charge();
        unsigned ones = 0, live = 0, needed = 0;
        for (size_t j=0; j<width; ++j) {
            if (roots[j]) live |= 1u<<j;
            if (roots[j]==1) ones |= 1u<<j;
        }
        for (unsigned m : masks) {
            if (!(m & live)) return 0;
            if (!(m & ones)) needed |= m;
        }
        if (!needed) return Count(1) << (bdd.levels()-from);

        // A satisfied clause needs only a single true terminal.
        // Replace other operands outside all live clauses by zero.
        unsigned level=bdd.levels(), hash=0;
        for (size_t j=0; j<width; ++j) {
            if (!(needed & (1u<<j)) && roots[j]!=1) roots[j]=0;
            level=std::min(level,bdd.level(roots[j]));
            hash=(hash^roots[j])*2654435761u;
        }
        Cell &cell = memo[(hash^(hash>>19)) & (memo.size()-1)];
        if (cell.key == roots) return cell.models << (level-from);
        Key lo=roots, hi=roots;
        for (size_t j=0; j<width; ++j) {
            Ref r=roots[j];
            if (bdd.level(r)==level) {
                lo[j]=bdd.low(r);
                hi[j]=bdd.high(r);
            }
        }
        Count z=visit(lo,level+1)+visit(hi,level+1);
        cell={roots,z};
        return z << (level-from);
    }
public:
    Join(const Bdd &d,Budget &b) : bdd(d),budget(b) {}
    bool run(const std::vector<std::vector<Ref>> &clauses,mpz_class &models) {
        Key roots{};
        for (const auto &row:clauses) {
            if (std::find(row.begin(),row.end(),1)!=row.end()) continue;
            unsigned mask=0;
            for (Ref r:row) {
                if (!r) continue;
                size_t j=std::find(roots.begin(),roots.end(),r)-roots.begin();
                if (j==roots.size()) {
                    if (width==roots.size()) return false;
                    roots[width]=r;
                    j=width++;
                }
                mask |= 1u<<j;
            }
            masks.push_back(mask);
            if (masks.size()>12) return false;
        }
        memo.resize(size_t(1)<<std::min(23u,bdd.levels()));
        Count z=visit(roots,0);
        models=(integer(uint64_t(z>>64))<<64)+integer(uint64_t(z));
        return true;
    }
};

// For each hidden variable v, accumulate the two sets of assignments
// that currently force each value. When their union covers all inputs,
// v must equal the positive forcing function on all feasible inputs.
// Exclude the overlap and remove exactly the clauses that forced v.
inline bool count(int n, const Clauses &input, const Clause &show, mpz_class &models,
                  uint64_t limit=default_work_limit) {
    if (show.empty() || show.size()>127 || n<1 || n>10000 || input.size()>50000) return false;
    Budget budget(limit);
    Bdd bdd(show.size(),1u<<23,budget);
    constexpr Ref unknown=UINT32_MAX;
    std::vector<Ref> values(n+1,unknown);
    for (size_t j=0;j<show.size();++j) {
        int v=show[j];
        if (v<=0 || v>n || values[v]!=unknown) return false;
        values[v]=bdd.variable(j);
    }
    Clauses rows=input;
    std::vector<std::vector<Ref>> residual;
    Ref valid=1;
    while (!rows.empty()) {
        budget.charge(n+rows.size());
        std::vector<std::array<Ref,2>> force(n+1);
        std::vector<int> last(rows.size());
        for (size_t i=0;i<rows.size();++i) {
            const auto &row=rows[i];
            budget.charge(row.size());
            int pending=0, lit=0;
            for (int x:row)
                if (values[var_of(x)]==unknown) ++pending,lit=x;
            if (pending>1) { last[i]=-1; continue; }
            last[i]=var_of(lit);
            if (!pending) residual.emplace_back();
            Ref needed=1;
            for (int x:row) {
                if (x==lit) continue;
                Ref r=values[var_of(x)];
                if (!pending) residual.back().push_back(x>0 ? r : bdd.lnot(r));
                else needed=bdd.land(needed,x>0 ? bdd.lnot(r) : r);
            }
            if (pending) {
                auto &f=force[var_of(lit)][lit>0];
                f=bdd.lor(f,needed);
            }
            if (bdd.over()) return false;
        }
        bool progress=false;
        for (int v=1;v<=n;++v) {
            if (values[v]!=unknown) continue;
            auto [neg,pos]=force[v];
            if (bdd.lor(neg,pos)!=1) continue;
            progress=true;
            valid=bdd.land(valid,bdd.lnot(bdd.land(neg,pos)));
            values[v]=pos;
        }
        if (bdd.over()) return false;
        size_t k=0;
        for (size_t i=0;i<rows.size();++i) {
            int v=last[i];
            if (v<0 || (v && values[v]==unknown)) {
                if (k!=i) rows[k]=std::move(rows[i]);
                ++k;
            }
        }
        rows.resize(k);
        if (!progress && k) return false;
    }
    residual.push_back({valid});
    return Join(bdd,budget).run(residual,models);
}
}
