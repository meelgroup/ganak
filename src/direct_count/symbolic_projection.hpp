// SPDX-License-Identifier: MIT
#pragma once
#include "circuit/bdd.hpp"
#include <array>
#include <bit>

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
        // Direct mapped, full keys checked. Limiting the table changes
        // hit rate only. Do not allocate 2^levels cells for tiny roots.
        size_t slots = std::min(std::bit_ceil(bdd.size()), size_t{1} << std::min(18u,bdd.levels()));
        budget.charge(slots);
        memo.resize(slots);
        Count z=visit(roots,0);
        models=(integer(uint64_t(z>>64))<<64)+integer(uint64_t(z));
        return true;
    }
};

// A row with exactly one hidden literal forces it whenever the
// visible tail is false. Use one 64-bit truth table per hidden variable
// to certify that these events cover the entire first round for at
// least one variable. Skipping tails that would add a seventh coordinate
// can only miss a certificate. No table is used to infer a model count.
inline bool first_round(unsigned n, const Clauses &rows, const Projection &visible, Budget &budget) {
    constexpr uint64_t bit[] = {0xaaaaaaaaaaaaaaaaULL, 0xccccccccccccccccULL,
        0xf0f0f0f0f0f0f0f0ULL, 0xff00ff00ff00ff00ULL, 0xffff0000ffff0000ULL,
        0xffffffff00000000ULL};
    struct Table { int vars[6]{}; uint64_t covered = 0; };
    budget.charge(n+rows.size());
    std::vector<Table> table(n+1);
    for (const auto &row : rows) {
        budget.charge(row.size());
        if (row.size()>7) continue;
        int pivot=0;
        for (int x : row) {
            if (visible[var_of(x)]) continue;
            if (pivot) { pivot=0; break; }
            pivot=var_of(x);
        }
        if (!pivot) continue;
        auto &t=table[pivot];
        uint64_t hit=UINT64_MAX;
        for (int x : row) {
            int v=var_of(x);
            if (v==pivot) continue;
            unsigned j=0;
            while (j<6 && t.vars[j] && t.vars[j]!=v) ++j;
            if (j==6) { hit=0; break; }
            t.vars[j]=v;
            hit &= x>0 ? ~bit[j] : bit[j];
        }
        t.covered |= hit;
        if (t.covered==UINT64_MAX) return true;
    }
    return false;
}

// Process the incidence graph in waves starting where a single
// hidden variable remains. Inputs encountered together tend to feed
// the same stage. Reverse the order so a late gate can short-circuit
// the computation of earlier stages. This only orders BDD variables:
// no guessed relation is ever used as a gate definition.
inline Clause level_order(int n, const Clauses &rows, const Clause &show,
                          Projection visible, Budget &budget) {
    budget.charge(n+rows.size());
    std::vector<std::vector<unsigned>> occ(n+1);
    std::vector<unsigned> pending(rows.size()), queue;
    for (unsigned j=0; j<rows.size(); ++j) {
        budget.charge(2*rows[j].size());
        for (int x : rows[j]) {
            int v=var_of(x);
            if (visible[v]) continue;
            occ[v].push_back(j);
            ++pending[j];
        }
        if (pending[j]==1) queue.push_back(j);
    }
    Clause order;
    Projection picked(n+1);
    for (size_t i=0; i<queue.size(); ++i) {
        unsigned j=queue[i];
        if (pending[j]!=1) continue;
        budget.charge(rows[j].size());
        for (int x : rows[j]) {
            int v=var_of(x);
            if (visible[v]) continue;
            visible[v]=1;
            for (unsigned k : occ[v]) {
                budget.charge(1+rows[k].size());
                for (int y : rows[k]) {
                    int w=var_of(y);
                    if (occ[w].empty() && !picked[w]) {
                        picked[w]=1;
                        order.push_back(w);
                    }
                }
                if (--pending[k]==1) queue.push_back(k);
            }
            break;
        }
    }
    for (int v : show)
        if (!picked[v]) order.push_back(v);
    std::reverse(order.begin(),order.end());
    return order;
}

// For each hidden variable v, accumulate the two sets of assignments
// that currently force each value. When their union covers all inputs,
// v must equal the positive forcing function on all feasible inputs.
// Exclude the overlap and remove exactly the clauses that forced v.
inline bool count(int n, const Clauses &input, const Clause &show, mpz_class &models,
                  uint64_t limit=default_work_limit, std::string *reason=nullptr,
                  uint64_t *used=nullptr) {
    auto decline=[&](const char *why) {
        if (reason) *reason=why;
        return false;
    };
    // A terminal at level zero can contribute 2^levels. A 128-bit
    // accumulator cannot represent the 128-level all-true count.
    if (show.empty() || show.size()>127) return decline("visible count outside 1..127");
    if (n<1 || n>10000 || input.size()>50000) return decline("input size limit");
    Budget budget(limit);
    struct Record {
        Budget &work;
        uint64_t *out;
        ~Record() { if (out) *out=work.used(); }
    } record{budget,used};
    Projection visible(n+1);
    for (int v:show) {
        if (v<=0 || v>n || visible[v]) return decline("invalid projection");
        visible[v]=1;
    }
    if (!first_round(n,input,visible,budget)) return decline("no first-round certificate");
    auto order = level_order(n,input,show,visible,budget);
    Bdd bdd(show.size(),1u<<20,budget);
    constexpr Ref unknown=UINT32_MAX;
    std::vector<Ref> values(n+1,unknown);
    for (size_t j=0;j<show.size();++j) values[order[j]]=bdd.variable(j);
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
            if (bdd.over()) return decline("BDD node limit");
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
        if (bdd.over()) return decline("BDD node limit");
        size_t k=0;
        for (size_t i=0;i<rows.size();++i) {
            int v=last[i];
            if (v<0 || (v && values[v]==unknown)) {
                if (k!=i) rows[k]=std::move(rows[i]);
                ++k;
            }
        }
        rows.resize(k);
        if (!progress && k) return decline("incomplete forcing");
    }
    residual.push_back({valid});
    if (!Join(bdd,budget).run(residual,models)) return decline("residual exceeds six roots or twelve rows");
    return true;
}
}
