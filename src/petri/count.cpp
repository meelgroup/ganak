#include "count.hpp"
#include <arjun/arjun.h>
#include "gates.hpp"
#include "weighted_anchor.hpp"
#include "weighted_dp.hpp"
#if defined(__SIZEOF_INT128__)
#include "residual.hpp"
#endif
#include "transfer.hpp"

namespace Petri {
namespace {
namespace sc = GanakInt::setcover;
using Pair = std::array<mpq_class,2>;

std::optional<mpz_class> ordinary(const Problem& p,std::string& method) {
    sc::Budget budget;
    try {
        auto z = sc::solve(p,budget);
        method = "anchor";
        return z;
    } catch (const sc::Decline&) {}
#if defined(__SIZEOF_INT128__)
    if (p.n<=64 && p.q>=2 && p.q<=8) {
        sc::Budget residual;
        residual.left = 300000000;
        try {
            auto z = sc::factor::solve(p,residual);
            method = "residual";
            return z;
        } catch (const sc::Decline&) {}
    }
#endif
    auto z = transfer(p);
    if (z) method = "transfer";
    return z;
}

std::optional<mpq_class> evaluate(const Instance& in,std::string& method) {
    if (in.weights.empty()) {
        if (auto z=ordinary(in.p,method)) return mpq_class(*z);
        // Non-nested row masks need not admit the ordinary transfer order.
        // Reuse the arbitrary-mask sum-product engine with unit weights.
        if (in.p.n>21 && in.p.q>14) return {};
        Instance unit{in.p, std::vector<Pair>(in.p.n*in.p.q, Pair{1,1})};
        return weighted_dp(unit,method);
    }
    if (auto z=weighted_anchor(in)) {
        method="weighted-anchor";
        return z;
    }
    return weighted_dp(in,method);
}

// Connected components share only label names, never Boolean variables.
// Their row constraints and conflicts factor. In particular, each component
// can use a different label order when the original variables were shuffled.
std::optional<mpq_class> solve(const Instance& in,std::string& method) {
    const auto& p = in.p;
    std::vector<int> local(p.n,-1);
    mpq_class result = 1;
    for (int root=0;root<p.n;++root) if (local[root]<0) {
        std::vector<int> rows{root};
        local[root]=0;
        for (size_t i=0;i<rows.size();++i)
            for (int v:p.adj[rows[i]]) if (local[v]<0) {
                local[v]=int(rows.size());
                rows.push_back(v);
            }
        if (int(rows.size())==p.n) return evaluate(in,method);
        Instance block;
        block.p.n=int(rows.size());
        block.p.q=p.q;
        for (int v:rows) {
            block.p.eligible.push_back(p.eligible[v]);
            auto& nb = block.p.adj.emplace_back();
            for (int u:p.adj[v]) nb.push_back(local[u]);
            if (!in.weights.empty())
                block.weights.insert(block.weights.end(), in.weights.begin()+v*p.q,
                                     in.weights.begin()+(v+1)*p.q);
        }
        // An isolated row is a product of all choices minus the assignments
        // missing every eligible label. This also accounts for optional cells.
        if (block.p.n==1) {
            mpq_class all=1, missed=1;
            for (int j=0;j<p.q;++j) {
                const auto& pair=block.weights.empty() ? Pair{1,1} : block.weights[j];
                all *= pair[0]+pair[1];
                if (block.p.eligible[0]&sc::bit(j)) missed *= pair[0];
                else missed *= pair[0]+pair[1];
            }
            result *= all-missed;
        } else {
            std::string sub;
            auto z=evaluate(block,sub);
            if (!z) return {};
            result *= *z;
        }
    }
    method="components";
    return result;
}
}

std::optional<mpq_class> try_count(const ArjunNS::SimplifiedCNF& cnf, Stats& stats) {
    stats={};
    const uint32_t nv=cnf.nVars();
    const auto& source=cnf.get_clauses();
    if (!nv || nv>65536 || source.empty() || source.size()>1000000 ||
        cnf.get_projected() || cnf.get_num_quant_blocks() || !cnf.get_red_clauses().empty() ||
        cnf.get_sampl_vars().size()!=nv || cnf.get_opt_sampl_vars().size()!=nv)
        return {};
    try {
        size_t used=0;
        bool possible_gates=false;
        for (const auto& c:source) {
            if (c.empty() || c.size()>65 || (used+=c.size())>2100000) return {};
            possible_gates |= c.size()>2;
        }
        std::vector<std::vector<int>> clauses;
        clauses.reserve(source.size());
        for (const auto& c:source) {
            auto& row=clauses.emplace_back();
            row.reserve(c.size());
            for (auto lit:c) row.push_back((lit.sign() ? -1 : 1)*int(lit.var()+1));
        }
        auto enc=recognize(nv,clauses);
        if (!enc && !possible_gates) return {};
        std::vector<Pair> weights;
        std::vector<bool> neutral(nv,true);
        if (cnf.get_weighted()) {
            weights.resize(nv,Pair{1,1});
            size_t bits=0;
            for (const auto& [v,w]:cnf.get_weights()) {
                const auto* neg=dynamic_cast<const ArjunNS::FMpq*>(w.neg.get());
                const auto* pos=dynamic_cast<const ArjunNS::FMpq*>(w.pos.get());
                if (v>=nv || !neg || !pos) return {};
                weights[v]={neg->val,pos->val};
                for (const auto& a:weights[v]) {
                    bits+=mpz_sizeinbase(a.get_num_mpz_t(),2)+mpz_sizeinbase(a.get_den_mpz_t(),2);
                    if (bits>1000000) return {};
                }
                neutral[v]=neg->val==pos->val;
            }
        }
        mpq_class scale=1;
        if (!enc) {
            auto folded=fold_or_gates(nv,std::move(clauses),neutral);
            if (!folded) return {};
            stats.folded=folded->removed.size();
            if (!weights.empty()) for (int v:folded->removed) scale*=weights[v-1][0];
            enc=std::move(folded->encoding);
        }
        stats.layout=enc->layout;
        stats.rows=enc->p.n;
        stats.labels=enc->p.q;
        Instance in{std::move(enc->p),{}};
        if (!weights.empty()) {
            in.weights.reserve(enc->literals.size());
            for (int lit:enc->literals) {
                Pair pair=weights[std::abs(lit)-1];
                if (lit<0) std::swap(pair[0],pair[1]);
                in.weights.push_back(std::move(pair));
            }
        }
        if (auto z=solve(in,stats.method)) return mpq_class(*z*scale);
    } catch (const sc::Decline&) {
        // A structural or work limit is never a count of zero.
    } catch (const std::bad_alloc&) {}
    return {};
}
} // namespace Petri
