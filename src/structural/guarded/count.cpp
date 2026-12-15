// SPDX-License-Identifier: MIT
#include "../api.hpp"

#if defined(__SIZEOF_INT128__)
#include "greedy.hpp"
#include "moments.hpp"
#include "separator.hpp"
#include "incidence.hpp"
#include "orient.hpp"
#endif

namespace Structural {
Result witnesses(unsigned nv, const Clauses& clauses, Deadline deadline, std::string& detail) {
    detail.clear();
#if defined(__SIZEOF_INT128__)
    using namespace witness;
    if (!nv || nv>8192 || clauses.empty() || clauses.size()>150000) return {};
    const Clock timer{deadline};
    try {
        timer.check();
        const auto layout=generic::extract({nv,clauses},2,&timer);
        unsigned blocks=0;
        for (const auto& [_,part]:layout.parts) blocks+=!part.rows.empty();
        need(blocks>=2 && blocks<=32,"block limit");
        const auto shape=" rows "+std::to_string(layout.rows)+" blocks "+std::to_string(blocks);
        detail="recognized"+shape;
        timer.check();
        if (layout.rows<=128) {
            try {
                auto system=generic::decode(layout,timer);
                timer.check();
                if (system.independent==0) {
                    detail="local-unsat"+shape;
                    return mpz_class(0);
                }
                try {
                    auto z=mixed::solve(system,timer);
                    timer.check();
                    detail="joint-moments"+shape;
                    return z;
                } catch (const Unsupported&) { timer.check(); }
                if (system.types.size()==1) {
                    const auto &[hist,k]=*system.types.begin();
                    split::Counter solver(timer);
                    auto z=solver.run({k,system.rows,hist});
                    z*=system.independent;
                    timer.check();
                    detail="pivot-cover"+shape;
                    return z;
                }
            } catch (const Unsupported&) { timer.check(); }
        }
        // A wide private block can be much cheaper in the dual space of
        // small row sets. Try the original bounded solver before greedily
        // exploring private assignments. Preserve signs and all multiplicities.
        timer.check();
        std::string method;
        if (auto z=oriented_tables(nv,clauses.size(),layout,blocks,method)) {
            timer.check();
            detail=method+shape;
            return z;
        }
        // When local truth tables are too large, enumerate only supports
        // capable of reaching the necessary lower bound on uncovered rows.
        greedy::Counter solver(timer);
        auto z=solver.run(layout);
        timer.check();
        detail="greedy-cover"+shape;
        return z;
    } catch (const Unsupported& e) {
        if (!detail.empty()) detail+=" "+std::string(e.what());
    } catch (const std::bad_alloc&) {
        return {};
    }
    try {
        timer.check();
        return separator::solve({nv,clauses},timer,detail);
    } catch (const Unsupported&) {
        return {};
    } catch (const std::bad_alloc&) {
        return {};
    }
#else
    (void)nv; (void)clauses; (void)deadline;
#endif
    return {};
}
// This route is more general than the selector decoder. Give the
// cheaper parity and domain checks a chance before building integer tables.
Result incidence_count(unsigned nv, const Clauses& clauses, Deadline deadline, std::string& detail) {
#if defined(__SIZEOF_INT128__)
    using namespace witness;
    try {
        const Clock timer{deadline};
        timer.check();
        return incidence::solve({nv,clauses},timer,detail);
    } catch (const Unsupported&) { return {}; }
      catch (const std::bad_alloc&) { return {}; }
#else
    (void)nv; (void)clauses; (void)deadline; (void)detail;
    return {};
#endif
}
Result guarded(unsigned nv, const Clauses& clauses, Deadline deadline, std::string& detail) {
    if (auto z=witnesses(nv,clauses,deadline,detail)) return z;
    return incidence_count(nv,clauses,deadline,detail);
}
} // namespace Structural
