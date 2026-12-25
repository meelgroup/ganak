// SPDX-License-Identifier: MIT
#include "anchor.hpp"
#include "decode.hpp"
#include "transfer.hpp"

namespace GanakInt::relations {

std::optional<mpz_class> count(unsigned n, const circuit::Clauses& rows,
                               circuit::Budget& budget, std::string& detail) {
    detail = "no verified label decomposition";
    if (!within_limits(n, rows.size())) return {};
    using namespace GanakInt::relations::detail;
    Work w{budget, 80'000'000};
    try {
        const auto p = Incidence(n, rows, w).decode(w);
        detail = "unsupported label structure or local limit";
        if (p.q <= Transfer::limit && p.m == p.q*p.q) {
            try {
                Work trial{budget, 400'000'000};
                auto value = Transfer(p, trial).count();
                detail = "partition transfer order=" + std::to_string(p.q);
                return value;
            } catch (const Miss&) {}
        }
        Anchors anchor(p, w);
        auto value = Search{p, anchor, w}.run();
        detail = "label subsets rows=" + std::to_string(p.m) + " labels=" + std::to_string(p.q);
        return value;
    } catch (const ContradictoryUnits&) {
        detail = "contradictory units";
        return mpz_class(0);
    } catch (const Miss&) { return {}; }
}

} // namespace GanakInt::relations
