// SPDX-License-Identifier: MIT
#include "../dispatch.hpp"
#include "color_canonical.hpp"

namespace Structural {
Result coloring(unsigned nv, const Clauses& clauses, Deadline deadline, std::string& detail) {
    namespace pc = GanakInt::color::pressure;
    detail.clear();
    if (std::chrono::steady_clock::now() >= deadline) return {};
    auto g = pc::infer(nv, clauses, true);
    if (!g) return {};
    pc::Statistics stats{};
    stats.deadline = deadline;
    detail = "list-coloring vertices " + std::to_string(g->n) +
        " labels " + std::to_string(g->colors);
    // Keep the hot search on machine words and check every product and sum.
    // Retry with GMP on overflow, charging both passes to the same budget.
    constexpr auto max_nodes = std::numeric_limits<pc::Word>::max();
    try {
        mpz_class answer;
        try {
            auto word = pc::compute(*g, stats, max_nodes, 3);
            mpz_import(answer.get_mpz_t(), 1, 1, sizeof(word), 0, 0, &word);
        } catch (const pc::Overflow&) {
            detail += " GMP";
            answer = pc::compute<mpz_class>(*g, stats, max_nodes, 3);
        }
        if (std::chrono::steady_clock::now() >= deadline) throw pc::Exhausted{};
        detail += " nodes " + std::to_string(stats.nodes);
        return answer;
    } catch (const pc::Exhausted&) {
        detail += " limit at " + std::to_string(stats.nodes) + " nodes";
        return {};
    }
}
}
