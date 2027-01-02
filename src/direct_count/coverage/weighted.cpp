// SPDX-License-Identifier: MIT
#include "count.hpp"
#if defined(__SIZEOF_INT128__)
#include "weighted.hpp"
#include "domains.hpp"
#endif

#include <sstream>

namespace GanakInt::coverage {
#if defined(__SIZEOF_INT128__)
namespace weighted {
namespace {
using Integers = std::vector<std::array<Z, 2>>; // per variable: false, true
constexpr uint64_t preparation_work = 2'000'000'000;

bool plain(const Integers &w, unsigned v) { return w[v][0] == 1 && w[v][1] == 1; }

// Weighted masses of the private assignments of one part by support.
std::map<Mask, Z> masses(const Part &p, const Integers &w, bool wide, unsigned rows, Budget &budget,
                         uint64_t &cost) {
    std::map<Mask, Z> out;
    const bool priced = std::any_of(p.members.begin(), p.members.end(), [&](unsigned v) { return !plain(w, v); });
    if (!priced) {
        Histogram h;
        if (wide && !p.rows.empty())
            h = domains::Table(domains::compile(p, rows, budget), budget).histogram();
        else
            h = enumerate(p, budget, cost);
        for (const auto &[s, n] : h)
            out[s] = as_mpz(n);
        return out;
    }
    const unsigned n = p.variables;
    need(n <= max_private_variables, "weighted private width");
    const unsigned count = 1u << n, low = std::min(n, 12u);
    uint64_t bits = n;
    for (auto v : p.members)
        bits += std::max(mpz_sizeinbase(w[v][0].get_mpz_t(), 2), mpz_sizeinbase(w[v][1].get_mpz_t(), 2));
    // Include the histogram and its copy in the block map.
    need(bits * std::min(count, 250064u) <= (1ULL << 29), "histogram storage");
    budget.charge(uint64_t(count) * ((bits + 63) / 64));
    uint64_t work = uint64_t(count) * (2 + p.rows.size());
    for (const auto &g : p.guards)
        work += uint64_t(1 + g.terms.size()) * ((count + 63) / 64);
    need(work <= cost, "private work cap");
    cost -= work;
    budget.charge(work);
    // Products of the literal weights of the low and of the high columns.
    std::vector<Z> lo(1u << low, 1), hi(1u << (n - low), 1);
    for (unsigned i = 0; i < n; i++) {
        auto &table = i < low ? lo : hi;
        const unsigned bit = 1u << (i < low ? i : i - low);
        const auto &weight = w[p.members[i]];
        for (unsigned x = 0; x < table.size(); x++)
            table[x] *= weight[(x & bit) != 0];
    }
    std::vector<uint64_t> active(p.rows.size());
    for (unsigned base = 0; base < count; base += 64) {
        need(out.size() <= 250000, "support count");
        uint64_t valid = truth::valid(n);
        std::fill(active.begin(), active.end(), valid);
        for (const auto &g : p.guards) {
            const uint64_t sat = truth::clause(g.terms, base);
            if (g.active == -1)
                valid &= sat;
            else
                active[g.active] &= sat;
            if (!valid)
                break;
        }
        for (; valid; valid &= valid - 1) {
            const uint64_t bit = valid & -valid;
            const unsigned x = base + std::countr_zero(bit);
            Mask s = 0;
            for (unsigned j = 0; j < p.rows.size(); j++)
                if (active[j] & bit)
                    s |= Mask(1) << p.rows[j];
            mpz_addmul(out[s].get_mpz_t(), lo[x & ((1u << low) - 1)].get_mpz_t(), hi[x >> low].get_mpz_t());
        }
    }
    for (auto it = out.begin(); it != out.end();)
        it = it->second == 0 ? out.erase(it) : std::next(it);
    return out;
}

System build(const Layout &layout, const Integers &w, Budget &budget) {
    System sys;
    sys.rows = layout.rows;
    uint64_t remaining = 250'000'000;
    for (const auto &[id, part] : layout.parts) {
        auto mass = masses(part, w, layout.wide, layout.rows, budget, remaining);
        if (part.rows.empty()) {
            sys.independent *= mass.empty() ? Z(0) : mass.begin()->second;
            continue;
        }
        Block block;
        block.factor.resize(layout.rows);
        for (size_t i = 0; i < part.rows.size(); i++) {
            const int lit = part.names[i];
            const auto &weight = w[std::abs(lit)];
            const Z &on = weight[lit > 0], &off = weight[lit < 0];
            block.factor[part.rows[i]] = {off, off + on};
        }
        block.mass.assign(mass.begin(), mass.end());
        ++sys.types[std::move(block)];
    }
    return sys;
}
} // namespace

std::optional<Answer> count(unsigned n, const circuit::Clauses &rows, const Weights &weights,
                            circuit::Budget &budget, std::string &detail, bool portable) try {
    detail.clear();
    if (!budget.remaining() || !n || n > max_variables || rows.empty() || rows.size() > max_clauses ||
        weights.size() != n + 1)
        return {};
    size_t volume = 0;
    for (const auto &row : rows)
        if (row.size() > 128 || (volume += row.size()) > 2'000'000)
            return {};
    // Scale the two weights of each variable to integers.
    uint64_t bits = n;
    for (const auto &pair : weights) {
        for (const auto &q : {&pair[0], &pair[1]}) {
            bits += mpz_sizeinbase(q->get_num_mpz_t(), 2) + mpz_sizeinbase(q->get_den_mpz_t(), 2);
            if (bits > 32768) return {};
        }
    }
    budget.charge(bits * ((bits + 63) / 64));
    Integers scaled(n + 1, {Z(1), Z(1)});
    Z denominator = 1;
    bool positive = true, nonnegative = true;
    for (unsigned v = 1; v <= n; v++) {
        const auto &[off, on] = weights[v];
        positive &= sgn(off) > 0 && sgn(on) > 0;
        nonnegative &= sgn(off) >= 0 && sgn(on) >= 0;
        if (off == 1 && on == 1)
            continue;
        Z common;
        mpz_lcm(common.get_mpz_t(), off.get_den_mpz_t(), on.get_den_mpz_t());
        scaled[v] = {Z(off.get_num() * (common / off.get_den())), Z(on.get_num() * (common / on.get_den()))};
        denominator *= common;
    }
    const CNF cnf(n, rows, budget);
    if (cnf.selectors.empty())
        detail = "no selector rows";
    for (const Cut &cut : cnf.selectors) {
        try {
            // Reading the blocks is bounded apart from the sum itself, so
            // that a wide or irregular input is declined early.
            auto sys = budget.limited(preparation_work, [&](Budget &work) {
                const auto layout = separate(cnf, cut, RowKind::Selector, work);
                need(layout.blocks >= 1 && layout.blocks <= 32, "block count");
                return build(layout, scaled, work);
            });
            sys.nonnegative = nonnegative;
            Report report;
            auto describe = [&] {
                std::ostringstream text;
                text << "row subsets: rows " << report.rows << " groups " << report.groups << " blocks "
                     << report.blocks << " types " << report.types << " degree " << report.degree << " split "
                     << report.left << "+" << report.right << "|" << report.separator << " primes " << report.primes
                     << " estimate " << report.work;
                return text.str();
            };
            Z numerator;
            try {
                numerator = solve(sys, budget, report, portable);
            } catch (const Unsupported &why) {
                throw Unsupported(std::string(why.what()) + ", " + describe());
            }
            // A zero total proves infeasibility only when no weight can cancel or vanish.
            need(numerator != 0 || positive, "zero mass");
            detail = describe();
            Answer answer;
            answer.total = mpq_class(numerator, denominator);
            answer.total.canonicalize();
            answer.feasible = numerator != 0;
            return answer;
        } catch (const Unsupported &why) {
            detail = why.what();
        }
    }
    return {};
} catch (const Unsupported &why) {
    detail = why.what();
    return {};
}
} // namespace weighted
#else
namespace weighted {
std::optional<Answer> count(unsigned, const circuit::Clauses &, const Weights &, circuit::Budget &,
                            std::string &detail, bool) {
    detail.clear();
    return {};
}
} // namespace weighted
#endif
} // namespace GanakInt::coverage
