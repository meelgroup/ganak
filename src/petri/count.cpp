#include "count.hpp"
#include <arjun/arjun.h>
#include "recognize.hpp"
#include "frontier.hpp"
#include "../structural/shared_support.hpp"
#include "weighted_anchor.hpp"
#include "weighted_dp.hpp"
#include "row_elimination.hpp"
#include "transfer.hpp"

namespace Petri {
namespace {
namespace sc = GanakInt::setcover;
using Pair = std::array<mpq_class, 2>;

// Use the same row tables for both number systems. Supplying unit weights
// preserves every optional Boolean choice, including the inactive ones.
std::optional<mpq_class> evaluate(const Instance& in, std::string& method, Deadline end) {
    const bool ordinary = in.weights.empty();
    if (ordinary) {
        sc::Budget budget{.end = end};
        try {
            auto z = sc::solve(in.p, budget);
            method = "anchor";
            return mpq_class(z);
        } catch (const sc::Decline&) {
        }
    } else if (auto z = weighted_anchor(in, end)) {
        method = "weighted-anchor";
        return z;
    }
    if (expired(end)) return {};
    auto unit = [&]() { return Instance{in.p, std::vector<Pair>(in.p.n * in.p.q, Pair{1, 1})}; };
    if (in.p.n <= 64 && in.p.q >= 2 && in.p.q <= 8) {
        const auto stop = std::min(end, std::chrono::steady_clock::now() + std::chrono::seconds(60));
        auto z = ordinary ? row_elimination::solve(unit(), method, stop)
                          : row_elimination::solve(in, method, stop);
        if (z) return z;
    }
    if (expired(end)) return {};
    if (!ordinary) return weighted_dp(in, method, end);
    if (auto z = transfer(in.p, end)) {
        method = "transfer";
        return mpq_class(*z);
    }
    if (expired(end) || (in.p.n > 21 && in.p.q > 14)) return {};
    return weighted_dp(unit(), method, end);
}

// Connected components share only label names, never Boolean variables.
// Their row constraints and conflicts factor. In particular, each component
// can use a different label order when the original variables were shuffled.
std::optional<mpq_class> solve(const Instance& in, std::string& method, Deadline end = Deadline::max()) {
    const auto& p = in.p;
    std::vector<int> local(p.n, -1);
    mpq_class result = 1;
    for (int root = 0; root < p.n; ++root)
        if (local[root] < 0) {
            if (expired(end)) return {};
            std::vector<int> rows{root};
            local[root] = 0;
            for (size_t i = 0; i < rows.size(); ++i)
                for (int v : p.adj[rows[i]])
                    if (local[v] < 0) {
                        local[v] = int(rows.size());
                        rows.push_back(v);
                    }
            if (int(rows.size()) == p.n) {
                auto z = evaluate(in, method, end);
                if (expired(end)) return {};
                return z;
            }
            Instance block;
            block.p.n = int(rows.size());
            block.p.q = p.q;
            for (int v : rows) {
                block.p.eligible.push_back(p.eligible[v]);
                auto& nb = block.p.adj.emplace_back();
                for (int u : p.adj[v]) nb.push_back(local[u]);
                if (!in.weights.empty())
                    block.weights.insert(block.weights.end(), in.weights.begin() + v * p.q,
                                         in.weights.begin() + (v + 1) * p.q);
            }
            // An isolated row is a product of all choices minus the assignments
            // missing every eligible label. This also accounts for optional cells.
            if (block.p.n == 1) {
                mpq_class all = 1, missed = 1;
                for (int j = 0; j < p.q; ++j) {
                    const auto& pair = block.weights.empty() ? Pair{1, 1} : block.weights[j];
                    all *= pair[0] + pair[1];
                    if (block.p.eligible[0] & sc::bit(j))
                        missed *= pair[0];
                    else
                        missed *= pair[0] + pair[1];
                }
                result *= all - missed;
            } else {
                std::string sub;
                auto z = evaluate(block, sub, end);
                if (!z) return {};
                result *= *z;
            }
        }
    if (expired(end)) return {};
    method = "components";
    return result;
}
} // namespace

Structural::Result count_component(unsigned n, const Structural::Clauses& rows, Structural::Deadline end,
                                   std::string& detail) {
    using Clock = std::chrono::steady_clock;
    if (!n || n > 65536 || rows.empty() || Clock::now() >= end) return {};
    // The component came from the validated ordinary snapshot, never a
    // weighted or projected formula. Its eligibility and conflict sets
    // still require a complete local certificate.
    for (const auto& row : rows)
        if (row.empty() || row.size() > 65) return {};
    try {
        auto encoding = recognize(n, rows, end);
        if (!encoding || Clock::now() >= end) return {};
        Instance block{std::move(encoding->p), {}};
        auto z = solve(block, detail, end);
        if (!z || z->get_den() != 1 || Clock::now() >= end) return {};
        return z->get_num();
    } catch (const sc::Decline&) {
        return {};
    } catch (const std::bad_alloc&) {
        return {};
    }
}

static std::optional<mpq_class> count_impl(const ArjunNS::SimplifiedCNF& cnf,
                                           const Structural::RootFormula& input, Stats& stats,
                                           Deadline end) {
    if (!input.supports_sets() || input.variables() != cnf.nVars() ||
        input.weighted() != cnf.get_weighted())
        return {};
    const auto nv = input.variables();
    const auto used = input.literals();
    const bool possible_gates = input.width() > 2;
    const auto& clauses = input.rows();
    size_t steps = 0;
    try {
        auto enc = recognize(nv, clauses, end);
        sc::check_time(end);
        if (!enc && !possible_gates && nv > 16384) return {};
        std::vector<Pair> weights;
        if (cnf.get_weighted()) {
            weights.resize(nv, Pair{1, 1});
            size_t bits = 0;
            for (const auto& [v, w] : cnf.get_weights()) {
                if (!(++steps & 255)) sc::check_time(end);
                const auto* neg = dynamic_cast<const ArjunNS::FMpq*>(w.neg.get());
                const auto* pos = dynamic_cast<const ArjunNS::FMpq*>(w.pos.get());
                if (v >= nv || !neg || !pos) return {};
                weights[v] = {neg->val, pos->val};
                for (const auto& a : weights[v]) {
                    bits += mpz_sizeinbase(a.get_num_mpz_t(), 2) + mpz_sizeinbase(a.get_den_mpz_t(), 2);
                    if (bits > 1000000) return {};
                }
            }
        }
        mpq_class scale = 1;
        // The layout is unknown. A signed chain, a free choice or any
        // certified deterministic wire can conceal an otherwise regular
        // relation. Keep the unmodified input available after a decline.
        if (!enc && nv <= 32768 && used <= 720000) {
            namespace rw = Structural::rewrite;
            try {
                // Keep the old deadline for the original intake range. Give
                // newly admitted larger inputs the same time per occurrence.
                auto millis = std::max<size_t>(650, 650 * used / 360000);
                rw::Limit limit{std::min(end, rw::Clock::now() + std::chrono::milliseconds(millis)),
                                4800000 + 2 * used};
                rw::Formula f{nv, clauses, weights};
                unsigned shared = 0;
                auto attempt = [&]() {
                    if (rw::Clock::now() >= limit.end) throw rw::Stop{};
                    if (!f.n || f.cs.empty()) return false;
                    auto hit = recognize(f.n, f.cs, limit.end);
                    if (!hit) return false;
                    stats.folded = f.determined;
                    hit->layout += " rewrite aliases=" + std::to_string(f.merged) +
                                   " free=" + std::to_string(f.unused) +
                                   " strengthened=" + std::to_string(f.strengthened);
                    if (shared) hit->layout += " shared=" + std::to_string(shared);
                    scale = std::move(f.scale);
                    weights = std::move(f.weights);
                    enc = std::move(hit);
                    return true;
                };
                // Prove simultaneous substitutions before expanding individual
                // outputs by resolution, which can duplicate long guards.
                // Coalescing controls can expose a previously hidden proof.
                // Conversely, substitution can leave complementary guards.
                for (int round = 0; round < 3 && f.n; ++round) {
                    const bool outputs = rw::shared_support(f, limit, 65);
                    if (outputs) {
                        shared = f.determined;
                        if (attempt()) break;
                    }
                    const bool controls = rw::coalesce_guards(f, limit);
                    if (f.compact() && attempt()) break;
                    const bool aliases = f.merge();
                    if ((controls || aliases) && attempt()) break;
                    if (!(outputs || controls || aliases)) break;
                }
                if (!enc) rw::deduplicate(f.cs);
                for (int pass = 0; !enc && pass < 8 && f.n; ++pass) {
                    bool change = pass == 0 && f.cs.size() != clauses.size();
                    if (pass == 0 && rw::coalesce(f.cs, limit)) {
                        ++f.strengthened;
                        change = true;
                    }
                    if (f.merge()) change = true;
                    if (f.compact()) change = true;
                    if (change && attempt()) break;
                    // Elimination precedes strengthening so that auxiliaries
                    // remain visible even if their outputs are asserted.
                    if (f.eliminate(limit, 65)) {
                        if (attempt()) break;
                        continue;
                    }
                    if (!rw::strengthen(f.n, f.cs, limit)) break;
                    ++f.strengthened;
                    if (attempt()) break;
                }
            } catch (const rw::Stop&) {
            } catch (const rw::Unsat&) {
                // A failed layout search is never reported as a Petri count.
            }
        }
        // Formula-wide fallback after a failed structural rewrite. The
        // working clauses and weights still describe the original CNF.
        if (!enc && nv >= 32) {
            if (auto z = frontier_count(nv, clauses, weights, end)) {
                stats.method = "frontier";
                stats.layout = "signed width=" + std::to_string(z->width) +
                               " indicators=" + std::to_string(z->auxiliaries) +
                               " peak=" + std::to_string(z->peak) +
                               " visited=" + std::to_string(z->visited);
                return z->value;
            }
#if defined(__SIZEOF_INT128__)
            if (!weights.empty()) {
                const auto stop =
                    std::min(end, std::chrono::steady_clock::now() + std::chrono::milliseconds(100));
                if (auto z = weighted_incidence(nv, clauses, weights, stop, stats.layout)) {
                    stats.method = "weighted-incidence";
                    return z;
                }
            }
#endif
        }
        if (!enc || expired(end)) return {};
        sc::check_time(end);
        stats.layout = enc->layout;
        stats.rows = enc->p.n;
        stats.labels = enc->p.q;
        Instance in{std::move(enc->p), {}};
        if (!weights.empty()) {
            in.weights.reserve(enc->literals.size());
            for (int lit : enc->literals) {
                if (!(++steps & 255)) sc::check_time(end);
                Pair pair = weights[std::abs(lit) - 1];
                if (lit < 0) std::swap(pair[0], pair[1]);
                in.weights.push_back(std::move(pair));
            }
        }
        if (auto z = solve(in, stats.method, end)) {
            *z *= scale;
            sc::check_time(end);
            return z;
        }
    } catch (const sc::Decline&) {
        // A structural or work limit is never a count of zero.
    } catch (const std::bad_alloc&) {
    }
    return {};
}

// Check after local clause and table storage has also been released.
// An expired attempt never contributes a factor to another component.
std::optional<mpq_class> try_count(const ArjunNS::SimplifiedCNF& cnf,
                                   const Structural::RootFormula& input, Stats& stats, Deadline end) {
    stats = {};
    if (expired(end)) return {};
    auto z = count_impl(cnf, input, stats, end);
    if (expired(end)) {
        stats = {};
        return {};
    }
    return z;
}
} // namespace Petri
