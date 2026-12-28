// SPDX-License-Identifier: MIT
#include "products.hpp"
#include "gates.hpp"
#include "simplify.hpp"
#include "../elimination/count.hpp"

#include <bit>
#include <bitset>
#include <map>

namespace GanakInt::circuit {
namespace {
constexpr unsigned max_variables = 8192;
struct Decline {};
struct DeepProduct : Decline {};
void require(bool ok) {
    if (!ok) throw Decline{};
}

struct Predicate {
    Clause args;
    uint64_t table;
    uint64_t mask() const {
        return UINT64_MAX >> (64 - (1u << args.size()));
    }
    void negate() { table ^= mask(); }
    Predicate project(unsigned subset) const {
        Predicate p{{}, 0};
        for (unsigned i = 0; i < args.size(); ++i)
            if ((subset >> i) & 1u) p.args.push_back(args[i]);
        for (auto rows = table; rows; rows &= rows - 1) {
            unsigned packed = 0, bit = 1;
            for (unsigned i = 0; i < args.size(); ++i)
                if ((subset >> i) & 1u) {
                    if ((std::countr_zero(rows) >> i) & 1) packed |= bit;
                    bit <<= 1;
                }
            p.table |= uint64_t(1) << packed;
        }
        return p;
    }
};
using Tasks = std::vector<Predicate>;

// A local table is contained in the product of its projections. Equality
// of their cardinalities is therefore a certificate of factorization.
bool split(const Predicate &p, Tasks &tasks, Budget &work) {
    unsigned n = unsigned(p.args.size());
    const unsigned all = (1u << n) - 1;
    for (unsigned i = 1; i < 1u << (n - 1); ++i) {
        work.charge(1 + 2 * n * (1u << n));
        auto a = p.project(i), b = p.project(all ^ i);
        if (std::popcount(a.table) * std::popcount(b.table) == std::popcount(p.table)) {
            tasks.push_back(std::move(a));
            tasks.push_back(std::move(b));
            return true;
        }
    }
    return false;
}

// A hidden input may have side constraints, or a definition through
// its fan-out. Inspect unused tests on determined values, the input
// and subcircuits fed only by those values and the input itself.
// If no row admits both input bits, add a total definition implied by
// the tests. On rows with neither bit choose zero: we keep *all* the
// tests, so these rows still cannot contribute.
bool synthesize(Circuit &c, Formula &f, const Projection &done, int v,
                std::vector<Gate> &ordered, Budget &work, bool transitive) {
    work.charge(4 * f.n + 2 * c.gates.size());
    Projection ready = done, live(f.n + 1);
    ready[v] = 1;
    for (const auto &g : c.gates) {
        if (done[g.output]) continue;
        work.charge(g.inputs.size());
        auto available = [&](int x) { return transitive ? bool(ready[x]) : done[x] || x == v; };
        if (std::all_of(g.inputs.begin(), g.inputs.end(), available)) ready[g.output] = 1;
    }
    Clause inputs;
    std::vector<const Gate *> mid;
    std::vector<unsigned> rows;
    uint64_t cost = 1;
    for (unsigned id : c.constraints) {
        const auto &row = f.clauses[id];
        bool ok = true, relevant = false;
        work.charge(1 + row.size());
        for (int l : row) {
            int x = var_of(l);
            if (!ready[x]) ok = false;
            if (!done[x]) relevant = true;
        }
        if (!ok || !relevant) continue;
        rows.push_back(id);
        cost += row.size();
        for (int l : row) live[var_of(l)] = 1;
    }
    if (rows.empty()) return false;
    for (auto it = c.gates.rbegin(); it != c.gates.rend(); ++it) {
        if (done[it->output] || !live[it->output]) continue;
        mid.push_back(&*it);
        const auto n = it->inputs.size();
        cost += it->is_and ? 1 + n : (1 + n) * (1u << n);
        work.charge(n);
        for (int x : it->inputs) live[x] = 1;
    }
    std::reverse(mid.begin(), mid.end());
    for (unsigned x = 1; x <= f.n; ++x)
        if (done[x] && live[x]) inputs.push_back(x);
    if (inputs.empty() || inputs.size() > 8) return false;
    const unsigned size = 1u << inputs.size();
    work.charge(f.n + size * (2 * cost + 2 * inputs.size() + 1));
    std::vector<uint64_t> vals(f.n + 1);
    Table table(table_words(inputs.size()));
    for (unsigned m = 0; m < size; ++m) {
        for (unsigned j = 0; j < inputs.size(); ++j) vals[inputs[j]] = (m >> j) & 1;
        unsigned admitted = 0;
        for (int bit = 0; bit <= 1; ++bit) {
            vals[v] = bit;
            for (const Gate *g : mid) vals[g->output] = g->evaluate(vals) & 1;
            if (std::all_of(rows.begin(), rows.end(), [&](unsigned id) {
                const auto &row = f.clauses[id];
                return std::any_of(row.begin(), row.end(), [&](int l) {
                    return int(vals[var_of(l)]) == (l > 0);
                });
            })) {
                if (++admitted == 2) return false;
                if (bit) table[m >> 6] |= uint64_t(1) << (m & 63);
            }
        }
    }
    Gate g{v, false, false, {}, inputs, table, {}};
    for (unsigned m = 0; m < size; ++m) {
        Clause row;
        for (unsigned j = 0; j < inputs.size(); ++j)
            row.push_back((m >> j) & 1 ? -inputs[j] : inputs[j]);
        row.push_back(table_bit(table, m) ? v : -v);
        g.clauses.push_back(uint32_t(f.clauses.size()));
        f.clauses.push_back(std::move(row));
    }
    ordered.push_back(std::move(g));
    return true;
}

// Some gates have four clauses with two different supports, for example
// selectors. Once all operands are determined, try the unused rows of
// each missing output together as an exact definition.
void finish(Circuit &c, Formula &f, const Projection &visible, Budget &work) {
    Clause missing;
    for (int x : c.leaves)
        if (!visible[x]) missing.push_back(x);
    if (missing.empty()) return;
    require(missing.size() <= 32);
    Projection done = visible;
    const auto &cs = c.formula->clauses;
    std::vector<Gate> ordered;
    bool transitive = false;
    while (true) {
        for (auto &g : c.gates) {
            work.charge(1 + g.inputs.size());
            if (!done[g.output] && std::all_of(g.inputs.begin(), g.inputs.end(), [&](int x) { return done[x]; })) {
                done[g.output] = 1;
                ordered.push_back(std::move(g));
            }
        }
        if (missing.empty()) break;
        bool progress = false;
        for (int v : missing) {
            std::vector<uint32_t> ids;
            for (auto id : c.constraints) {
                const auto &row = cs[id];
                work.charge(1 + row.size());
                bool has = false, ready = true;
                for (int l : row) {
                    if (var_of(l) == v) has = true;
                    else if (!done[var_of(l)]) ready = false;
                }
                if (ready && has) ids.push_back(id);
            }
            auto def = table_definition(cs, v, ids, work);
            if (!def) {
                if (synthesize(c, f, done, v, ordered, work, transitive)) {
                    done[v] = 1;
                    progress = true;
                }
                continue;
            }
            std::erase_if(c.constraints, [&](auto id) {
                return std::binary_search(ids.begin(), ids.end(), id);
            });
            done[v] = 1;
            ordered.push_back({v, false, false, {}, std::move(def->inputs), std::move(def->values), std::move(ids)});
            progress = true;
        }
        // A distant fan-out can add many variables to a local truth
        // table. Try immediate fan-out first, then widen only on a stall.
        if (!progress && !transitive) {
            transitive = true;
            continue;
        }
        require(progress);
        transitive = false;
        std::erase_if(missing, [&](int x) { return done[x]; });
    }
    std::erase_if(c.leaves, [&](int x) { return !visible[x]; });
    require(ordered.size() + c.leaves.size() == c.formula->n);
    c.gates = std::move(ordered);
    for (unsigned i = 0; i < c.gates.size(); ++i) c.gate_of[c.gates[i].output] = int(i);
}

class Products {
    const Circuit &c;
    Budget &work;
    const priced::Prices &prices;
    const unsigned n;
    std::vector<unsigned> volume;
    mpq_class total;
    unsigned terms = 0;
    const bool weighted;
    const unsigned threshold;
    const bool aggregate;
    std::map<std::pair<unsigned, Clauses>, mpz_class> coefficients;
    uint64_t retained = 0;

    // Unused definitions would recreate the wide cut. Each has exactly
    // one extension, so pin its unit-priced output instead.
    void sum(const Tasks &residual, bool subtract) {
        require(++terms <= (aggregate ? 4096u : 65536u));
        work.charge(n + c.gates.size() + residual.size());
        Projection live(n + 1);
        Formula f{n, {}};
        for (auto &p : residual) {
            for (int x : p.args) live[x] = 1;
            for (auto r = p.mask() ^ p.table; r; r &= r - 1) {
                work.charge(1 + p.args.size());
                require(f.clauses.size() < 32768);
                auto &row = f.clauses.emplace_back();
                for (unsigned i = 0; i < p.args.size(); ++i)
                    row.push_back((std::countr_zero(r) >> i) & 1 ? -p.args[i] : p.args[i]);
            }
        }
        for (auto it = c.gates.rbegin(); it != c.gates.rend(); ++it) {
            const Gate &g = *it;
            if (!live[g.output]) {
                f.clauses.push_back({g.output});
                continue;
            }
            for (int x : g.inputs) live[x] = 1;
            for (uint32_t id : g.clauses) {
                const auto &row = c.formula->clauses[id];
                work.charge(1 + row.size());
                f.clauses.push_back(row);
            }
        }
        unsigned free = 0;
        if (!weighted) {
            auto s = simplify(f, work);
            if (s.unsatisfiable) return;
            free = s.free;
            f = std::move(s.formula);
        }
        // Equivalent residuals can have opposite signs or different
        // powers of two from free inputs. Combine only literal-for-literal
        // matches (including the variable count), before doing any search.
        if (aggregate) {
            uint64_t size = 1 + f.clauses.size();
            for (const auto &row : f.clauses) size += row.size();
            work.charge(size * (1 + std::bit_width(coefficients.size())));
            auto [it, fresh] = coefficients.try_emplace(std::make_pair(f.n, std::move(f.clauses)), 0);
            if (fresh) {
                retained += size;
                require(retained <= 2'000'000);
            }
            it->second += mpz_class(subtract ? -1 : 1) << free;
            return;
        }
        mpq_class mass(1);
        if (f.n) {
            std::string detail;
            Projection mask(f.n + 1, 1);
            mask.at(0) = 0;
            priced::Prices units;
            if (!weighted) units.resize(f.n + 1, {priced::Price{1, 0}, priced::Price{1, 0}});
            auto z = priced::count(f.n, f.clauses, mask, weighted ? prices : units, work, detail);
            require(z.has_value());
            mass = z->total.real;
        }
        if (free) mass <<= free;
        if (subtract) total -= mass;
        else total += mass;
    }

    // For integer elimination, postpone unary tests to meet shared
    // fan-in in reverse topological order. Intersect tests on the same
    // coordinates. The streaming priced pass uses a cheaper stack order.
    Predicate take(Tasks &todo, Tasks &residual) {
        if (!aggregate) {
            Predicate p = std::move(todo.back());
            todo.pop_back();
            return p;
        }
        auto rank = [&](const Predicate &p) { return p.args.size() == 1 ? c.gate_of[p.args[0]] : int(n); };
        work.charge(1 + todo.size() * 3 + residual.size());
        auto it = std::max_element(todo.begin(), todo.end(),
                                  [&](const auto &a, const auto &b) { return rank(a) < rank(b); });
        Predicate p = std::move(*it);
        todo.erase(it);
        for (auto *tasks : {&todo, &residual}) {
            std::erase_if(*tasks, [&](const auto &other) {
                if (p.args != other.args) return false;
                p.table &= other.table;
                return true;
            });
        }
        return p;
    }

    // When the complement factors as P, use 1 - P. The first recursive call
    // omits the predicate, the second uses its complementary factors.
    void expand(Tasks todo, Tasks residual, bool subtract, unsigned depth) {
        // Only tests present in the *current* product are facts. Forget a
        // pin before expanding it: in 1-P neither term asserts the pin.
        if (aggregate) work.charge(n + todo.size() + residual.size());
        Projection pins(aggregate ? n + 1 : 0);
        auto learn = [&](const Predicate &p) {
            if (!aggregate || p.args.size() != 1 || p.table == 3) return true;
            auto &known = pins[p.args[0]];
            if (!p.table || (known && known != p.table)) return false;
            known = uint8_t(p.table);
            return true;
        };
        if (aggregate) {
            for (const auto &p : todo) if (!learn(p)) return;
            for (const auto &p : residual) if (!learn(p)) return;
        }
        auto pair_ok = [&]() { return learn(todo.back()) && learn(todo[todo.size() - 2]); };
        while (!todo.empty()) {
            require(todo.size() + residual.size() <= 32768);
            work.charge();
            Predicate p = take(todo, residual);
            if (!p.table) return;
            if (p.table == p.mask()) continue;
            Predicate q = p;
            if (p.args.size() == 1) {
                const int v = p.args[0], k = c.gate_of[v];
                if (k < 0 || c.gates[k].inputs.size() > 6) {
                    residual.push_back(std::move(p));
                    continue;
                }
                if (aggregate) pins[v] = 0;
                const auto &g = c.gates[k];
                q.args = g.inputs;
                if (g.is_and) {
                    unsigned row = 0;
                    for (int x : g.literals)
                        if (x > 0) row |= 1u << (std::find(q.args.begin(), q.args.end(), x) - q.args.begin());
                    q.table = uint64_t(1) << row;
                    if (g.negated) q.negate();
                } else q.table = g.table.front() & q.mask();
                if (p.table == 1) q.negate();
            }
            require(!q.args.empty());
            if (split(q, todo, work)) {
                if (!pair_ok()) return;
                continue;
            }
            unsigned size = 0;
            for (int x : p.args) size += volume[x];
            if (size >= threshold) {
                q.negate();
                const auto base = todo.size();
                if (split(q, todo, work)) {
                    if (++depth > (aggregate ? 64u : 32u)) throw DeepProduct{};
                    work.charge(todo.size() + residual.size());
                    expand(Tasks(todo.begin(), todo.begin() + base), residual, subtract, depth);
                    if (!pair_ok()) return;
                    subtract = !subtract;
                    continue;
                }
            }
            if (!learn(p)) return;
            residual.push_back(std::move(p));
        }
        sum(residual, subtract);
    }

public:
    Products(const Circuit &g, Budget &b, const priced::Prices &p, bool w, unsigned cutoff, bool h)
        : c(g), work(b), prices(p), n(c.formula->n), volume(n + 1, 1), weighted(w), threshold(cutoff), aggregate(h) {}
    mpq_class run(std::string &detail, bool distinct = false) {
        // Count input occurrences in the expression tree, saturating at
        // the largest cutoff. On excessively deep expansions use the
        // costlier distinct support instead, to discount heavy sharing.
        if (distinct) {
            constexpr auto words = max_variables / 64;
            work.charge((n + 1) * words);
            std::vector<std::bitset<max_variables>> sets(n + 1);
            for (int x : c.leaves) sets[x].set(x - 1);
            for (auto &g : c.gates) {
                work.charge((1 + g.inputs.size()) * words);
                for (int x : g.inputs) sets[g.output] |= sets[x];
                volume[g.output] = unsigned(sets[g.output].count());
            }
        } else {
            for (auto &g : c.gates) {
                work.charge(1 + g.inputs.size());
                unsigned v = 0;
                for (int x : g.inputs) v += volume[x];
                volume[g.output] = std::min(v, 1024u);
            }
        }
        // Factor shared literals before distributing rows: the common
        // disjunction either holds, or every remaining row must hold.
        Clause common;
        if (c.constraints.size() >= 2 && aggregate) {
            common = c.formula->clauses[c.constraints.front()];
            require(common.size() <= 6);
            for (auto id : c.constraints) {
                const auto &row = c.formula->clauses[id];
                require(row.size() <= 6);
                std::erase_if(common, [&](int l) { return std::find(row.begin(), row.end(), l) == row.end(); });
            }
        }
        std::map<Clause, uint64_t> forbidden;
        for (auto id : c.constraints) {
            auto row = c.formula->clauses[id];
            require(row.size() <= 6);
            std::erase_if(row, [&](int l) { return std::find(common.begin(), common.end(), l) != common.end(); });
            auto point = forbidden_point(row);
            require(point.has_value());
            forbidden[row] |= uint64_t(1) << *point;
        }
        Tasks constraints;
        for (auto &[row, points] : forbidden) {
            constraints.push_back({row, points});
            constraints.back().negate();
        }
        if (!common.empty()) {
            auto point = forbidden_point(common);
            require(point.has_value());
            Predicate guard{common, uint64_t(1) << *point};
            constraints.push_back(guard);
            guard.negate();
            expand({guard}, {}, false, 0);
        }
        expand(std::move(constraints), {}, false, 0);
        unsigned searches = 0;
        for (const auto &[key, coeff] : coefficients) {
            if (coeff == 0) continue;
            const auto &[vars, rows] = key;
            if (!vars) {
                total += coeff;
                continue;
            }
            require(++searches <= 64);
            std::string ignored;
            auto z = elimination::count(vars, rows, work, ignored, elimination::Branching::reduction);
            require(z.has_value());
            total += coeff * *z;
        }
        detail = "signed products " + std::to_string(terms) + " terms";
        if (aggregate) detail += ", " + std::to_string(searches) + " residual searches";
        require(total >= 0 && (weighted || total.get_den() == 1));
        return total;
    }
};
}

std::optional<mpq_class> count_products(unsigned n, const Clauses &rows, const Projection &visible,
                                        const priced::Prices *prices, Budget &work, std::string &detail) try {
    detail = "input limits";
    require(n && n <= max_variables && rows.size() <= 32768 && visible.size() == n + 1);
    require(!visible.front() && std::all_of(visible.begin(), visible.end(), [](auto x) { return x <= 1; }));
    work.charge(n + rows.size());
    size_t volume = 0;
    for (const auto &row : rows) {
        volume += row.size();
        require(volume <= 200000);
        work.charge(row.size());
        for (int l : row) require(l && l >= -int(n) && l <= int(n));
    }
    Projection mask = visible;
    Clause image;
    auto s = simplify({n, rows}, work, &mask, prices ? &image : nullptr);
    require(!s.unsatisfiable && s.formula.n);
    detail = "gate recovery";
    auto c = recover_gates(s.formula, work, &mask);
    require(c.constraints.size() <= 64 && !c.gates.empty());
    finish(c, s.formula, mask, work);
    detail = "unsupported prices";
    priced::Prices weights;
    if (prices) {
        require(prices->size() == n + 1 && s.free == 0);
        weights.resize(s.formula.n + 1, {priced::Price{1, 0}, priced::Price{1, 0}});
        uint64_t bits = 0;
        for (unsigned x = 1; x <= n; ++x) {
            const int v = image[x];
            for (unsigned bit = 0; bit < 2; ++bit) {
                const auto &p = (*prices)[x][bit];
                require(p.imag == 0 && p.real > 0 && p.real.get_den() > 0);
                if (p.real == 1) continue;
                require(visible[x] && v);
                auto size = mpz_sizeinbase(p.real.get_num_mpz_t(), 2) + mpz_sizeinbase(p.real.get_den_mpz_t(), 2);
                require(size <= 16384);
                bits += size;
                require(bits <= (1u << 20));
                work.charge(1 + (1 + size / 64) * (1 + bits / 64));
                weights[var_of(v)][bit ^ (v < 0)].real *= p.real;
            }
        }
    }
    detail = "product or residual limit";
    // A large cutoff preserves more shared gates. Try inexpensive
    // residuals, finer cuts, then give any remaining work to the coarse
    // integer search. Each attempt starts with a fresh accumulator.
    struct Pass { unsigned cutoff; bool aggregate; uint64_t cap; };
    static constexpr Pass passes[] = {
        {1024, true, 24'000'000},
        {1024, false, 24'000'000},
        {64, false, 256'000'000},
        {256, true, 512'000'000},
        {1024, true, UINT64_MAX},
    };
    for (auto [cutoff, aggregate, cap] : passes) {
        if (prices && aggregate) continue;
        const auto limit = std::min(work.remaining(), cap);
        if (!limit) break;
        try {
            mpq_class z = work.limited(limit, [&](Budget &b) {
                auto run = [&](bool distinct) {
                    return Products(c, b, weights, prices != nullptr, cutoff, aggregate).run(detail, distinct);
                };
                try {
                    return run(false);
                } catch (const DeepProduct &) {
                    if (cap != UINT64_MAX) throw;
                    return run(true);
                }
            });
            z <<= s.free;
            return z;
        } catch (const Decline &) {
        } catch (const OutOfBudget &) {
        }
    }
    return {};
} catch (const Decline &) {
    return {};
} catch (const OutOfBudget &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}

} // namespace GanakInt::circuit
