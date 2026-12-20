// SPDX-License-Identifier: MIT
#include "count.hpp"
#include "../circuit/gates.hpp"

#include <algorithm>
#include <functional>
#include <new>
#include <queue>
#include <set>
#include <utility>

namespace GanakInt::priced {
namespace {

using circuit::Budget;
using circuit::Clause;
using circuit::Clauses;
using circuit::Projection;
using circuit::var_of;
using Scope = std::vector<unsigned>;
using Prices = std::vector<std::array<Price, 2>>;

struct Unsupported {};
void require(bool condition) {
    if (!condition)
        throw Unsupported{};
}

// Use mathematical bit counts and fixed 64-bit units even on a different
// GMP build. In particular no plan depends on sizeof(mp_limb_t).
uint64_t bits(const mpz_class &v) { return mpz_sizeinbase(v.get_mpz_t(), 2); }
uint64_t words(uint64_t length) { return (length + 63) / 64; }

struct Gaussian {
    mpz_class real, imag;

    bool operator==(const Gaussian &) const = default;
    uint64_t length() const { return std::max(bits(real), bits(imag)); }
    void multiply(const Gaussian &b) {
        if (b.imag == 0) {
            if (b.real != 1) {
                real *= b.real;
                imag *= b.real;
            }
        } else {
            mpz_class r = real * b.real - imag * b.imag;
            imag = real * b.imag + imag * b.real;
            real.swap(r);
        }
    }
};

// The two coordinates and both polarities of one variable share a
// denominator. Every visible tuple pays that denominator exactly once.
// A hidden tuple never contributes a price or a multiplicity.
struct Scaled {
    std::vector<std::array<Gaussian, 2>> pairs;
    mpz_class divisor = 1;

    Scaled(const Projection &visible, const Prices &prices, Budget &budget) : pairs(prices.size()) {
        uint64_t volume = 0;
        for (size_t i = 1; i < prices.size(); ++i) {
            require(visible[i] <= 1);
            mpz_class d = 1;
            for (const auto &p : prices[i]) {
                for (const auto *x : {&p.real, &p.imag}) {
                    require(x->get_den() > 0);
                    const auto size = bits(x->get_num()) + bits(x->get_den());
                    require(size <= 16384);
                    volume += size;
                    require(volume <= 1u << 20);
                    budget.charge(4 + words(size) * words(size));
                    if (x->get_den() != 1)
                        mpz_lcm(d.get_mpz_t(), d.get_mpz_t(), x->get_den_mpz_t());
                }
            }
            if (!visible[i]) {
                for (const auto &p : prices[i])
                    require(p.real.get_num() == p.real.get_den() && p.imag.get_num() == 0);
                pairs[i] = {Gaussian{1, 0}, Gaussian{1, 0}};
                continue;
            }
            if (d != 1) {
                budget.charge(words(bits(d)) * words(bits(divisor)));
                divisor *= d;
            }
            auto scale = [&](const mpq_class &x) -> mpz_class {
                return x.get_num() * (d / x.get_den());
            };
            for (unsigned b = 0; b < 2; ++b) {
                const auto &p = prices[i][b];
                pairs[i][b] = {scale(p.real), scale(p.imag)};
            }
        }
    }

    Answer finish(const Gaussian &z, bool feasible) const {
        Answer a{{mpq_class(z.real, divisor), mpq_class(z.imag, divisor)}, feasible};
        a.total.real.canonicalize();
        a.total.imag.canonicalize();
        return a;
    }
};

// Keep support separately through every sum and every product. In
// particular, no test of a Gaussian value doubles as a SAT test.
struct Cell {
    Gaussian mass;
    bool possible = false;
    void add(const Gaussian &z) {
        possible = true;
        mass.real += z.real;
        mass.imag += z.imag;
    }
};

// Propagate before measuring width. Keep each fixed literal as a unit so
// its price is paid exactly once, including if its price is zero.
bool propagate(unsigned n, Clauses &rows, Budget &budget) {
    if (std::none_of(rows.begin(), rows.end(), [](const Clause &c) { return c.size() == 1; }))
        return true;
    budget.charge(n + rows.size());
    std::vector<std::vector<unsigned>> occurrences(2 * n + 1);
    std::vector<unsigned> open(rows.size());
    std::vector<int> parity(rows.size()), fixed(n + 1), pending;
    for (unsigned i = 0; i < rows.size(); ++i) {
        const auto &row = rows[i];
        budget.charge(1 + 5 * row.size());
        open[i] = unsigned(row.size());
        for (int x : row) {
            occurrences[int(n) + x].push_back(i);
            parity[i] ^= x;
        }
        if (row.size() == 1)
            pending.push_back(row.front());
    }
    for (size_t j = 0; j < pending.size(); ++j) {
        const int x = pending[j];
        int &value = fixed[var_of(x)];
        if (value == -x)
            return false;
        if (value == x)
            continue;
        value = x;
        for (auto i : occurrences[int(n) + x])
            open[i] = 0; // satisfied
        for (auto i : occurrences[int(n) - x]) {
            if (!open[i])
                continue;
            if (!--open[i])
                return false;
            // Removing a false literal leaves the XOR of all open
            // literals. For one remaining literal that gives its value.
            parity[i] ^= -x;
            if (open[i] == 1)
                pending.push_back(parity[i]);
        }
    }
    size_t keep = 0;
    for (unsigned i = 0; i < rows.size(); ++i)
        if (open[i]) {
            auto &row = rows[i];
            std::erase_if(row, [&](int x) { return fixed[var_of(x)] != 0; });
            rows[keep++].swap(row);
        }
    rows.resize(keep);
    for (int x : fixed)
        if (x)
            rows.push_back({x});
    return true;
}

Clauses normalize(unsigned n, const Clauses &input, Budget &budget) {
    Clauses rows;
    rows.reserve(input.size());
    std::vector<int> seen(n + 1);
    size_t terms = 0;
    for (const auto &c : input) {
        require(c.size() <= max_literals - terms);
        terms += c.size();
        budget.charge(1 + 3 * c.size());
        Clause row;
        bool tautology = false;
        for (int x : c) {
            require(x && x >= -int(n) && x <= int(n));
            int &literal = seen[var_of(x)];
            if (!literal)
                row.push_back(x);
            else if (literal == -x)
                tautology = true;
            literal = x;
        }
        for (int x : row)
            seen[var_of(x)] = 0;
        if (!tautology)
            rows.push_back(std::move(row));
    }
    return rows;
}

// The induced graph records the scope left by each elimination. A visible
// variable can be summed only when no incident factor still contains a
// hidden variable. Thus every hidden bucket combines Boolean relations
// exclusively and can existentially abstract by OR.
class Elimination {
    static constexpr unsigned max_width = 18;
    static constexpr uint64_t max_bytes = 96ull << 20;
    static constexpr uint64_t max_cells = 8'000'000;
    static constexpr unsigned max_vertices = 65536;
    Budget &budget;
    const Scaled &weights;
    Projection visible;
    std::vector<std::set<unsigned>> neighbors;
    Clauses clauses;
    Scope order, rank;
    unsigned width = 0;
    uint64_t edges = 0;

    void connect(unsigned x, unsigned y) {
        if (neighbors[x].insert(y).second) {
            neighbors[y].insert(x);
            require(++edges <= 1'000'000);
        }
    }

    void clause(const Clause &row) {
        require(clauses.size() < 200000);
        budget.charge(3 + row.size() * row.size());
        for (int x : row)
            for (int y : row)
                if (var_of(x) < var_of(y))
                    connect(var_of(x), var_of(y));
        clauses.push_back(row);
    }

    void encode(const Clauses &rows) {
        for (const auto &row : rows) {
            if (row.size() <= 5) {
                clause(row);
                continue;
            }
            // Avoid making a clique of a long clause. Collapse the visible
            // prefix first. Its OR gates have unique extensions with unit
            // prices. An output depending on a witness stays existential.
            budget.charge(2 * row.size());
            Clause sorted;
            for (unsigned pass : {1u, 0u})
                for (int x : row)
                    if (visible[var_of(x)] == pass)
                        sorted.push_back(x);
            int a = sorted[0];
            for (size_t j = 1; j + 2 < sorted.size(); ++j) {
                require(visible.size() <= max_vertices);
                int b = sorted[j], t = int(visible.size());
                visible.push_back(visible[var_of(a)] && visible[var_of(b)]);
                neighbors.emplace_back();
                clause({-a, t});
                clause({-b, t});
                clause({a, b, -t});
                a = t;
            }
            clause({a, sorted[sorted.size() - 2], sorted.back()});
        }
    }

    void plan() {
        using Key = std::pair<size_t, unsigned>;
        std::priority_queue<Key, std::vector<Key>, std::greater<Key>> heap;
        const unsigned end = unsigned(visible.size());
        rank.assign(end, end);
        for (unsigned v = 1; v < end; ++v)
            heap.emplace(neighbors[v].size(), v);
        uint64_t cells = 0;
        while (!heap.empty()) {
            budget.charge();
            const auto [degree, v] = heap.top();
            heap.pop();
            if (rank[v] != end || neighbors[v].size() != degree)
                continue;
            // Each future removal of a neighbor enqueues this vertex again.
            budget.charge(degree);
            if (visible[v] && std::any_of(neighbors[v].begin(), neighbors[v].end(),
                                          [&](unsigned u) { return !visible[u]; }))
                continue;
            require(degree <= max_width);
            cells += 1ull << degree;
            require(cells <= max_cells && cells <= budget.remaining());
            width = std::max(width, unsigned(degree));
            rank[v] = unsigned(order.size());
            order.push_back(v);
            budget.charge(1 + 3 * degree + 2 * degree * degree);
            for (unsigned x : neighbors[v]) {
                neighbors[x].erase(v);
                for (unsigned y : neighbors[v])
                    if (x < y)
                        connect(x, y);
                heap.emplace(neighbors[x].size(), x);
            }
        }
        require(order.size() + 1 == end);
    }

    struct Table {
        Scope vars;
        std::vector<Cell> values;
        uint64_t length = 1, bytes = 0;
    };
    struct Bucket {
        Clauses local;
        std::vector<Table> incoming;
    };
    struct Exclusion {
        unsigned mask = 0, forbidden = 0;
    };

    // Bound a table using its own input subtrees. Entries in a product
    // have disjoint eliminated variables. A complex multiply costs one
    // extra magnitude bit and the final two-way sum costs one more bit.
    void reserve(const Bucket &bucket, Table &out, uint64_t live, unsigned v) {
        const uint64_t cells = 1ull << out.vars.size();
        uint64_t length = 1;
        if (visible[v] && v < weights.pairs.size())
            length = std::max(weights.pairs[v][0].length(), weights.pairs[v][1].length());
        uint64_t cost = 12 + bucket.local.size();
        for (const auto &t : bucket.incoming) {
            cost += 2 + t.vars.size() + 4 * words(length) * words(t.length);
            length += t.length + 1;
        }
        out.length = visible[v] ? length + 1 : 1;
        // Fixed accounting independent of architecture and allocator.
        out.bytes = cells * (128 + 16 * words(out.length));
        require(live + out.bytes <= max_bytes);
        cost += words(out.length);
        require(cost <= budget.remaining() / (2 * cells));
        budget.charge(2 * cells * cost);
        out.values.resize(cells);
    }

    Cell evaluate() {
        std::vector<Bucket> buckets(visible.size());
        for (auto &row : clauses) {
            int x = *std::min_element(row.begin(), row.end(), [&](int a, int b) {
                return rank[var_of(a)] < rank[var_of(b)];
            });
            buckets[var_of(x)].local.push_back(std::move(row));
        }
        Cell answer{{1, 0}, true};
        uint64_t live = 0;
        Scope slots(visible.size());
        for (unsigned v : order) {
            auto &bucket = buckets[v];
            Table out;
            out.vars.assign(neighbors[v].begin(), neighbors[v].end());
            reserve(bucket, out, live, v);
            slots[v] = 0;
            for (unsigned j = 0; j < out.vars.size(); ++j)
                slots[out.vars[j]] = j + 1;
            std::vector<Exclusion> exclusions;
            for (const auto &row : bucket.local) {
                auto &e = exclusions.emplace_back();
                for (int x : row) {
                    const unsigned bit = 1u << slots[var_of(x)];
                    e.mask |= bit;
                    if (x < 0)
                        e.forbidden |= bit;
                }
            }
            for (auto &t : bucket.incoming) {
                live -= t.bytes;
                // Convert a child scope to offsets in this bucket once.
                for (auto &x : t.vars)
                    x = slots[x];
            }
            for (unsigned m = 0; m < out.values.size(); ++m) {
                auto &cell = out.values[m];
                for (unsigned b = 0; b < 2; ++b) {
                    const unsigned row = 2 * m + b;
                    if (std::any_of(exclusions.begin(), exclusions.end(), [&](Exclusion e) {
                            return (row & e.mask) == e.forbidden;
                        }))
                        continue;
                    Gaussian value{1, 0};
                    if (v < weights.pairs.size())
                        value = weights.pairs[v][b];
                    bool valid = true;
                    for (const auto &t : bucket.incoming) {
                        unsigned i = 0;
                        for (unsigned j = 0; j < t.vars.size(); ++j)
                            i |= ((row >> t.vars[j]) & 1u) << j;
                        const Cell &child = t.values[i];
                        if (!child.possible) {
                            valid = false;
                            break;
                        }
                        if (visible[v])
                            value.multiply(child.mass);
                    }
                    if (!valid)
                        continue;
                    if (visible[v]) {
                        cell.add(value);
                    } else {
                        cell = {{1, 0}, true};
                        break;
                    }
                }
            }
            bucket = {};
            if (out.vars.empty()) {
                const auto &scalar = out.values.front();
                if (!scalar.possible)
                    return {};
                budget.charge(words(answer.mass.length()) * words(scalar.mass.length()));
                answer.mass.multiply(scalar.mass);
            } else {
                const auto next = *std::min_element(out.vars.begin(), out.vars.end(), [&](unsigned a, unsigned b) {
                    return rank[a] < rank[b];
                });
                live += out.bytes;
                buckets[next].incoming.push_back(std::move(out));
            }
        }
        return answer;
    }

public:
    Elimination(Budget &work, const Scaled &weights_, const Projection &mask)
        : budget(work), weights(weights_), visible(mask), neighbors(mask.size()) {}

    Answer run(const Clauses &rows, std::string &detail) {
        encode(rows);
        plan();
        auto result = evaluate();
        detail = "priced width=" + std::to_string(width) + " auxiliaries=" +
                 std::to_string(visible.size() - weights.pairs.size());
        return weights.finish(result.mass, result.possible);
    }
};

// A chain of existential gate definitions can put all the primary inputs
// into a single bucket. Recover exact definitions in topological order.
// If the inputs are uniquely determined by the projection, so is the
// output. Counting this output with unit prices preserves each tuple.
std::optional<Projection> functional(const Clauses &rows, const Projection &visible, Budget &budget) {
    const unsigned n = unsigned(visible.size() - 1);
    if (n > 8192 || rows.size() > 50000 || std::find(visible.begin() + 1, visible.end(), 0) == visible.end())
        return {};
    Budget attempt(std::min<uint64_t>(budget.remaining(), 8'000'000));
    try {
        attempt.charge(n);
        for (const auto &row : rows)
            attempt.charge(1 + row.size());
        const circuit::Formula f{n, rows};
        const auto gates = circuit::recover_gates(f, attempt);
        auto extended = visible;
        for (const auto &g : gates.gates) {
            attempt.charge(1 + g.inputs.size());
            if (std::all_of(g.inputs.begin(), g.inputs.end(), [&](int v) { return extended[v]; }))
                extended[g.output] = 1;
        }
        budget.charge(attempt.used());
        if (extended != visible)
            return extended;
    } catch (const circuit::OutOfBudget &) {
        budget.charge(attempt.used());
    }
    return {};
}

// A small set of asymmetric visible prices can be handled without a wide
// table. Distinct pin assignments are disjoint in the projection. Every
// equal pair contributes its common factor once to every visible tuple.
// Count even zero-price branches since they can be the only SAT witness.
Answer condition(Clauses &rows, const Projection &visible, const Scaled &weights, Budget &budget,
                 std::string &detail) {
    const unsigned n = unsigned(visible.size() - 1);
    require(n && n <= 8192 && rows.size() <= 50000);
    Scope pins;
    bool projected = false;
    budget.charge(n);
    for (unsigned v = 1; v <= n; ++v) {
        if (!visible[v])
            projected = true;
        else if (weights.pairs[v][0] != weights.pairs[v][1]) {
            require(pins.size() < 4);
            pins.push_back(v);
        }
    }

    auto pay_product = [&](Gaussian &a, const Gaussian &b) {
        budget.charge(1 + 4 * words(a.length()) * words(b.length()));
        a.multiply(b);
    };
    Gaussian common{1, 0};
    for (unsigned v = 1; v <= n; ++v)
        if (visible[v] && weights.pairs[v][0] == weights.pairs[v][1])
            pay_product(common, weights.pairs[v][0]);
    const size_t base = rows.size();
    Cell answer;
    for (unsigned m = 0; m < (1u << pins.size()); ++m) {
        rows.resize(base);
        Gaussian value = common;
        for (unsigned j = 0; j < pins.size(); ++j) {
            unsigned v = pins[j], b = (m >> j) & 1u;
            rows.push_back({b ? int(v) : -int(v)});
            pay_product(value, weights.pairs[v][b]);
        }
        std::string method;
        uint64_t used = 0;
        const auto cap = std::min<uint64_t>(budget.remaining(), 8'000'000);
        auto count = circuit::count_cnf(n, rows, cap, method, projected ? &visible : nullptr, &used);
        budget.charge(used);
        require(count.has_value());
        if (*count != 0) {
            pay_product(value, {*count, 0});
            answer.add(value);
        }
    }
    detail = "priced asymmetric pins=" + std::to_string(pins.size());
    return weights.finish(answer.mass, answer.possible);
}
} // namespace

std::optional<Answer> count(unsigned n, const Clauses &input, const Projection &visible, const Prices &prices,
                            Budget &budget, std::string &detail) {
    detail.clear();
    if (n > max_variables || input.size() > max_clauses || visible.size() != n + 1 || visible[0] ||
        prices.size() != n + 1)
        return {};
    try {
        budget.charge(1 + n + input.size());
        auto rows = normalize(n, input, budget);
        Scaled weights(visible, prices, budget);
        if (std::any_of(rows.begin(), rows.end(), [](const Clause &c) { return c.empty(); }) ||
            !propagate(n, rows, budget)) {
            detail = "priced contradiction";
            return Answer{{0, 0}, false};
        }
        try {
            return Elimination(budget, weights, visible).run(rows, detail);
        } catch (const Unsupported &) {
            if (auto mask = functional(rows, visible, budget)) {
                try {
                    auto answer = Elimination(budget, weights, *mask).run(rows, detail);
                    detail += " functional extension";
                    return answer;
                } catch (const Unsupported &) {
                    // The original mask still admits sparse conditioning.
                }
            }
            return condition(rows, visible, weights, budget, detail);
        }
    } catch (const Unsupported &) {
        detail = "priced unsupported";
    } catch (const circuit::OutOfBudget &) {
        detail = "priced work limit";
    } catch (const std::bad_alloc &) {
        return {};
    }
    return {};
}

} // namespace GanakInt::priced
