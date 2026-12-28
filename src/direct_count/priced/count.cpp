// SPDX-License-Identifier: MIT
#include "count.hpp"
#include "../circuit/affine_basis.hpp"
#include "../circuit/affine_recovery.hpp"
#include "../circuit/gates.hpp"
#include "../circuit/simplify.hpp"

#include <algorithm>
#include <bit>
#include <functional>
#include <map>
#include <new>
#include <numeric>
#include <queue>
#include <set>
#include <span>
#include <utility>

namespace GanakInt::priced {
namespace {

using circuit::Budget;
using circuit::Clause;
using circuit::Clauses;
using circuit::Formula;
using circuit::Projection;
using circuit::var_of;
using Scope = std::vector<unsigned>;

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
    void add(const Gaussian &b) {
        real += b.real;
        imag += b.imag;
    }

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

struct IntegerAnswer {
    Gaussian total;
    bool feasible = false;
};

void pay_product(Gaussian &a, const Gaussian &b, Budget &budget) {
    budget.charge(1 + 4 * words(a.length()) * words(b.length()));
    a.multiply(b);
}

// The two coordinates and both polarities of one variable share a
// denominator. Every visible tuple pays that denominator exactly once.
// A hidden tuple never contributes a price or a multiplicity.
struct Scaled {
    std::vector<std::array<Gaussian, 2>> pairs;
    mpz_class divisor = 1;

    explicit Scaled(unsigned n) : pairs(n + 1, {Gaussian{1, 0}, Gaussian{1, 0}}) {}

    Scaled(const Projection &visible, const Prices &prices, Budget &budget,
           uint64_t max_volume = 1u << 20) : pairs(prices.size()) {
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
                    require(volume <= max_volume);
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

    // Components work only with integer numerators. The root divides once.
    Scaled(const Scaled &parent, const Scope &source, Budget &budget) : pairs(source.size()) {
        for (size_t v = 1; v < source.size(); ++v) {
            const auto &pair = parent.pairs[source[v]];
            budget.charge(4 + 2 * (words(pair[0].length()) + words(pair[1].length())));
            pairs[v] = pair;
        }
    }

    Answer finish(const IntegerAnswer &answer) const {
        const auto &[z, feasible] = answer;
        Answer a{{mpq_class(z.real, divisor), mpq_class(z.imag, divisor)}, feasible};
        a.total.real.canonicalize();
        a.total.imag.canonicalize();
        return a;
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

Formula normalize(unsigned n, const Clauses &input, Budget &budget) {
    Formula f{n, {}};
    f.clauses.reserve(input.size());
    std::vector<int> seen(n + 1);
    size_t terms = 0;
    for (const auto &c : input) {
        require(c.size() <= max_literals - terms);
        terms += c.size();
        budget.charge(1 + 3 * c.size());
        for (int x : c)
            require(x && x >= -int(n) && x <= int(n));
        // Preserve the order of the inputs in each later OR chain.
        auto &row = f.clauses.emplace_back(c);
        if (!circuit::normalize_clause(row, seen, false))
            f.clauses.pop_back();
    }
    return f;
}

// The induced graph records the scope left by each elimination. A visible
// variable can be summed only when no incident factor still contains a
// hidden variable. Thus every hidden bucket combines Boolean relations
// exclusively and can existentially abstract by OR.
class Elimination {
    static constexpr unsigned max_width = 18;
    const uint64_t max_bytes;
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
        // A hidden bucket only has support. Its existential witnesses
        // never contribute weight. Visible buckets need both arrays since
        // even a zero mass can have a witness.
        std::vector<uint8_t> support;
        std::vector<Gaussian> mass;
        uint64_t length = 0, bytes = 0;

        bool apply(unsigned row, Gaussian &product) const {
            unsigned index = 0;
            for (unsigned j = 0; j < vars.size(); ++j)
                index |= ((row >> vars[j]) & 1u) << j;
            if (!support[index])
                return false;
            if (!mass.empty())
                product.multiply(mass[index]);
            return true;
        }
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
    uint64_t estimate(const Bucket &bucket, Table &out, uint64_t live, unsigned v) {
        const uint64_t cells = 1ull << out.vars.size();
        uint64_t length = 1;
        if (visible[v] && v < weights.pairs.size())
            length = std::max(weights.pairs[v][0].length(), weights.pairs[v][1].length());
        uint64_t cost = 12 + bucket.local.size();
        for (const auto &t : bucket.incoming) {
            cost += 2 + t.vars.size();
            if (t.length) {
                cost += 4 * words(length) * words(t.length);
                length += t.length + 1;
            }
        }
        out.length = visible[v] ? length + 1 : 0;
        // Fixed accounting independent of architecture and allocator.
        out.bytes = cells * (visible[v] ? 128 + 16 * words(out.length) : 1);
        require(live + out.bytes <= max_bytes);
        cost += words(out.length);
        require(cost <= budget.remaining() / (2 * cells));
        return 2 * cells * cost;
    }

    // Large-integer retries can spend most of their allowance before a
    // single late bucket overflows. Check all bucket sizes and the whole
    // plan first. No table payloads are allocated in this pass.
    void check_plan() {
        std::vector<Bucket> buckets(visible.size());
        for (const auto &row : clauses) {
            auto x = *std::min_element(row.begin(), row.end(), [&](int a, int b) {
                return rank[var_of(a)] < rank[var_of(b)];
            });
            buckets[var_of(x)].local.emplace_back();
        }
        uint64_t live = 0, total = 0;
        for (unsigned v : order) {
            const auto &bucket = buckets[v];
            budget.charge(1 + bucket.local.size() + bucket.incoming.size() + neighbors[v].size());
            Table out;
            out.vars.assign(neighbors[v].begin(), neighbors[v].end());
            const uint64_t cost = estimate(bucket, out, live, v);
            require(total <= budget.remaining() && cost <= budget.remaining() - total);
            total += cost;
            for (const auto &t : bucket.incoming)
                live -= t.bytes;
            if (!out.vars.empty()) {
                const auto next = *std::min_element(out.vars.begin(), out.vars.end(), [&](unsigned a, unsigned b) {
                    return rank[a] < rank[b];
                });
                live += out.bytes;
                buckets[next].incoming.push_back(std::move(out));
            }
        }
    }

    void reserve(const Bucket &bucket, Table &out, uint64_t live, unsigned v) {
        budget.charge(estimate(bucket, out, live, v));
        const auto cells = 1u << out.vars.size();
        out.support.resize(cells);
        if (visible[v])
            out.mass.resize(cells);
    }

    IntegerAnswer evaluate() {
        std::vector<Bucket> buckets(visible.size());
        for (auto &row : clauses) {
            int x = *std::min_element(row.begin(), row.end(), [&](int a, int b) {
                return rank[var_of(a)] < rank[var_of(b)];
            });
            buckets[var_of(x)].local.push_back(std::move(row));
        }
        Gaussian answer{1, 0};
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
            for (unsigned m = 0; m < out.support.size(); ++m) {
                for (unsigned b = 0; b < 2; ++b) {
                    const unsigned row = 2 * m + b;
                    if (std::any_of(exclusions.begin(), exclusions.end(), [&](Exclusion e) {
                            return (row & e.mask) == e.forbidden;
                        }))
                        continue;
                    Gaussian value;
                    if (visible[v])
                        value = v < weights.pairs.size() ? weights.pairs[v][b] : Gaussian{1, 0};
                    if (!std::all_of(bucket.incoming.begin(), bucket.incoming.end(),
                                     [&](const Table &t) { return t.apply(row, value); }))
                        continue;
                    out.support[m] = true;
                    if (!visible[v])
                        break;
                    out.mass[m].add(value);
                }
            }
            bucket = {};
            if (out.vars.empty()) {
                if (!out.support.front())
                    return {};
                if (visible[v]) {
                    const auto &scalar = out.mass.front();
                    budget.charge(words(answer.length()) * words(scalar.length()));
                    answer.multiply(scalar);
                }
            } else {
                const auto next = *std::min_element(out.vars.begin(), out.vars.end(), [&](unsigned a, unsigned b) {
                    return rank[a] < rank[b];
                });
                live += out.bytes;
                buckets[next].incoming.push_back(std::move(out));
            }
        }
        return {std::move(answer), true};
    }

public:
    Elimination(Budget &work, const Scaled &weights_, const Projection &mask,
                uint64_t storage = 96ull << 20)
        : max_bytes(storage), budget(work), weights(weights_), visible(mask), neighbors(mask.size()) {}

    // Build the graph before the caller commits to scaling large weights.
    void prepare(const Clauses &rows) {
        encode(rows);
        plan();
    }

    IntegerAnswer sum_checked(std::string &detail) {
        detail += " width=" + std::to_string(width);
        check_plan();
        return evaluate();
    }

    std::optional<IntegerAnswer> run(const Clauses &rows, std::string &detail) try {
        prepare(rows);
        auto result = evaluate();
        detail = "priced width=" + std::to_string(width) + " auxiliaries=" +
                 std::to_string(visible.size() - weights.pairs.size());
        return result;
    } catch (const Unsupported &) {
        return {};
    }
};

// These are optional retries. Cap each circuit call as well as the
// total work, including any failed attempts.
constexpr unsigned max_pins = 4;
constexpr uint64_t circuit_work = 8'000'000;
// Most inputs that reach the recursive search are declined by it, and a
// unit of its propagation takes far longer than a unit of table work.
constexpr uint64_t conditioning_work = 12'000'000;

// A chain of existential gate definitions can put all the primary inputs
// into a single bucket. Recover exact definitions in topological order.
// If the inputs are uniquely determined by the projection, so is the
// output. Counting this output with unit prices preserves each tuple.
std::optional<Projection> functional(const Formula &f, const Projection &visible, Budget &budget) {
    if (std::find(visible.begin() + 1, visible.end(), 0) == visible.end())
        return {};
    try {
        auto extended = visible;
        budget.limited(circuit_work, [&](Budget &trial) {
            trial.charge(f.n);
            const auto gates = circuit::recover_gates(f, trial);
            for (const auto &g : gates.gates) {
                trial.charge(1 + g.inputs.size());
                if (std::all_of(g.inputs.begin(), g.inputs.end(), [&](int v) { return extended[v]; }))
                    extended[g.output] = 1;
            }
        });
        if (extended != visible)
            return extended;
    } catch (const circuit::OutOfBudget &) {
        // The cheaper sparse retry can use any remaining parent budget.
    }
    return {};
}

// A small set of asymmetric visible prices can be handled without a wide
// table. Distinct pin assignments are disjoint in the projection. Every
// equal pair contributes its common factor once to every visible tuple.
// Count even zero-price branches since they can be the only SAT witness.
IntegerAnswer condition(Clauses &rows, const Projection &visible, const Scaled &weights, Budget &budget,
                        std::string &detail) {
    const unsigned n = unsigned(visible.size() - 1);
    Gaussian common{1, 0};
    Scope pins;
    bool projected = false;
    budget.charge(n);
    for (unsigned v = 1; v <= n; ++v) {
        const auto &pair = weights.pairs[v];
        if (!visible[v]) {
            projected = true;
        } else if (pair[0] == pair[1]) {
            pay_product(common, pair[0], budget);
        } else {
            require(pins.size() < max_pins);
            pins.push_back(v);
        }
    }

    const size_t base = rows.size();
    Gaussian total;
    bool feasible = false;
    for (unsigned m = 0; m < (1u << pins.size()); ++m) {
        rows.resize(base);
        Gaussian value = common;
        for (unsigned j = 0; j < pins.size(); ++j) {
            unsigned v = pins[j], b = (m >> j) & 1u;
            rows.push_back({b ? int(v) : -int(v)});
            pay_product(value, weights.pairs[v][b], budget);
        }
        std::string method;
        auto count = budget.limited(circuit_work, [&](Budget &trial) {
            return circuit::count_cnf(n, rows, trial, method, projected ? &visible : nullptr);
        });
        require(count.has_value());
        if (*count != 0) {
            pay_product(value, {*count, 0}, budget);
            feasible = true;
            total.add(value);
        }
    }
    detail = "priced asymmetric pins=" + std::to_string(pins.size());
    return {std::move(total), feasible};
}

bool sparse(const Scaled &weights, Budget &budget) {
    unsigned pins = 0;
    for (size_t v = 1; v < weights.pairs.size(); ++v) {
        const auto &p = weights.pairs[v];
        budget.charge(1 + words(p[0].length()) + words(p[1].length()));
        if (p[0] != p[1] && ++pins > max_pins)
            return false;
    }
    return true;
}

// Recompute components after each decision. Hidden variables participate
// in connectivity but can never be decisions: their branches may overlap
// after projection. A zero mass is still a feasible child.
struct Conditioning {
    Budget &budget;
    unsigned branches = 0;

    IntegerAnswer solve(Clauses rows, const Projection &visible, const Scaled &weights, unsigned depth) {
        const unsigned n = unsigned(visible.size() - 1);
        if (depth && !propagate(n, rows, budget))
            return {};
        budget.charge(3 * n + rows.size());
        std::vector<int> fixed(n + 1);
        std::erase_if(rows, [&](const Clause &row) {
            if (row.size() != 1)
                return false;
            fixed[var_of(row.front())] = row.front();
            return true;
        });

        unsigned unused;
        circuit::ComponentSources sources;
        auto parts = circuit::partition(n, rows, unused, budget, {}, &sources);
        Clauses{}.swap(rows);
        Gaussian product{1, 0};
        std::vector<bool> active(n + 1);
        for (size_t i = 0; i < parts.size(); ++i) {
            const auto &source = sources[i];
            Projection mask(source.size());
            for (size_t v = 1; v < source.size(); ++v) {
                active[source[v]] = true;
                mask[v] = visible[source[v]];
            }
            Scaled local(weights, source, budget);
            auto result = component(parts[i], mask, local, depth, depth || parts[i].n != n);
            if (!result.feasible)
                return {};
            pay_product(product, result.total, budget);
        }
        // Every variable outside the blocks is fixed or genuinely free.
        // An absent hidden witness contributes neither price nor multiplicity.
        for (unsigned v = 1; v <= n; ++v) {
            if (!visible[v] || active[v])
                continue;
            const auto &pair = weights.pairs[v];
            if (fixed[v]) {
                pay_product(product, pair[fixed[v] > 0], budget);
            } else {
                budget.charge(2 * (words(pair[0].length()) + words(pair[1].length())));
                Gaussian sum = pair[0];
                sum.add(pair[1]);
                pay_product(product, sum, budget);
            }
        }
        return {std::move(product), true};
    }

    IntegerAnswer component(Formula &part, const Projection &visible, const Scaled &weights,
                            unsigned depth, bool changed) {
        std::string method;
        // A wide component can coexist with arbitrarily many narrow ones.
        // Try tables again on reduced problems, never on the unchanged root.
        if (changed) {
            if (auto result = Elimination(budget, weights, visible).run(part.clauses, method))
                return std::move(*result);
        }
        if (sparse(weights, budget))
            return condition(part.clauses, visible, weights, budget, method);

        require(depth < 24 && ++branches <= 4096);
        Scope frequency(part.n + 1);
        uint64_t copy = part.clauses.size();
        for (const auto &row : part.clauses) {
            copy += row.size();
            budget.charge(1 + row.size());
            for (int x : row)
                ++frequency[var_of(x)];
        }
        // A common-price selector can separate many weighted blocks.
        // Prefer a high occurrence count, breaking ties in favor of a pin.
        unsigned pivot = 0;
        std::pair<unsigned, bool> best{};
        for (unsigned v = 1; v <= part.n; ++v) {
            if (!visible[v])
                continue;
            const auto &p = weights.pairs[v];
            budget.charge(1 + words(p[0].length()) + words(p[1].length()));
            const std::pair score{frequency[v], p[0] != p[1]};
            if (score > best) {
                best = score;
                pivot = v;
            }
        }
        require(pivot != 0);
        IntegerAnswer sum;
        for (int x : {-int(pivot), int(pivot)}) {
            budget.charge(copy + 1);
            auto rows = x < 0 ? part.clauses : std::move(part.clauses);
            rows.push_back({x});
            auto child = solve(std::move(rows), visible, weights, depth + 1);
            if (child.feasible) {
                budget.charge(2 * (words(sum.total.length()) + words(child.total.length())));
                sum.total.add(child.total);
                sum.feasible = true;
            }
        }
        return sum;
    }
};
} // namespace

std::optional<Answer> count(unsigned n, const Clauses &input, const Projection &visible, const Prices &prices,
                            Budget &budget, std::string &detail) {
    detail.clear();
    if (n > max_variables || input.size() > max_clauses || visible.size() != n + 1 || visible[0] ||
        prices.size() != n + 1)
        return {};
    try {
        budget.charge(1 + n + input.size());
        auto f = normalize(n, input, budget);
        Scaled weights(visible, prices, budget);
        if (std::any_of(f.clauses.begin(), f.clauses.end(), [](const Clause &c) { return c.empty(); }) ||
            !propagate(n, f.clauses, budget)) {
            detail = "priced contradiction";
            return Answer{{0, 0}, false};
        }
        auto eliminate = [&](const Projection &mask) {
            return Elimination(budget, weights, mask).run(f.clauses, detail);
        };
        if (auto answer = eliminate(visible))
            return weights.finish(*answer);
        require(n && n <= 8192 && f.clauses.size() <= 50000);
        if (auto extended = functional(f, visible, budget)) {
            if (auto answer = eliminate(*extended)) {
                detail += " functional extension";
                return weights.finish(*answer);
            }
        }
        if (sparse(weights, budget))
            return weights.finish(condition(f.clauses, visible, weights, budget, detail));
        return budget.limited(conditioning_work, [&](Budget &trial) {
            Conditioning search{trial};
            auto result = search.solve(std::move(f.clauses), visible, weights, 0);
            detail = "priced conditioning branches=" + std::to_string(search.branches);
            return weights.finish(result);
        });
    } catch (const Unsupported &) {
        detail = "priced unsupported";
    } catch (const circuit::OutOfBudget &) {
        detail = "priced work limit";
    } catch (const std::bad_alloc &) {
        return {};
    }
    return {};
}

namespace {

using Groups = std::map<Clause, Clause>;

// Treat the support of each price as a row in a binary matrix. Adding
// column j to column i is the substitution x_j <- x_j XOR x_i in every
// price. It is an involution of the independent coordinates and hence a
// bijection on the sum. Only accept changes that remove more entries than
// they add. Long nested parities can become local interactions this way.
void sparsify(Groups &groups, unsigned dimensions, Budget &budget) {
    std::vector<std::set<int>> rows, columns(dimensions + 1);
    rows.reserve(groups.size());
    for (const auto &[vars, literals] : groups) {
        const int row = int(rows.size());
        rows.emplace_back(vars.begin(), vars.end());
        for (auto v : vars)
            columns[v].insert(row);
    }
    Scope order(dimensions), overlap(dimensions + 1), touched;
    std::iota(order.begin(), order.end(), 1u);
    for (unsigned pass = 0; pass < 8; ++pass) {
        budget.charge(dimensions * (2 + std::bit_width(dimensions)));
        std::stable_sort(order.begin(), order.end(), [&](auto a, auto b) {
            return columns[a].size() > columns[b].size();
        });
        bool changed = false;
        for (unsigned j : order) {
            const auto &source = columns[j];
            if (source.size() <= 1)
                continue;
            touched.clear();
            for (int r : source) {
                budget.charge(1 + rows[r].size());
                for (int i : rows[r])
                    if (!overlap[i]++)
                        touched.push_back(i);
            }
            for (unsigned i : touched) {
                const auto shared = std::exchange(overlap[i], 0);
                if (i == j || columns[i].size() < source.size() || 2 * shared <= source.size())
                    continue;
                // The source column is unchanged, so the other overlap
                // tests for this j stay valid after the update.
                budget.charge(source.size() * (2 + std::bit_width(dimensions) + std::bit_width(rows.size())));
                for (int r : source) {
                    if (columns[i].erase(r))
                        rows[r].erase(int(i));
                    else {
                        columns[i].insert(r);
                        rows[r].insert(int(i));
                    }
                }
                changed = true;
            }
        }
        if (!changed) break;
    }
    Groups result;
    size_t r = 0;
    for (auto &[vars, literals] : groups) {
        const auto &row = rows[r++];
        require(row.size() <= 4);
        budget.charge(1 + (1 + row.size()) * std::bit_width(result.size()));
        require(result.emplace(Clause(row.begin(), row.end()), std::move(literals)).second);
    }
    groups.swap(result);
}

// Keep high fan-out signals as coordinates. Each pivot then denotes an
// affine function of the free bits. Its constant toggles the price pair.
Groups parity_groups(unsigned n, std::vector<circuit::Form> &equations,
                     const Prices &prices, unsigned &free, Budget &budget) {
    budget.charge(n * (5 + std::bit_width(n)));
    Scope degree(n + 1), order(n), rank(n + 1);
    for (const auto &row : equations)
        for (auto v : row.vars)
            ++degree[v];
    std::iota(order.begin(), order.end(), 1u);
    std::stable_sort(order.begin(), order.end(), [&](auto a, auto b) { return degree[a] > degree[b]; });
    for (unsigned i = 0; i < n; ++i)
        rank[order[i]] = i + 1;

    circuit::affine::Basis basis(n, budget);
    for (auto &row : equations) {
        budget.charge(1 + row.vars.size() * (1 + std::bit_width(row.vars.size())));
        for (auto &v : row.vars)
            v = int(rank[v]);
        std::sort(row.vars.begin(), row.vars.end());
        basis.add(std::move(row));
    }
    Scope index(n + 1);
    for (unsigned i = 1; i <= n; ++i)
        if (basis.row(i).vars.empty())
            index[i] = ++free;
    require(free <= 8192);

    Groups groups;
    size_t entries = 0, width = 0;
    for (unsigned v = 1; v <= n; ++v) {
        const auto &p = prices[v];
        if (p[0].real == 1 && p[0].imag == 0 && p[1].real == 1 && p[1].imag == 0)
            continue;
        auto form = basis.reduce({{int(rank[v])}, false});
        width = std::max(width, form.vars.size());
        entries += form.vars.size();
        require(entries <= 1u << 20);
        for (auto &x : form.vars)
            x = int(index[x]);
        budget.charge(1 + (1 + form.vars.size()) * std::bit_width(groups.size()));
        groups[std::move(form.vars)].push_back(form.constant ? -int(v) : int(v));
    }
    if (width > 4)
        sparsify(groups, free, budget);
    return groups;
}

// A balanced tree avoids repeated multiplication by a long partial product.
Gaussian product(const Scaled &weights, std::span<const int> literals, unsigned bit, Budget &budget) {
    if (literals.size() == 1) {
        const int x = literals.front();
        return weights.pairs[var_of(x)][bit ^ (x < 0)];
    }
    const size_t h = literals.size() / 2;
    auto a = product(weights, literals.first(h), bit, budget);
    pay_product(a, product(weights, literals.subspan(h), bit, budget), budget);
    return a;
}

// Give each distinct non-unary parity one priced variable. Its definition
// is total and single-valued, so the existing weighted bucket eliminator
// can sum every variable, even if some of the weights cancel.
void define_parity(Clauses &rows, Clause vars, int out, Budget &budget) {
    vars.push_back(out);
    const unsigned size = 1u << vars.size();
    budget.charge(size * vars.size());
    for (unsigned point = 0; point < size; ++point) {
        if (std::popcount(point) % 2 == 0)
            continue;
        auto &row = rows.emplace_back(vars);
        for (unsigned i = 0; i < row.size(); ++i)
            if (point & (1u << i))
                row[i] = -row[i];
    }
}
} // namespace

std::optional<Answer> count_affine(unsigned n, const Clauses &rows, const Projection &visible,
                                   const Prices &prices, Budget &structure, Budget &arithmetic,
                                   std::string &detail) try {
    if (!n || n > affine_max_variables || rows.size() > affine_max_clauses ||
        visible.size() != n + 1 || visible[0] || prices.size() != n + 1 ||
        !std::all_of(visible.begin() + 1, visible.end(), [](auto v) { return v == 1; }))
        return {};
    detail = "priced parity recognition";
    structure.charge(n + rows.size());
    for (const auto &row : rows) {
        require(row.size() <= circuit::max_point_width);
        structure.charge(row.size());
        for (const auto x : row)
            require(x && x >= -int(n) && x <= int(n));
    }
    auto recovered = circuit::affine_recovery::recover({n, rows}, structure);
    if (recovered.inconsistent)
        return Answer{{0, 0}, false};
    require(recovered.residual.empty() && !recovered.equations.empty() &&
            n <= 8192 + recovered.equations.size());
    unsigned free = 0;
    detail = "priced parity substitution";
    auto groups = parity_groups(n, recovered.equations, prices, free, structure);
    require(free + groups.size() <= 65535);
    detail = "priced parity free=" + std::to_string(free) + " factors=" + std::to_string(groups.size());

    Scaled compact(free);
    Clauses factors;
    for (const auto &[vars, literals] : groups) {
        if (vars.size() > 1) {
            define_parity(factors, vars, int(compact.pairs.size()), structure);
            compact.pairs.emplace_back();
        }
    }
    Projection mask(compact.pairs.size(), 1);
    mask.at(0) = 0;
    Elimination elimination(arithmetic, compact, mask, 1536ull << 20);
    elimination.prepare(factors);
    Scaled weights(visible, prices, arithmetic, 1u << 25);
    Gaussian scalar{1, 0};
    unsigned next = free + 1;
    for (const auto &[vars, literals] : groups) {
        if (vars.empty()) {
            scalar = product(weights, literals, 0, arithmetic);
            continue;
        }
        const unsigned v = vars.size() == 1 ? unsigned(vars.front()) : next++;
        for (unsigned b : {0, 1})
            compact.pairs[v][b] = product(weights, literals, b, arithmetic);
    }
    auto result = elimination.sum_checked(detail);
    pay_product(result.total, scalar, arithmetic);
    return weights.finish(result);
} catch (const circuit::affine::Inconsistent &) {
    return Answer{{0, 0}, false};
} catch (const circuit::affine::Limit &) {
    return {};
} catch (const Unsupported &) {
    return {};
} catch (const circuit::OutOfBudget &) {
    detail += " work limit";
    return {};
} catch (const std::bad_alloc &) {
    return {};
}

} // namespace GanakInt::priced
