// SPDX-License-Identifier: MIT
#include "count.hpp"
#include "walsh.hpp"
#include "../circuit/gates.hpp"
#include "../circuit/simplify.hpp"

#include <algorithm>
#include <bit>
#include <functional>
#include <new>
#include <queue>
#include <set>
#include <tuple>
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

    Scaled() = default;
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

Formula normalize(unsigned n, const Clauses &input, Budget &budget, size_t limit = max_literals) {
    Formula f{n, {}};
    f.clauses.reserve(input.size());
    std::vector<int> seen(n + 1);
    size_t terms = 0;
    for (const auto &c : input) {
        require(c.size() <= limit - terms);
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
    std::string transform;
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
    void reserve(const Bucket &bucket, Table &out, uint64_t live, unsigned v) {
        const uint64_t cells = 1ull << out.vars.size();
        uint64_t length = 1;
        if (visible[v] && v < weights.pairs.size())
            length = std::max(weights.pairs[v][0].length(), weights.pairs[v][1].length());
        uint64_t cost = 12 + bucket.local.size();
        for (const auto &t : bucket.incoming) {
            cost += 2 + t.vars.size();
            if (!t.mass.empty()) {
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
        budget.charge(2 * cells * cost);
        out.support.resize(cells);
        if (visible[v])
            out.mass.resize(cells);
    }

    void contract(Bucket &bucket, Table &out, Scope &slots, uint64_t &live, unsigned v) {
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
    }

    IntegerAnswer evaluate(std::vector<Table> initial = {}) {
        std::vector<Bucket> buckets(visible.size());
        for (auto &row : clauses) {
            int x = *std::min_element(row.begin(), row.end(), [&](int a, int b) {
                return rank[var_of(a)] < rank[var_of(b)];
            });
            buckets[var_of(x)].local.push_back(std::move(row));
        }
        Gaussian answer{1, 0};
        uint64_t live = 0;
        for (auto &t : initial) {
            unsigned next = *std::min_element(t.vars.begin(), t.vars.end(), [&](unsigned a, unsigned b) {
                return rank[a] < rank[b];
            });
            live += t.bytes;
            buckets[next].incoming.push_back(std::move(t));
        }
        Scope slots(visible.size());
        for (unsigned v : order) {
            auto &bucket = buckets[v];
            Table out;
            out.vars.assign(neighbors[v].begin(), neighbors[v].end());
            contract(bucket, out, slots, live, v);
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

    // Remove a bit from a factor iff *every* pair of its cofactors
    // agrees, including at assignments with zero mass. This is a
    // representation change, not summation: the bit keeps its own
    // bucket and is priced exactly once when we reach that bucket.
    void shrink(Table &t) {
        unsigned end = unsigned(t.mass.size());
        for (unsigned j = unsigned(t.vars.size()); j-- > 0;) {
            const unsigned bit = 1u << j;
            budget.charge(end * (2 + 2 * words(t.length)));
            unsigned k = 0;
            while (k < end && ((k & bit) || t.mass[k] == t.mass[k | bit]))
                ++k;
            if (k != end)
                continue;
            unsigned dest = 0;
            for (unsigned i = 0; i < end; ++i) {
                if (i & bit)
                    continue;
                if (dest != i)
                    t.mass[dest] = std::move(t.mass[i]);
                ++dest;
            }
            t.vars.erase(t.vars.begin() + j);
            end = dest;
        }
        t.mass.resize(end);
        // A missing value is numerically zero. This retry has an
        // independent SAT witness and never projects a hidden variable.
        t.support.assign(end, 1);
        t.length = 1;
        for (const auto &x : t.mass)
            t.length = std::max(t.length, x.length());
        // Retain the original memory charge even after shrinking.
    }

    // Small residuals can have enormous entries. Re-plan after fixing
    // separator bits until each slice has narrow tables. Every remaining
    // variable is visible and all factors are exact integer messages.
    struct SlicePlan {
        Scope fixed, pivots;
        std::vector<Scope> scopes;
        uint64_t cells = 0;
    };

    SlicePlan slice_plan(Scope vars) {
        SlicePlan p;
        for (;;) {
            const unsigned n = unsigned(vars.size());
            budget.charge(uint64_t(n) * n * (n + 1));
            std::vector<uint64_t> graph(n);
            for (unsigned i = 0; i < n; ++i)
                for (unsigned j = 0; j < n; ++j)
                    if (neighbors[vars[i]].count(vars[j]))
                        graph[i] |= uint64_t(1) << j;
            p.pivots.clear();
            p.scopes.clear();
            p.cells = 0;
            unsigned peak = 0;
            std::vector<uint64_t> cover(n);
            uint64_t open = (uint64_t(1) << n) - 1;
            while (open) {
                unsigned v = 0;
                std::pair<unsigned, unsigned> best{n, 0};
                for (uint64_t m = open; m; m &= m - 1) {
                    const unsigned i = std::countr_zero(m);
                    unsigned fill = 0;
                    for (auto k = graph[i]; k; k &= k - 1)
                        fill += std::popcount(graph[i] & ~graph[std::countr_zero(k)]);
                    std::pair<unsigned, unsigned> key{std::popcount(graph[i]), fill};
                    if (key < best) {
                        best = key;
                        v = i;
                    }
                }
                peak = std::max(peak, best.first);
                const uint64_t cells = uint64_t(1) << best.first;
                p.cells += cells;
                open &= ~(uint64_t(1) << v);
                p.pivots.push_back(vars[v]);
                auto &out = p.scopes.emplace_back();
                for (auto k = graph[v]; k; k &= k - 1) {
                    const unsigned i = std::countr_zero(k);
                    out.push_back(vars[i]);
                    graph[i] = (graph[i] | graph[v]) & open & ~(uint64_t(1) << i);
                    cover[i] += cells;
                }
            }
            if (peak <= 10)
                return p;
            require(p.fixed.size() < 12);
            const auto idx = std::max_element(cover.begin(), cover.end()) - cover.begin();
            p.fixed.push_back(vars[idx]);
            vars.erase(vars.begin() + idx);
        }
    }

    Table restrict_to(const Table &src, const Scope &fixed) {
        Table dst;
        dst.length = src.length;
        unsigned base = 0;
        Scope bits;
        for (unsigned j = 0; j < src.vars.size(); ++j) {
            unsigned x = src.vars[j];
            if (fixed[x] < 2)
                base |= fixed[x] << j;
            else {
                dst.vars.push_back(x);
                bits.push_back(j);
            }
        }
        const unsigned cells = 1u << bits.size();
        budget.charge(cells * (2 + 2 * words(dst.length) + bits.size()));
        dst.support.assign(cells, 1);
        dst.mass.reserve(cells);
        dst.bytes = cells * (128 + 16 * words(dst.length));
        for (unsigned i = 0; i < cells; ++i) {
            unsigned index = base;
            for (unsigned j = 0; j < bits.size(); ++j)
                index |= ((i >> j) & 1u) << bits[j];
            dst.mass.push_back(src.mass[index]);
        }
        return dst;
    }

    Gaussian sliced(const SlicePlan &p, const std::vector<Table> &factors) {
        const unsigned slices = 1u << p.fixed.size();
        require(p.cells * slices <= max_cells);
        Scope slots(visible.size()), fixed(visible.size(), 2);
        rank.assign(visible.size(), unsigned(visible.size()));
        for (unsigned i = 0; i < p.pivots.size(); ++i)
            rank[p.pivots[i]] = i;
        Gaussian sum;
        for (unsigned i = 0; i < slices; ++i) {
            Gaussian term{1, 0};
            uint64_t live = 0;
            std::vector<Bucket> buckets(p.pivots.size());
            for (unsigned j = 0; j < p.fixed.size(); ++j) {
                const auto v = p.fixed[j];
                fixed[v] = (i >> j) & 1u;
                pay_product(term, weights.pairs[v][fixed[v]], budget);
            }
            auto emit = [&](Table t) {
                if (t.vars.empty()) {
                    pay_product(term, t.mass.front(), budget);
                    return;
                }
                const auto next = *std::min_element(t.vars.begin(), t.vars.end(),
                    [&](unsigned a, unsigned b) { return rank[a] < rank[b]; });
                live += t.bytes;
                require(live <= max_bytes);
                buckets[rank[next]].incoming.push_back(std::move(t));
            };
            for (const auto &t : factors)
                emit(restrict_to(t, fixed));
            for (unsigned j = 0; j < p.pivots.size(); ++j) {
                Table out;
                out.vars = p.scopes[j];
                contract(buckets[j], out, slots, live, p.pivots[j]);
                buckets[j] = {};
                emit(std::move(out));
            }
            budget.charge(1 + 2 * (words(sum.length()) + words(term.length())));
            sum.add(term);
        }
        return sum;
    }

    // Build factors on the free bits of the frequency equations.
    // These are plain integer sums without additional literal prices.
    mpz_class frequency_sum(walsh::Expansion &e) {
        uint64_t live = 0;
        std::vector<Table> tables;
        for (auto &f : e.factors) {
            budget.charge(1 + (e.basis.size() + 1) * (f.size + 1));
            const unsigned start = e.extract(f, e.particular);
            Scope vars, masks;
            for (unsigned j = 0; j < e.basis.size(); ++j) {
                unsigned mask = e.extract(f, e.basis[j]);
                if (mask) {
                    vars.push_back(j + 1);
                    masks.push_back(mask);
                }
            }
            uint64_t length = 1;
            for (const auto &x : f.values)
                length = std::max(length, bits(x));
            if (vars.empty()) {
                budget.charge(1 + words(length) * words(bits(e.scalar)));
                e.scalar *= f.values[start];
                continue;
            }
            require(vars.size() <= max_width);
            budget.charge(vars.size() * vars.size());
            for (auto a : vars)
                for (auto b : vars)
                    if (a < b) connect(a, b);
            auto &t = tables.emplace_back();
            t.vars = std::move(vars);
            t.length = length;
            const unsigned cells = 1u << t.vars.size();
            t.bytes = cells * (128 + 16 * words(length));
            live += t.bytes;
            require(live <= max_bytes);
            budget.charge(cells * (words(length) + 2 + masks.size()));
            t.support.assign(cells, 1);
            t.mass.resize(cells);
            for (unsigned i = 0; i < cells; ++i) {
                unsigned idx = start;
                for (unsigned j = 0; j < masks.size(); ++j)
                    if ((i >> j) & 1u) idx ^= masks[j];
                t.mass[i].real = f.values[idx];
            }
        }
        plan();
        return e.finish(evaluate(std::move(tables)).total.real);
    }

    std::optional<mpz_class> dual(const Scope &vars, const std::vector<Table> &messages, Budget &tail) try {
        tail.charge(1 + vars.size() + messages.size());
        for (unsigned v : vars)
            for (const auto &p : weights.pairs[v])
                require(p == Gaussian{1, 0});
        walsh::Expansion expansion(unsigned(messages.size() - 1), unsigned(vars.size()), tail);
        for (const auto &t : messages) {
            if (t.vars.empty()) continue;
            require(t.vars.size() <= 8);
            std::vector<mpz_class> values;
            for (const auto &x : t.mass) {
                require(x.imag == 0);
                values.push_back(x.real);
            }
            expansion.add(t.vars, std::move(values), t.length);
        }
        expansion.solve();
        if (expansion.scalar == 0) {
            transform = " Walsh bits=" + std::to_string(expansion.basis.size()) + " cancellation";
            return mpz_class(0);
        }
        expansion.sparsify();
        Projection mask(expansion.basis.size() + 1, 1);
        mask.front() = 0;
        Scaled unit;
        Elimination reduced(tail, unit, mask);
        auto z = reduced.frequency_sum(expansion);
        transform = " Walsh bits=" + std::to_string(expansion.basis.size()) +
                    " width=" + std::to_string(reduced.width);
        return z;
    } catch (const walsh::Decline &) {
        return {};
    } catch (const Unsupported &) {
        return {};
    }

    // The static planner can fill the graph long before the table
    // that would have caused that fill turns out to be constant.
    // Index each live clause or message at every variable in its
    // actual scope, refreshing only the neighbors of the last pivot.
    IntegerAnswer adaptive(const Clauses &rows, Budget &tail, unsigned &cut) {
        const unsigned n = unsigned(visible.size() - 1);
        const unsigned first = unsigned(rows.size());
        budget.charge(n + first);
        std::vector<std::set<unsigned>> incident(n + 1);
        std::vector<Table> messages(n + 1);
        for (unsigned i = 0; i < first; ++i) {
            budget.charge(1 + 2 * rows[i].size());
            require(rows[i].size() <= max_width + 1);
            // A uniform witness lets us represent an impossible
            // separator tuple by the same zero as a cancellation.
            require(std::any_of(rows[i].begin(), rows[i].end(), [](int x) { return x < 0; }));
            for (int x : rows[i])
                incident[var_of(x)].insert(i);
        }
        using Key = std::tuple<size_t, size_t, unsigned>;
        std::set<Key> queue;
        std::vector<Key> keys(n + 1);
        auto refresh = [&](unsigned v) {
            queue.erase(keys[v]);
            auto &near = neighbors[v];
            near.clear();
            budget.charge(1 + incident[v].size());
            for (auto i : incident[v]) {
                if (i < first) {
                    budget.charge(rows[i].size());
                    for (int x : rows[i])
                        near.insert(var_of(x));
                } else {
                    const auto &vars = messages[i - first].vars;
                    budget.charge(vars.size());
                    near.insert(vars.begin(), vars.end());
                }
            }
            near.erase(v);
            keys[v] = {near.size(), incident[v].size(), v};
            queue.insert(keys[v]);
        };
        for (unsigned v = 1; v <= n; ++v)
            refresh(v);
        Scope slots(n + 1);
        Gaussian answer{1, 0};
        uint64_t live = 0;
        unsigned clauses_left = first;
        // Degree seven often leaves only small messages. One more
        // elimination round may expose the same structure on a tie.
        unsigned next_transform = 7;
        while (!queue.empty()) {
            const auto degree = std::get<0>(*queue.begin());
            if (next_transform <= 8 && tail.remaining() && degree >= next_transform) {
                next_transform = unsigned(degree) + 1;
                if (!clauses_left && queue.size() >= 64) {
                    Scope vars;
                    for (auto key : queue)
                        vars.push_back(std::get<2>(key));
                    // A Walsh attempt runs at about 1-10 ns per unit, far
                    // slower than slicing, so give it its own ceiling. Over
                    // it, only this attempt declines; the messages are intact.
                    auto z = tail.limited(walsh_work, [&](Budget &b) -> std::optional<mpz_class> {
                        try {
                            return dual(vars, messages, b);
                        } catch (const circuit::OutOfBudget &) {
                            return {};
                        }
                    });
                    if (z) {
                        pay_product(answer, Gaussian{*z, 0}, tail);
                        break;
                    }
                }
                if (degree >= 8 && (n > 8192 || first > 50000)) throw Unsupported{};
            }
            if (tail.remaining() && !clauses_left && queue.size() <= 40 && std::get<0>(*queue.begin()) >= 8) {
                Scope vars;
                for (auto key : queue)
                    vars.push_back(std::get<2>(key));
                std::sort(vars.begin(), vars.end());
                const auto p = slice_plan(vars);
                cut = 1u << p.fixed.size();
                budget.charge(messages.size());
                std::vector<Table> factors;
                for (auto &t : messages)
                    if (!t.mass.empty())
                        factors.push_back(std::move(t));
                auto sum = Elimination(tail, weights, visible).sliced(p, factors);
                pay_product(answer, sum, budget);
                break;
            }
            const unsigned v = std::get<2>(*queue.begin());
            queue.erase(queue.begin());
            const auto &near = neighbors[v];
            require(near.size() <= max_width);
            width = std::max(width, unsigned(near.size()));
            Bucket bucket;
            for (auto i : incident[v]) {
                if (i < first) {
                    budget.charge(1 + rows[i].size());
                    --clauses_left;
                    bucket.local.push_back(rows[i]);
                    for (int x : rows[i])
                        if (unsigned(var_of(x)) != v)
                            incident[var_of(x)].erase(i);
                } else {
                    auto &t = messages[i - first];
                    budget.charge(1 + t.vars.size());
                    for (unsigned x : t.vars)
                        if (x != v)
                            incident[x].erase(i);
                    bucket.incoming.push_back(std::move(t));
                    t = {};
                }
            }
            auto &out = messages[v];
            out.vars.assign(near.begin(), near.end());
            contract(bucket, out, slots, live, v);
            shrink(out);
            if (out.vars.empty()) {
                pay_product(answer, out.mass.front(), budget);
                out = {};
            } else {
                live += out.bytes;
                for (auto x : out.vars)
                    incident[x].insert(first + v);
            }
            for (auto x : near)
                refresh(x);
        }
        return {std::move(answer), true};
    }

public:
    Elimination(Budget &work, const Scaled &weights_, const Projection &mask)
        : budget(work), weights(weights_), visible(mask), neighbors(mask.size()) {}

    std::optional<IntegerAnswer> retry(const Clauses &rows, Budget &tail, std::string &detail) try {
        unsigned cut = 0;
        require(std::find(visible.begin() + 1, visible.end(), 0) == visible.end());
        auto result = adaptive(rows, tail, cut);
        detail = "priced adaptive width=" + std::to_string(width) + " slices=" + std::to_string(cut) + transform;
        return result;
    } catch (const Unsupported &) {
        return {};
    } catch (const circuit::OutOfBudget &) {
        return {};
    }

    std::optional<IntegerAnswer> run(const Clauses &rows, std::string &detail) try {
        encode(rows);
        plan();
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
                            Budget &budget, std::string &detail, Budget *slices) {
    detail.clear();
    if (n > transform_variables || input.size() > transform_clauses || visible.size() != n + 1 || visible[0] ||
        prices.size() != n + 1)
        return {};
    try {
        budget.charge(1 + n + input.size());
        const bool large = n > 8192 || input.size() > 50000;
        const bool original = n <= max_variables && input.size() <= max_clauses;
        Budget fallback(default_slice_work);
        Budget &tail = slices ? *slices : fallback;
        bool transform = large && tail.remaining() && input.size() >= 3 * n;
        if (transform) {
            budget.charge(n + 7 * input.size());
            transform = std::all_of(visible.begin() + 1, visible.end(), [](auto b) { return b == 1; }) &&
                std::all_of(input.begin(), input.end(), [](const Clause &row) {
                    return row.size() <= 6 && std::any_of(row.begin(), row.end(), [](int x) { return x < 0; });
                });
        }
        require(original || transform);
        auto f = normalize(n, input, budget, original ? max_literals : 2400000);
        Scaled weights(visible, prices, budget);
        if (std::any_of(f.clauses.begin(), f.clauses.end(), [](const Clause &c) { return c.empty(); }) ||
            !propagate(n, f.clauses, budget)) {
            detail = "priced contradiction";
            return Answer{{0, 0}, false};
        }
        auto eliminate = [&](const Projection &mask) {
            return Elimination(budget, weights, mask).run(f.clauses, detail);
        };
        if (original) {
            if (auto answer = eliminate(visible))
                return weights.finish(*answer);
        }
        if (transform) {
            if (auto result = Elimination(tail, weights, visible).retry(f.clauses, tail, detail))
                return weights.finish(*result);
        }
        require(n && n <= 8192 && f.clauses.size() <= 50000);
        if (auto extended = functional(f, visible, budget)) {
            if (auto answer = eliminate(*extended)) {
                detail += " functional extension";
                return weights.finish(*answer);
            }
        }
        if (sparse(weights, budget))
            return weights.finish(condition(f.clauses, visible, weights, budget, detail));
        if (budget.remaining() > conditioning_work) {
            auto result = budget.limited(budget.remaining() - conditioning_work, [&](Budget &trial) {
                return Elimination(trial, weights, visible).retry(f.clauses, tail, detail);
            });
            if (result)
                return weights.finish(*result);
        }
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

} // namespace GanakInt::priced
