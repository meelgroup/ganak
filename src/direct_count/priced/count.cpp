// SPDX-License-Identifier: MIT
#include "count.hpp"
#include "integer.hpp"
#include "../circuit/affine_basis.hpp"
#include "../circuit/affine_recovery.hpp"
#include "walsh.hpp"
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

// A plan that fits every limit but is left for later, with its work.
struct Postponed {
    uint64_t estimate;
};
using integer::Gaussian;
using integer::Unsupported;
using integer::bits;
using integer::pay_product;
using integer::require;
using integer::words;

__extension__ typedef unsigned __int128 Wide;

// Arithmetic modulo an odd prime below 2^62. Products use Montgomery form.
struct Modulus {
    uint64_t p = 0, inverse = 0, square = 0;

    explicit Modulus(uint64_t prime) : p(prime) {
        uint64_t x = p; // Newton: correct bits double each round
        for (int i = 0; i < 6; ++i)
            x *= 2 - p * x;
        inverse = 0 - x;
        const uint64_t r = uint64_t((Wide(1) << 64) % p);
        square = uint64_t(Wide(r) * r % p);
    }
    uint64_t multiply(uint64_t a, uint64_t b) const {
        const Wide t = Wide(a) * b;
        const uint64_t m = uint64_t(t) * inverse;
        const uint64_t u = uint64_t((t + Wide(m) * p) >> 64);
        return u >= p ? u - p : u;
    }
    uint64_t add(uint64_t a, uint64_t b) const { return a + b >= p ? a + b - p : a + b; }
    uint64_t sub(uint64_t a, uint64_t b) const { return a >= b ? a - b : a + p - b; }
    uint64_t enter(uint64_t a) const { return multiply(a, square); }
    uint64_t leave(uint64_t a) const { return multiply(a, 1); }
};

mpz_class big(uint64_t x) {
    mpz_class z;
    mpz_import(z.get_mpz_t(), 1, 1, sizeof x, 0, 0, &x);
    return z;
}
uint64_t small(const mpz_class &z) {
    uint64_t x = 0;
    mpz_export(&x, nullptr, 1, sizeof x, 0, 0, z.get_mpz_t());
    return x;
}

struct IntegerAnswer {
    Gaussian total;
    bool feasible = false;
};

// The two coordinates and both polarities of one variable share a
// denominator. Every visible tuple pays that denominator exactly once.
// A hidden tuple never contributes a price or a multiplicity.
struct Scaled {
    std::vector<std::array<Gaussian, 2>> pairs;
    mpz_class divisor = 1;

    Scaled() = default;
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
    static constexpr unsigned max_vertices = 65536;
    Budget &budget;
    const Scaled &weights;
    const Limits limits;
    // Optional position of each variable in a given elimination order.
    const Scope *const hint;
    std::vector<size_t> keys;
    Projection visible;
    std::vector<std::set<unsigned>> neighbors;
    Clauses clauses;
    Scope order, rank;
    unsigned width = 0;
    std::string transform;
    uint64_t edges = 0, plan_cells = 0, moduli = 0, estimate = 0;
    bool prepared = false;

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
            // In a given order the gates go right before the clause.
            size_t first = SIZE_MAX;
            if (hint)
                for (int x : row)
                    first = std::min(first, keys[var_of(x)] - 1);
            int a = sorted[0];
            for (size_t j = 1; j + 2 < sorted.size(); ++j) {
                require(visible.size() <= max_vertices);
                int b = sorted[j], t = int(visible.size());
                visible.push_back(visible[var_of(a)] && visible[var_of(b)]);
                if (hint)
                    keys.push_back(first);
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
        auto key = [&](unsigned v) { return hint ? keys[v] : neighbors[v].size(); };
        for (unsigned v = 1; v < end; ++v)
            heap.emplace(key(v), v);
        while (!heap.empty()) {
            budget.charge();
            const unsigned v = heap.top().second;
            const size_t degree = neighbors[v].size();
            const bool stale = rank[v] != end || (!hint && heap.top().first != degree);
            heap.pop();
            if (stale)
                continue;
            // Each future removal of a neighbor enqueues this vertex again.
            budget.charge(degree);
            if (visible[v] && std::any_of(neighbors[v].begin(), neighbors[v].end(),
                                          [&](unsigned u) { return !visible[u]; }))
                continue;
            require(degree <= limits.width);
            plan_cells += 1ull << degree;
            require(plan_cells <= limits.cells && plan_cells <= budget.remaining());
            width = std::max(width, unsigned(degree));
            rank[v] = unsigned(order.size());
            order.push_back(v);
            budget.charge(1 + 3 * degree + 2 * degree * degree);
            for (unsigned x : neighbors[v]) {
                neighbors[x].erase(v);
                for (unsigned y : neighbors[v])
                    if (x < y)
                        connect(x, y);
                heap.emplace(key(x), x);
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
    uint64_t table_cost(const Bucket &bucket, Table &out, uint64_t live, unsigned v) {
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
        require(live + out.bytes <= limits.bytes);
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
            const uint64_t cost = table_cost(bucket, out, live, v);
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
        budget.charge(table_cost(bucket, out, live, v));
        const uint64_t cells = 1ull << out.vars.size();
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

    // Second evaluation of the same plan, for wide plans and long numbers.
    // Every table holds residues modulo a few primes in place of exact
    // integers, so a cell has a fixed size. The total is a sum of products
    // of weights. Its coordinates are below the product over the visible
    // variables of the sum of the absolute coordinates of both weights,
    // so enough primes determine it by the Chinese remainder theorem.
    // Cost and memory follow from the plan alone and are checked first.
    struct Step {
        Scope vars, incoming;
        std::vector<Exclusion> exclusions;
        // Index bits of this table, by byte of the row of its consumer.
        std::vector<uint32_t> lookup;
        std::array<uint8_t, 2> unit{1, 1}, real{1, 1};
        unsigned chunks = 0;
        bool complex = false;
    };
    struct Residues {
        std::vector<uint8_t> support;
        std::vector<uint64_t> mass;
    };
    static constexpr unsigned max_batch = 16;

    uint64_t table_bytes(const Step &s, unsigned v, unsigned batch) const {
        return (1 + (visible[v] ? 8ull * batch * (s.complex ? 2 : 1) : 0)) << s.vars.size();
    }

    std::vector<Step> schedule() {
        const unsigned end = unsigned(visible.size());
        std::vector<Step> steps(end);
        budget.charge(4 * end + clauses.size());
        Scope slots(end);
        for (unsigned v : order) {
            auto &s = steps[v];
            s.vars.assign(neighbors[v].begin(), neighbors[v].end());
            if (visible[v] && v < weights.pairs.size())
                for (unsigned b = 0; b < 2; ++b) {
                    const auto &w = weights.pairs[v][b];
                    s.real[b] = w.imag == 0;
                    s.unit[b] = s.real[b] && w.real == 1;
                }
            s.complex = !s.real[0] || !s.real[1];
            for (unsigned u : s.incoming)
                s.complex |= steps[u].complex;
            s.complex &= bool(visible[v]);
            slots[v] = 0;
            for (unsigned j = 0; j < s.vars.size(); ++j)
                slots[s.vars[j]] = j + 1;
            for (unsigned u : s.incoming) {
                auto &t = steps[u];
                t.chunks = unsigned(s.vars.size() / 8 + 1);
                budget.charge(256 * t.chunks);
                t.lookup.assign(256 * t.chunks, 0);
                for (unsigned j = 0; j < t.vars.size(); ++j) {
                    const unsigned slot = slots[t.vars[j]];
                    for (unsigned byte = 0; byte < 256; ++byte)
                        t.lookup[256 * (slot / 8) + byte] |= ((byte >> (slot % 8)) & 1u) << j;
                }
            }
            if (!s.vars.empty()) {
                const auto next = *std::min_element(s.vars.begin(), s.vars.end(), [&](unsigned a, unsigned b) {
                    return rank[a] < rank[b];
                });
                steps[next].incoming.push_back(v);
            }
        }
        for (const auto &row : clauses) {
            int x = *std::min_element(row.begin(), row.end(), [&](int a, int b) {
                return rank[var_of(a)] < rank[var_of(b)];
            });
            const unsigned v = var_of(x);
            slots[v] = 0;
            for (unsigned j = 0; j < steps[v].vars.size(); ++j)
                slots[steps[v].vars[j]] = j + 1;
            auto &e = steps[v].exclusions.emplace_back();
            for (int y : row) {
                const unsigned bit = 1u << slots[var_of(y)];
                e.mask |= bit;
                if (y < 0)
                    e.forbidden |= bit;
            }
        }
        return steps;
    }

    // Live table bytes at the worst moment, for a number of primes at once.
    uint64_t peak(const std::vector<Step> &steps, unsigned batch) const {
        uint64_t live = 0, most = 0;
        for (unsigned v : order) {
            live += table_bytes(steps[v], v, batch);
            most = std::max(most, live);
            for (unsigned u : steps[v].incoming)
                live -= table_bytes(steps[u], u, batch);
            if (steps[v].vars.empty())
                live -= table_bytes(steps[v], v, batch);
        }
        return most;
    }

    IntegerAnswer evaluate_modular() {
        const auto steps = schedule();
        mpz_class bound = 2;
        uint64_t unit_cost = 0, lookups = 0;
        for (unsigned v : order) {
            const auto &s = steps[v];
            unit_cost += (2 + s.exclusions.size() + (s.vars.size() / 4 + 1) * s.incoming.size()) << s.vars.size();
            lookups += 4ull * s.lookup.size();
            if (!visible[v])
                continue;
            unsigned factors = !(s.unit[0] && s.unit[1]);
            for (unsigned u : s.incoming)
                factors += visible[u];
            // Reading the factors costs as much as multiplying them, so a
            // real factor is charged like a complex one.
            unit_cost += (6 + 8 * uint64_t(factors)) << s.vars.size();
            if (v >= weights.pairs.size()) {
                bound *= 2;
                continue;
            }
            mpz_class sum = 0;
            for (const auto &w : weights.pairs[v])
                sum += abs(w.real) + abs(w.imag);
            budget.charge(1 + words(bits(bound)));
            bound *= sum;
        }
        // Every prime exceeds 2^61. The product must exceed twice the bound.
        const uint64_t count = bits(bound) / 61 + 1;
        require(count <= 1u << 20);
        unsigned batch = unsigned(std::min<uint64_t>(max_batch, count));
        while (batch > 1 && lookups + peak(steps, batch) > limits.bytes)
            batch /= 2;
        require(lookups + peak(steps, batch) <= limits.bytes);
        estimate = unit_cost <= UINT64_MAX / count ? unit_cost * count : UINT64_MAX;
        require(unit_cost <= budget.remaining() / count);
        if (estimate > limits.start)
            throw Postponed{estimate};
        budget.charge(unit_cost * count + 4096 * count + count * count / 8);
        moduli = count;

        std::vector<Modulus> primes;
        for (mpz_class c = (mpz_class(1) << 62) - 1; primes.size() < count; c -= 2)
            if (mpz_probab_prime_p(c.get_mpz_t(), 30))
                primes.emplace_back(small(c));

        const unsigned end = unsigned(visible.size());
        std::vector<Residues> tables(end);
        std::vector<std::array<uint64_t, 2>> totals;
        totals.reserve(count);
        // Residues of the weights of one variable: polarity, coordinate, prime.
        std::vector<uint64_t> prices;
        std::array<uint64_t, max_batch> re, im, one;
        for (size_t first = 0; first < count; first += batch) {
            const unsigned lanes = unsigned(std::min<uint64_t>(batch, count - first));
            const Modulus *mod = primes.data() + first;
            std::array<uint64_t, max_batch> total_re, total_im{};
            for (unsigned k = 0; k < lanes; ++k)
                total_re[k] = one[k] = mod[k].enter(1);
            for (unsigned v : order) {
                const auto &s = steps[v];
                auto &out = tables[v];
                const unsigned stride = (s.complex ? 2 : 1) * lanes;
                const size_t cells = size_t(1) << s.vars.size();
                out.support.assign(cells, 0);
                if (visible[v])
                    out.mass.assign(cells * stride, 0);
                if (visible[v] && v < weights.pairs.size()) {
                    prices.resize(4 * lanes);
                    mpz_class r;
                    for (unsigned j = 0; j < 4; ++j) {
                        const auto &w = weights.pairs[v][j / 2];
                        for (unsigned k = 0; k < lanes; ++k) {
                            mpz_mod(r.get_mpz_t(), (j % 2 ? w.imag : w.real).get_mpz_t(), big(mod[k].p).get_mpz_t());
                            prices[j * lanes + k] = mod[k].enter(small(r));
                        }
                    }
                }
                std::array<size_t, 64> at;
                const size_t fan = s.incoming.size();
                std::vector<size_t> spill;
                size_t *index = at.data();
                if (fan > at.size()) {
                    spill.resize(fan);
                    index = spill.data();
                }
                for (size_t m = 0; m < cells; ++m) {
                    for (unsigned b = 0; b < 2; ++b) {
                        const unsigned row = unsigned(2 * m + b);
                        if (std::any_of(s.exclusions.begin(), s.exclusions.end(), [&](Exclusion e) {
                                return (row & e.mask) == e.forbidden;
                            }))
                            continue;
                        bool supported = true;
                        for (size_t i = 0; i < fan && supported; ++i) {
                            const auto &t = steps[s.incoming[i]];
                            uint32_t x = 0;
                            for (unsigned c = 0; c < t.chunks; ++c)
                                x |= t.lookup[256 * c + ((row >> (8 * c)) & 255u)];
                            index[i] = x;
                            supported = tables[s.incoming[i]].support[x];
                        }
                        if (!supported)
                            continue;
                        out.support[m] = 1;
                        if (!visible[v])
                            break;
                        // Start from the weight or, for a unit weight, from
                        // the first table. Track whether the imaginary part
                        // can be nonzero to skip products with zero.
                        bool started = !s.unit[b], imaginary = !s.real[b];
                        if (started)
                            for (unsigned k = 0; k < lanes; ++k) {
                                re[k] = prices[(2 * b) * lanes + k];
                                im[k] = prices[(2 * b + 1) * lanes + k];
                            }
                        for (size_t i = 0; i < fan; ++i) {
                            const unsigned u = s.incoming[i];
                            if (!visible[u])
                                continue;
                            const bool pair = steps[u].complex;
                            const uint64_t *f = tables[u].mass.data() + index[i] * (pair ? 2 : 1) * lanes;
                            const uint64_t *g = f + lanes;
                            if (!started) {
                                for (unsigned k = 0; k < lanes; ++k) {
                                    re[k] = f[k];
                                    im[k] = pair ? g[k] : 0;
                                }
                                started = true;
                                imaginary = pair;
                            } else if (!pair) {
                                for (unsigned k = 0; k < lanes; ++k) {
                                    re[k] = mod[k].multiply(re[k], f[k]);
                                    if (imaginary)
                                        im[k] = mod[k].multiply(im[k], f[k]);
                                }
                            } else if (!imaginary) {
                                for (unsigned k = 0; k < lanes; ++k) {
                                    im[k] = mod[k].multiply(re[k], g[k]);
                                    re[k] = mod[k].multiply(re[k], f[k]);
                                }
                                imaginary = true;
                            } else {
                                for (unsigned k = 0; k < lanes; ++k) {
                                    const auto &q = mod[k];
                                    const uint64_t x = q.sub(q.multiply(re[k], f[k]), q.multiply(im[k], g[k]));
                                    im[k] = q.add(q.multiply(re[k], g[k]), q.multiply(im[k], f[k]));
                                    re[k] = x;
                                }
                            }
                        }
                        if (!started) {
                            re = one;
                            imaginary = false;
                        }
                        uint64_t *sum = out.mass.data() + m * stride;
                        for (unsigned k = 0; k < lanes; ++k)
                            sum[k] = mod[k].add(sum[k], re[k]);
                        if (imaginary)
                            for (unsigned k = 0; k < lanes; ++k)
                                sum[lanes + k] = mod[k].add(sum[lanes + k], im[k]);
                    }
                }
                for (unsigned u : s.incoming)
                    tables[u] = {};
                if (!s.vars.empty())
                    continue;
                if (!out.support.front())
                    return {};
                if (visible[v])
                    for (unsigned k = 0; k < lanes; ++k) {
                        const auto &q = mod[k];
                        const uint64_t f = out.mass[k], g = s.complex ? out.mass[lanes + k] : 0;
                        const uint64_t x = q.sub(q.multiply(total_re[k], f), q.multiply(total_im[k], g));
                        total_im[k] = q.add(q.multiply(total_re[k], g), q.multiply(total_im[k], f));
                        total_re[k] = x;
                    }
                out = {};
            }
            for (unsigned k = 0; k < lanes; ++k)
                totals.push_back({mod[k].leave(total_re[k]), mod[k].leave(total_im[k])});
        }

        // Garner: extend the residue system by one prime at a time.
        Gaussian z;
        mpz_class product = 1, t, inverse;
        for (size_t i = 0; i < count; ++i) {
            const mpz_class p = big(primes[i].p);
            mpz_invert(inverse.get_mpz_t(), product.get_mpz_t(), p.get_mpz_t());
            for (unsigned j = 0; j < 2; ++j) {
                auto &x = j ? z.imag : z.real;
                t = (big(totals[i][j]) - x) * inverse;
                mpz_mod(t.get_mpz_t(), t.get_mpz_t(), p.get_mpz_t());
                x += product * t;
            }
            product *= p;
        }
        for (auto *x : {&z.real, &z.imag})
            if (2 * *x > product)
                *x -= product;
        return {std::move(z), true};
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
        require(p.cells * slices <= limits.cells);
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
                require(live <= limits.bytes);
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
            require(vars.size() <= limits.width);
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
            require(live <= limits.bytes);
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
        Elimination reduced(tail, unit, mask, Limits{});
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
            require(rows[i].size() <= limits.width + 1);
            // A uniform witness lets us represent an impossible
            // separator tuple by the same zero as a cancellation.
            require(std::any_of(rows[i].begin(), rows[i].end(), [](int x) { return x < 0; }));
            for (int x : rows[i])
                incident[var_of(x)].insert(i);
        }
        using Key = std::tuple<size_t, size_t, unsigned>;
        std::set<Key> queue;
        std::vector<Key> walsh_keys(n + 1);
        auto refresh = [&](unsigned v) {
            queue.erase(walsh_keys[v]);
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
            walsh_keys[v] = {near.size(), incident[v].size(), v};
            queue.insert(walsh_keys[v]);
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
                auto sum = Elimination(tail, weights, visible, Limits{}).sliced(p, factors);
                pay_product(answer, sum, budget);
                break;
            }
            const unsigned v = std::get<2>(*queue.begin());
            queue.erase(queue.begin());
            const auto &near = neighbors[v];
            require(near.size() <= limits.width);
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
    Elimination(Budget &work, const Scaled &weights_, const Projection &mask, const Limits &limits_,
                const Scope *hint_ = nullptr)
        : budget(work), weights(weights_), limits(limits_), hint(hint_), visible(mask), neighbors(mask.size()) {
        if (hint) {
            keys.assign(mask.size(), 0);
            for (size_t v = 1; v < mask.size(); ++v)
                keys[v] = 2 * size_t((*hint)[v]) + 1;
        }
    }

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

    // What a declined plan would have needed, for the log.
    std::string summary() const {
        if (!limits.modular || order.empty())
            return {};
        return " (width " + std::to_string(width) + ", " + std::to_string(plan_cells) + " cells" +
               (estimate ? ", work " + std::to_string(estimate) : "") + (hint ? ", given order)" : ")");
    }

    // Table cells of the plan, or nothing if it exceeds a cap.
    std::optional<uint64_t> prepare(const Clauses &rows) try {
        prepared = true;
        encode(rows);
        plan();
        return plan_cells;
    } catch (const Unsupported &) {
        return {};
    }

    // Exact sum of a prepared plan after a check of the whole plan
    // against the budget, for callers that set the weights after prepare.
    IntegerAnswer sum_checked(std::string &detail) {
        detail += " width=" + std::to_string(width);
        check_plan();
        return evaluate();
    }

    std::optional<IntegerAnswer> run(const Clauses &rows, std::string &detail) try {
        if (!prepared && !prepare(rows))
            return {};
        auto result = limits.modular ? evaluate_modular() : evaluate();
        detail = "priced width=" + std::to_string(width) + " auxiliaries=" +
                 std::to_string(visible.size() - weights.pairs.size());
        if (limits.modular)
            detail += " cells=" + std::to_string(plan_cells) + " primes=" + std::to_string(moduli);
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
            if (auto result = Elimination(budget, weights, visible, Limits{}).run(part.clauses, method))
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

bool too_wide(unsigned n, const Clauses &input, unsigned width, Budget &budget) {
    if (n > max_variables || input.size() > max_clauses)
        return false;
    try {
        budget.charge(1 + n + input.size());
        auto f = normalize(n, input, budget);
        if (std::any_of(f.clauses.begin(), f.clauses.end(), [](const Clause &c) { return c.empty(); }) ||
            !propagate(n, f.clauses, budget))
            return false;
        // A minor of the graph of Elimination under any projection: its
        // chain of gates for a long clause contracts to one hub next to
        // all the variables of the clause.
        std::vector<std::set<unsigned>> neighbors(n + 1);
        for (const auto &row : f.clauses) {
            budget.charge(3 + row.size() * (row.size() <= 5 ? row.size() : 2));
            if (row.size() <= 5) {
                for (int x : row)
                    for (int y : row)
                        if (var_of(x) != var_of(y))
                            neighbors[var_of(x)].insert(var_of(y));
                continue;
            }
            const unsigned hub = unsigned(neighbors.size());
            neighbors.emplace_back();
            for (int x : row) {
                neighbors[hub].insert(var_of(x));
                neighbors[var_of(x)].insert(hub);
            }
        }
        // Contraction degeneracy: the least degree of a minor is at most
        // its treewidth. Contract a vertex of least degree into the neighbor
        // that shares the fewest neighbors with it, which loses the fewest
        // edges. Every degree handled here is at most `width`.
        using Key = std::pair<size_t, unsigned>;
        std::priority_queue<Key, std::vector<Key>, std::greater<Key>> heap;
        std::vector<uint8_t> gone(neighbors.size());
        for (unsigned v = 1; v < neighbors.size(); ++v)
            heap.emplace(neighbors[v].size(), v);
        while (!heap.empty()) {
            budget.charge();
            const auto [degree, v] = heap.top();
            heap.pop();
            if (gone[v] || degree != neighbors[v].size())
                continue;
            if (degree > width)
                return true;
            gone[v] = 1;
            if (!degree)
                continue;
            budget.charge(8 * degree * (degree + 1));
            unsigned into = 0;
            std::pair<size_t, size_t> least{SIZE_MAX, SIZE_MAX};
            for (unsigned u : neighbors[v]) {
                size_t common = 0;
                for (unsigned x : neighbors[v])
                    common += neighbors[u].count(x);
                const std::pair score{common, neighbors[u].size()};
                if (score < least) {
                    least = score;
                    into = u;
                }
            }
            for (unsigned x : neighbors[v]) {
                neighbors[x].erase(v);
                if (x != into && neighbors[x].insert(into).second)
                    neighbors[into].insert(x);
                heap.emplace(neighbors[x].size(), x);
            }
            neighbors[v].clear();
        }
    } catch (const Unsupported &) {
    } catch (const circuit::OutOfBudget &) {
    } catch (const std::bad_alloc &) {
    }
    return false;
}

std::optional<Answer> count(unsigned n, const Clauses &input, const Projection &visible, const Prices &prices,
                            Budget &budget, std::string &detail, const Limits &limits,
                            const std::vector<unsigned> *hint, uint64_t *postponed, Budget *slices) {
    detail.clear();
    std::string note;
    if (n > transform_variables || input.size() > transform_clauses || visible.size() != n + 1 || visible[0] ||
        prices.size() != n + 1)
        return {};
    try {
        budget.charge(1 + n + input.size());
        const bool large = n > 8192 || input.size() > 50000;
        const bool original = n <= max_variables && input.size() <= max_clauses;
        // The slices, Walsh transforms and adaptive retry belong to the
        // direct route; the modular elimination after Arjun keeps its plan.
        Budget fallback(limits.modular ? 0 : default_slice_work);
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
        auto run = [&](Elimination &plan) {
            try {
                auto answer = plan.run(f.clauses, detail);
                note = plan.summary();
                return answer;
            } catch (const Postponed &) {
                note = plan.summary();
                throw;
            }
        };
        auto eliminate = [&](const Projection &mask) -> std::optional<IntegerAnswer> {
            Elimination greedy(budget, weights, mask, limits);
            if (!hint || hint->size() != n + 1)
                return run(greedy);
            // Plan both orders and evaluate the one with fewer cells, on a
            // tie the given one.
            Elimination given(budget, weights, mask, limits, hint);
            const auto a = greedy.prepare(f.clauses), b = given.prepare(f.clauses);
            if (!a && !b)
                return {};
            const bool second = b && (!a || *b <= *a);
            auto answer = run(second ? given : greedy);
            if (answer && second)
                detail += " given order";
            return answer;
        };
        if (original) {
            if (auto answer = eliminate(visible))
                return weights.finish(*answer);
        }
        if (transform) {
            if (auto result = Elimination(tail, weights, visible, Limits{}).retry(f.clauses, tail, detail))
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
        if (!limits.modular && budget.remaining() > conditioning_work) {
            auto result = budget.limited(budget.remaining() - conditioning_work, [&](Budget &trial) {
                return Elimination(trial, weights, visible, Limits{}).retry(f.clauses, tail, detail);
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
        detail = "priced unsupported" + note;
    } catch (const Postponed &plan) {
        detail = "priced plan postponed" + note;
        if (postponed)
            *postponed = plan.estimate;
    } catch (const circuit::OutOfBudget &) {
        detail = "priced work limit" + note;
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
    Limits storage;
    storage.bytes = 1536ull << 20;
    Elimination elimination(arithmetic, compact, mask, storage);
    if (!elimination.prepare(factors)) {
        // Only a failed compact plan enters this retry. No successful
        // width-bounded elimination changes order or arithmetic.
        require(free >= 6 && free <= 512 && groups.size() <= 10000);
        Scaled weights(visible, prices, arithmetic, 1u << 25);
        std::vector<integer::Factor> terms;
        terms.reserve(groups.size());
        for (const auto &[vars, literals] : groups) {
            structure.charge(1 + vars.size() + literals.size());
            auto &t = terms.emplace_back();
            t.vars = vars;
            for (unsigned b : {0, 1})
                t.prices[b] = product(weights, literals, b, arithmetic);
        }
        auto total = integer::sum_cliques(free, terms, structure, arithmetic, detail);
        // All free assignments have unique extensions, even at zero mass.
        return weights.finish({std::move(total), true});
    }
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
