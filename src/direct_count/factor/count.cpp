// SPDX-License-Identifier: MIT
#include "count.hpp"

#include <cmath>
#include <queue>
#include <sstream>
#include <tuple>
#include <unordered_map>

namespace GanakInt::factor {
namespace {

using circuit::Budget;
using circuit::Clause;
using circuit::var_of;
using u32 = uint32_t;
using u64 = uint64_t;
__extension__ typedef unsigned __int128 u128;
constexpr u32 none = UINT32_MAX;

struct Decline {
    std::string why;
};
[[noreturn]] void decline(std::string why) { throw Decline{std::move(why)}; }

// Saturating, for sizes that are only compared with a limit.
u64 times(u64 a, u64 b) {
    const u128 p = u128(a) * b;
    return p > UINT64_MAX ? UINT64_MAX : u64(p);
}
u64 plus(u64 a, u64 b) { return a + b < a ? UINT64_MAX : a + b; }

u64 to_u64(const mpz_class &x) {
    u64 out = 0;
    mpz_export(&out, nullptr, 1, sizeof(out), 0, 0, x.get_mpz_t());
    return out;
}
// unsigned long has 32 bits on some platforms, so not mpz_fdiv_ui
u64 residue(const mpz_class &x, const mpz_class &prime) {
    mpz_class r;
    mpz_fdiv_r(r.get_mpz_t(), x.get_mpz_t(), prime.get_mpz_t());
    return to_u64(r);
}

// Residues modulo an odd prime below 2^62, in Montgomery form.
struct Field {
    u64 p, ninv, r2, one;
    explicit Field(u64 prime) : p(prime) {
        u64 inv = p; // correct to 3 bits; each step doubles that
        for (int i = 0; i < 6; ++i) inv *= 2 - p * inv;
        ninv = 0 - inv;
        one = u64((u128(1) << 64) % p);
        r2 = u64(u128(one) * one % p);
    }
    u64 reduce(u128 t) const {
        const u64 m = u64(t) * ninv;
        const u64 r = u64((t + u128(m) * p) >> 64);
        return r >= p ? r - p : r;
    }
    u64 mul(u64 a, u64 b) const { return reduce(u128(a) * b); }
    u64 add(u64 a, u64 b) const {
        const u64 s = a + b;
        return s >= p ? s - p : s;
    }
    u64 enter(u64 x) const { return mul(x % p, r2); }
    u64 leave(u64 x) const { return reduce(x); }
    u64 inverse(u64 x) const {
        u64 result = one;
        for (u64 e = p - 2; e; e >>= 1, x = mul(x, x))
            if (e & 1) result = mul(result, x);
        return result;
    }
};

// The largest prime below x. Below 2^64 the test of GMP has no false positive.
u64 prime_below(u64 x) {
    for (x -= 1 + (x & 1);; x -= 2)
        if (mpz_probab_prime_p(circuit::integer(x).get_mpz_t(), 30)) return x;
}

// The distinct rationals of the tables. A cell holds the number of one: 0 is 0 and 1 is 1.
class Values {
    u64 stored = 0;
    static u64 limbs(const mpq_class &q) {
        return mpz_size(q.get_num_mpz_t()) + mpz_size(q.get_den_mpz_t());
    }
    std::vector<mpq_class> list;
    std::unordered_multimap<u64, u32> index;
    std::unordered_map<u64, u32> products;

    static u64 hash(const mpq_class &q) {
        const u64 a = mpz_get_ui(q.get_num_mpz_t()), b = mpz_get_ui(q.get_den_mpz_t());
        u64 h = (a + 0x9e3779b97f4a7c15ULL * (b + u64(mpz_sgn(q.get_num_mpz_t()) + 1))) * 0xbf58476d1ce4e5b9ULL;
        return h ^ (h >> 31);
    }

  public:
    Values() {
        list.emplace_back(0);
        list.emplace_back(1);
    }
    size_t size() const { return list.size(); }
    const mpq_class &operator[](u32 id) const { return list[id]; }

    u32 intern(const mpq_class &q, Budget &budget) {
        if (q == 0) return 0;
        if (q == 1) return 1;
        budget.charge(limbs(q));
        const u64 h = hash(q);
        for (auto [it, end] = index.equal_range(h); it != end; ++it)
            if (list[it->second] == q) return it->second;
        if (list.size() >= none) decline("too many distinct values");
        budget.charge(16);
        stored += 24 + limbs(q);
        if (stored > (1ULL << 21)) decline("value storage");
        list.push_back(q);
        index.emplace(h, u32(list.size() - 1));
        return u32(list.size() - 1);
    }

    u32 multiply(u32 a, u32 b, Budget &budget) {
        if (!a || !b) return 0;
        if (a == 1) return b;
        if (b == 1) return a;
        if (a > b) std::swap(a, b);
        const u64 key = u64(a) << 32 | b;
        if (const auto it = products.find(key); it != products.end()) return it->second;
        budget.charge(16);
        const u64 x = limbs(list[a]), y = limbs(list[b]);
        if (stored + x + y + 24 > (1ULL << 21)) decline("product storage");
        budget.charge(x * y);
        const u32 id = intern(mpq_class(list[a] * list[b]), budget);
        products.emplace(key, id);
        return id;
    }
};

// A domain is a set of variables with a list of values, one of which holds:
// an exactly-one group of literals (value i: its literal i is true, the others
// false), or a single variable (value 0: false, value 1: true).
struct Domains {
    std::vector<u32> of, pos;    // by variable: its domain, and which member it is
    std::vector<u32> first;      // by domain: its first value; one entry more
    std::vector<int> member;     // by value: the literal that is true only there
    std::vector<u32> compact;    // by value: its index among the allowed ones
    std::vector<u32> size;       // by domain: allowed values
    std::vector<double> log_size;
    std::vector<uint8_t> hidden; // by domain
    std::vector<uint8_t> plain;  // by domain: a single variable

    explicit Domains(unsigned variables) : of(variables + 1, none), pos(variables + 1), first{0} {}
    u32 count() const { return u32(hidden.size()); }

    void add(const Clause &literals, bool is_hidden, bool is_plain) {
        const u32 d = count();
        for (size_t i = 0; i < literals.size(); ++i) {
            of[var_of(literals[i])] = d;
            pos[var_of(literals[i])] = u32(i);
            member.push_back(literals[i]);
        }
        first.push_back(u32(member.size()));
        hidden.push_back(is_hidden);
        plain.push_back(is_plain);
    }
    double bits(const std::vector<u32> &scope) const {
        double b = 0;
        for (u32 d : scope) b += log_size[d];
        return b;
    }
    u64 cells(const std::vector<u32> &scope) const {
        u64 c = 1;
        for (u32 d : scope) c = times(c, size[d]);
        return c;
    }
};

// The assignments of some domains on which a set of literals is true:
// a product of one set of values per domain, domains ascending.
struct Cube {
    std::vector<u32> doms, start, vals; // vals[start[j] .. start[j+1]) belong to doms[j]
    u64 cells = 1;
    std::vector<std::pair<u32, u32>> entries; // scratch
    std::vector<u32> excluded;

    // False: on no assignment. A domain that all allowed values of are in is left out.
    bool build(const Domains &dom, const Clause &truths, Budget &budget) {
        doms.clear();
        vals.clear();
        start.assign(1, 0);
        cells = 1;
        entries.clear();
        for (int l : truths) {
            const u32 v = u32(var_of(l)), d = dom.of[v], i = dom.pos[v];
            entries.emplace_back(d, 2 * i + (dom.member[dom.first[d] + i] == l));
        }
        std::sort(entries.begin(), entries.end());
        for (size_t a = 0, b; a < entries.size(); a = b) {
            const u32 d = entries[a].first, f = dom.first[d], n = dom.first[d + 1] - f;
            u32 only = none;
            bool empty = false;
            excluded.clear();
            for (b = a; b < entries.size() && entries[b].first == d; ++b) {
                const u32 i = entries[b].second >> 1;
                if (!(entries[b].second & 1)) excluded.push_back(i); // sorted, as the entries are
                else if (only == none) only = i;
                else if (only != i) empty = true;
            }
            if (empty) return false;
            if (only != none) {
                if (dom.compact[f + only] == none || std::binary_search(excluded.begin(), excluded.end(), only)) return false;
                vals.push_back(dom.compact[f + only]);
            } else {
                budget.charge(n);
                size_t e = 0;
                for (u32 j = 0; j < n; ++j) {
                    while (e < excluded.size() && excluded[e] < j) ++e;
                    if (dom.compact[f + j] != none && (e == excluded.size() || excluded[e] != j))
                        vals.push_back(dom.compact[f + j]);
                }
            }
            const u32 kept = u32(vals.size()) - start.back();
            if (!kept) return false;
            if (kept == dom.size[d]) {
                vals.resize(start.back());
                continue;
            }
            doms.push_back(d);
            start.push_back(u32(vals.size()));
            cells = times(cells, kept);
        }
        return true;
    }
    void single(u32 d, u32 value) {
        doms.assign(1, d);
        start = {0, 1};
        vals.assign(1, value);
        cells = 1;
    }
};

// The factors before elimination: one table per set of domains.
struct Master {
    std::vector<u32> scope;
    u64 cells = 1, at = 0; // its cells are ids[at .. at + cells)
    bool weighted = false; // has a value other than 0 and 1
};

struct Store {
    std::vector<Master> tables;
    std::vector<u32> ids;
    std::unordered_map<std::string, u32> by_scope;
    u64 total = 0;
    std::vector<u64> stride; // scratch
    std::vector<u32> digit;

    // Multiply the cells of the cube by the value `r`.
    void apply(const Domains &dom, const Cube &cube, u32 r, Values &values, const Limits &limits, Budget &budget) {
        const size_t k = cube.doms.size();
        const std::string key(reinterpret_cast<const char *>(cube.doms.data()), k * sizeof(u32));
        auto [it, fresh] = by_scope.emplace(key, u32(tables.size()));
        if (fresh) {
            Master m;
            m.scope = cube.doms;
            m.cells = dom.cells(m.scope);
            m.at = ids.size();
            total = plus(total, m.cells);
            budget.charge(16 + k);
            if (!limits.plan_only) {
                if (m.cells > limits.table_cells || total > limits.live_cells)
                    decline("a factor of 2^" + std::to_string(int(dom.bits(m.scope))) + " cells");
                budget.charge(m.cells);
                ids.resize(ids.size() + m.cells, 1);
            }
            tables.push_back(std::move(m));
        }
        Master &m = tables[it->second];
        if (r) m.weighted = true;
        if (limits.plan_only) return;
        budget.charge(cube.cells + k + 32); // the 32: finding the table
        stride.resize(k);
        u64 s = 1;
        for (size_t j = k; j--;) {
            stride[j] = s;
            s *= dom.size[cube.doms[j]];
        }
        digit.assign(k, 0);
        u64 idx = 0;
        for (size_t j = 0; j < k; ++j) idx += u64(cube.vals[cube.start[j]]) * stride[j];
        for (;;) {
            u32 &cell = ids[m.at + idx];
            cell = values.multiply(cell, r, budget);
            size_t j = k;
            while (j--) {
                const u32 lo = cube.start[j], len = cube.start[j + 1] - lo;
                idx -= u64(cube.vals[lo + digit[j]]) * stride[j];
                if (++digit[j] < len) {
                    idx += u64(cube.vals[lo + digit[j]]) * stride[j];
                    break;
                }
                digit[j] = 0;
                idx += u64(cube.vals[lo]) * stride[j];
            }
            if (j == size_t(-1)) break;
        }
    }
};

struct Problem {
    Domains dom;
    Store store;
    Values values;
    std::vector<mpq_class> scalars; // constant factors of the total
    u64 free = 0;                   // more factors of 2
    explicit Problem(unsigned variables) : dom(variables) {}
};

// Steps 1 to 3 of the README: private gates, domains, tables.
void read(const Source &src, const Limits &limits, Budget &linear, Budget &budget, Stats &stats, Problem &P) {
    const unsigned n = src.variables;
    if (src.clauses >= none || n >= (1u << 30)) decline("too large");
    auto code = [](int l) { return 2 * size_t(var_of(l)) + (l < 0); };
    auto hidden = [&](int l) { return src.visible && !(*src.visible)[size_t(var_of(l))]; };
    auto weight = [&](int l) -> const mpq_class * {
        const mpq_class *w = src.weight(l);
        return w && *w != 1 ? w : nullptr;
    };
    Domains &dom = P.dom;
    Clause row, inputs;

    std::vector<int> out(n + 1);        // by variable: the output literal of its gate, or 0
    std::vector<u32> gate_clause(n + 1); // the clause with that literal
    std::vector<uint8_t> state(n + 1);   // 1: a gate output that is summed out, 2: an input of one
    std::vector<uint8_t> skip(src.clauses); // a clause of such a gate
    bool wide = false; // a weighted gate of two or more inputs
    {
        // A private output Y of an AND of k literals occurs in one clause of k+1
        // literals, and its negation in k binary clauses, one per input.
        std::vector<u32> occ(2 * size_t(n) + 2), bin(2 * size_t(n) + 2), last(2 * size_t(n) + 2), seen(n + 1, none);
        for (size_t i = 0; i < src.clauses; ++i) {
            src.row(i, row);
            linear.charge(row.size() + 1);
            if (row.empty()) decline("an empty clause");
            for (int l : row) {
                const size_t v = size_t(var_of(l));
                if (!v || v > n) decline("a literal out of range");
                if (seen[v] == i) decline("a variable twice in a clause");
                seen[v] = u32(i);
                const size_t c = code(l);
                ++occ[c];
                last[c] = u32(i);
                bin[c] += row.size() == 2;
            }
        }
        std::vector<u64> slot(n + 2);
        u64 total = 0;
        for (unsigned v = 1; v <= n; ++v) {
            slot[v] = total;
            for (int y : {int(v), -int(v)}) {
                const size_t c = code(y), nc = code(-y);
                if (occ[c] != 1 || bin[nc] != occ[nc] || src.size(last[c]) != size_t(occ[nc]) + 1) continue;
                out[v] = y;
                gate_clause[v] = last[c];
                total += occ[nc];
                break;
            }
        }
        slot[n + 1] = total;
        if (src.visible)
            for (unsigned v = 1; v <= n; ++v)
                if (hidden(int(v)) && (weight(int(v)) || weight(-int(v)))) decline("a weight on a hidden variable");
        linear.charge(4 * u64(n) + src.clauses);
        // The other literal of each binary clause with the negated output of a candidate.
        std::vector<int> other(total);
        std::vector<u32> where(total);
        {
            std::vector<u64> fill(slot.begin(), slot.end() - 1);
            for (size_t i = 0; i < src.clauses && total; ++i) {
                if (src.size(i) != 2) continue;
                src.row(i, row);
                for (int s = 0; s < 2; ++s) {
                    const size_t v = size_t(var_of(row[s]));
                    if (out[v] != -row[s]) continue;
                    other[fill[v]] = row[1 - s];
                    where[fill[v]++] = u32(i);
                }
            }
        }
        for (unsigned v = 1; v <= n; ++v) {
            if (!out[v]) continue;
            const int y = out[v];
            src.row(gate_clause[v], row);
            inputs.clear();
            for (int l : row)
                if (l != y) inputs.push_back(-l);
            std::sort(inputs.begin(), inputs.end());
            std::sort(other.begin() + slot[v], other.begin() + slot[v + 1]);
            linear.charge(2 * inputs.size() + 1);
            bool ok = inputs.size() == slot[v + 1] - slot[v] && std::equal(inputs.begin(), inputs.end(), other.begin() + slot[v]);
            // Two outputs that define each other: only one of them goes. A visible
            // output is a function of the visible assignment only if its inputs are.
            ok = ok && state[v] != 2;
            for (int l : inputs) ok = ok && state[size_t(var_of(l))] != 1 && (hidden(y) || !hidden(l));
            if (!ok) {
                out[v] = 0;
                continue;
            }
            state[v] = 1;
            for (int l : inputs) state[size_t(var_of(l))] = 2;
            skip[gate_clause[v]] = 1;
            for (u64 j = slot[v]; j < slot[v + 1]; ++j) skip[where[j]] = 1;
            ++stats.gates;
            stats.weighted_gates += weight(y) || weight(-y);
            wide = wide || (inputs.size() >= 2 && (weight(y) || weight(-y)));
        }
    }
    // A weighted unit or equivalence alone is no reason for tables: Arjun and
    // the other routes take it at least as well.
    if (!wide) decline("no weighted private gate output of two or more inputs");

    // The other clauses. Those of two literals tell which literals exclude each other.
    std::vector<u32> rest;
    std::vector<u64> pairs;
    std::vector<uint8_t> used(n + 1); // in a clause that is left, or an input of a gate
    for (unsigned v = 1; v <= n; ++v) used[v] = state[v] == 2;
    auto pair_key = [&](int a, int b) {
        const u64 x = code(a), y = code(b);
        return std::min(x, y) << 32 | std::max(x, y);
    };
    for (size_t i = 0; i < src.clauses; ++i) {
        if (skip[i]) continue;
        src.row(i, row);
        linear.charge(row.size() + 1);
        rest.push_back(u32(i));
        for (int l : row) used[size_t(var_of(l))] = 1;
        if (row.size() == 2) pairs.push_back(pair_key(row[0], row[1]));
    }
    skip = {};
    std::sort(pairs.begin(), pairs.end());
    linear.charge(pairs.size());

    // Exactly-one groups: a clause whose literals exclude each other pairwise.
    // A variable is in at most one group, the first in the order of the clauses.
    for (u32 i : rest) {
        if (src.size(i) < 2) continue;
        src.row(i, row);
        const bool h = hidden(row[0]);
        bool ok = true;
        for (int l : row) ok = ok && dom.of[size_t(var_of(l))] == none && hidden(l) == h;
        for (size_t a = 0; a < row.size() && ok; ++a)
            for (size_t b = a + 1; b < row.size() && ok; ++b) {
                linear.charge(1);
                ok = std::binary_search(pairs.begin(), pairs.end(), pair_key(-row[a], -row[b]));
            }
        if (!ok) continue;
        dom.add(row, h, false);
        ++stats.groups;
    }
    pairs = {};
    for (unsigned v = 1; v <= n; ++v) {
        if (state[v] == 1 || dom.of[v] != none) continue;
        if (used[v]) {
            dom.add({-int(v), int(v)}, hidden(int(v)), true);
            dom.pos[v] = 1;
            continue;
        }
        // In no clause: both values, whatever the others are.
        if (hidden(int(v))) continue;
        const mpq_class *a = weight(-int(v)), *b = weight(int(v));
        if (!a && !b) ++P.free;
        else P.scalars.push_back((a ? *a : mpq_class(1)) + (b ? *b : mpq_class(1)));
    }
    stats.domains = dom.count();

    // Values that a unit clause rules out, and inputs of a gate whose output
    // has weight 0 when it is false: such a gate must fire.
    std::vector<uint8_t> allowed(dom.member.size(), 1);
    auto require = [&](int l) {
        const u32 v = u32(var_of(l)), d = dom.of[v], f = dom.first[d], i = dom.pos[v];
        if (dom.member[f + i] != l) {
            allowed[f + i] = 0;
            return;
        }
        linear.charge(dom.first[d + 1] - f);
        for (u32 j = f; j < dom.first[d + 1]; ++j)
            if (j != f + i) allowed[j] = 0;
    };
    for (u32 i : rest) {
        if (src.size(i) != 1) continue;
        src.row(i, row);
        require(row[0]);
    }
    auto never_false = [&](int y) {
        const mpq_class *a = weight(-y);
        return a && *a == 0;
    };
    for (unsigned v = 1; v <= n; ++v) {
        if (state[v] != 1 || hidden(int(v)) || !never_false(out[v])) continue;
        if (const mpq_class *b = weight(out[v])) P.scalars.push_back(*b);
        src.row(gate_clause[v], row);
        for (int l : row)
            if (l != out[v]) require(-l);
    }
    dom.compact.resize(dom.member.size());
    dom.size.resize(dom.count());
    for (u32 d = 0; d < dom.count(); ++d) {
        u32 c = 0;
        for (u32 j = dom.first[d]; j < dom.first[d + 1]; ++j) dom.compact[j] = allowed[j] ? c++ : none;
        if (!c) decline("the count is zero");
        dom.size[d] = c;
    }
    dom.log_size.resize(dom.count());
    double bits = 0;
    for (u32 d = 0; d < dom.count(); ++d) bits += dom.log_size[d] = std::log2(double(dom.size[d]));
    allowed = {};
    // The total can be as large as the number of assignments, which alone asks
    // for this many primes (step 5), and a pass has a step for every domain.
    if (!limits.plan_only && bits / 61 * dom.count() > double(budget.remaining()))
        decline("the elimination needs more than " + std::to_string(u64(bits / 61)) + " passes over " +
                std::to_string(dom.count()) + " domains");

    // The tables: a clause is 0 where its literals are all false, a gate is the
    // ratio of the two weights of its output where its inputs are all true.
    Cube cube;
    Clause truths;
    for (u32 i : rest) {
        src.row(i, row);
        truths.clear();
        for (int l : row) truths.push_back(-l);
        if (!cube.build(dom, truths, budget)) continue;
        if (cube.doms.empty()) decline("the count is zero");
        P.store.apply(dom, cube, 0, P.values, limits, budget);
    }
    for (unsigned v = 1; v <= n; ++v) {
        if (state[v] != 1 || hidden(int(v))) continue;
        const int y = out[v];
        const mpq_class *a = weight(-y), *b = weight(y);
        if ((!a && !b) || never_false(y)) continue;
        mpq_class r = b ? *b : mpq_class(1);
        if (a) {
            r /= *a;
            P.scalars.push_back(*a);
        }
        if (r == 1) continue;
        src.row(gate_clause[v], row);
        truths.clear();
        for (int l : row)
            if (l != y) truths.push_back(-l);
        if (!cube.build(dom, truths, budget)) continue;
        if (cube.doms.empty()) P.scalars.push_back(r);
        else P.store.apply(dom, cube, P.values.intern(r, budget), P.values, limits, budget);
    }
    // The weights of the variables of a domain, by value.
    std::vector<mpq_class> before, after;
    auto unary = [&](u32 d, u32 j, const mpq_class &w) {
        if (dom.compact[dom.first[d] + j] == none || w == 1) return;
        if (dom.size[d] == 1) {
            P.scalars.push_back(w);
            return;
        }
        cube.single(d, dom.compact[dom.first[d] + j]);
        P.store.apply(dom, cube, P.values.intern(w, budget), P.values, limits, budget);
    };
    for (u32 d = 0; d < dom.count(); ++d) {
        if (dom.hidden[d]) continue;
        const u32 f = dom.first[d], m = dom.first[d + 1] - f;
        if (dom.plain[d]) {
            for (u32 j = 0; j < 2; ++j)
                if (const mpq_class *w = weight(dom.member[f + j])) unary(d, j, *w);
            continue;
        }
        bool any = false, falses = false;
        for (u32 j = 0; j < m; ++j) {
            any = any || weight(dom.member[f + j]);
            falses = falses || weight(-dom.member[f + j]);
        }
        if (!any && !falses) continue;
        linear.charge(4 * u64(m));
        if (!falses) {
            for (u32 j = 0; j < m; ++j)
                if (const mpq_class *w = weight(dom.member[f + j])) unary(d, j, *w);
            continue;
        }
        // Value j: literal j is true and the others are false.
        before.assign(m + 1, 1);
        after.assign(m + 1, 1);
        for (u32 j = 0; j < m; ++j) {
            const mpq_class *w = weight(-dom.member[f + j]);
            before[j + 1] = w ? mpq_class(before[j] * *w) : before[j];
        }
        for (u32 j = m; j--;) {
            const mpq_class *w = weight(-dom.member[f + j]);
            after[j] = w ? mpq_class(after[j + 1] * *w) : after[j + 1];
        }
        for (u32 j = 0; j < m; ++j) {
            const mpq_class *w = weight(dom.member[f + j]);
            mpq_class value = before[j] * after[j + 1];
            if (w) value *= *w;
            unary(d, j, value);
        }
    }
    for (const auto &s : P.scalars)
        if (s == 0) decline("the count is zero");
    stats.tables = P.store.tables.size();
    stats.table_cells = P.store.total;
    stats.values = P.values.size();
}

// One table during the elimination.
struct Factor {
    std::vector<u32> scope;
    std::vector<u64> data;
    u64 cells = 1;
    u32 master = none; // the table of the store that it is, until its cells are needed
    bool weighted = false, live = true;
};

// Eliminates the domains one by one, each time the one whose tables span
// the fewest cells. Without a field it only adds up what that would cost.
class Elimination {
    const Domains &dom;
    const Store &store;
    const Limits &limits;
    Budget &budget;
    const Field *field;
    const std::vector<u64> *residues;
    std::vector<Factor> factors;
    std::vector<std::vector<u32>> holders; // by domain: the factors it is in
    std::vector<u32> version, mark;
    std::vector<uint8_t> done;
    u32 marker = 0;
    using Entry = std::tuple<double, u32, u32>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;
    std::vector<u32> joint, found, out;

    u64 gather(u32 d) {
        found.clear();
        joint.clear();
        ++marker;
        auto &h = holders[d];
        size_t kept = 0;
        u64 cost = 1;
        for (u32 f : h) {
            if (!factors[f].live) continue;
            h[kept++] = f;
            found.push_back(f);
            cost += factors[f].scope.size();
            for (u32 u : factors[f].scope)
                if (mark[u] != marker) {
                    mark[u] = marker;
                    joint.push_back(u);
                }
        }
        h.resize(kept);
        std::sort(joint.begin(), joint.end());
        budget.charge(cost);
        return cost;
    }

    // A hidden domain is quantified inside the sum over the visible ones: a
    // visible domain has to wait until no table joins it with a hidden one.
    void rank(u32 d) {
        gather(d);
        ++version[d];
        if (dom.hidden[d]) {
            for (u32 f : found)
                if (factors[f].weighted) decline("a weight depends on a hidden variable");
        } else {
            for (u32 u : joint)
                if (dom.hidden[u]) return;
        }
        queue.emplace(dom.bits(joint), d, version[d]);
    }

    void compute(u32 d, u64 out_cells, std::vector<u64> &result) {
        const size_t k = found.size(), m = out.size();
        const u32 values = dom.size[d];
        std::vector<const u64 *> table(k);
        std::vector<u64> step(k), strides(k * m), base(k);
        for (size_t t = 0; t < k; ++t) {
            Factor &f = factors[found[t]];
            if (f.master != none) {
                const Master &master = store.tables[f.master];
                f.data.resize(f.cells);
                for (u64 c = 0; c < f.cells; ++c) f.data[c] = (*residues)[store.ids[master.at + c]];
                f.master = none;
            }
            table[t] = f.data.data();
            u64 s = 1;
            for (size_t j = f.scope.size(); j--;) {
                const u32 u = f.scope[j];
                if (u == d) step[t] = s;
                else strides[t * m + size_t(std::lower_bound(out.begin(), out.end(), u) - out.begin())] = s;
                s *= dom.size[u];
            }
        }
        std::vector<u32> digit(m), extent(m);
        for (size_t j = 0; j < m; ++j) extent[j] = dom.size[out[j]];
        const bool exists = dom.hidden[d];
        result.resize(out_cells);
        for (u64 cell = 0; cell < out_cells; ++cell) {
            u64 sum = 0;
            for (u32 value = 0; value < values; ++value) {
                u64 x = table[0][base[0] + value * step[0]];
                for (size_t t = 1; t < k && x; ++t) x = field->mul(x, table[t][base[t] + value * step[t]]);
                sum = field->add(sum, x);
            }
            // at most `values` ones were added, fewer than the prime
            result[cell] = exists && sum ? field->one : sum;
            for (size_t j = m; j--;) {
                for (size_t t = 0; t < k; ++t) base[t] += strides[t * m + j];
                if (++digit[j] < extent[j]) break;
                for (size_t t = 0; t < k; ++t) base[t] -= strides[t * m + j] * extent[j];
                digit[j] = 0;
            }
        }
    }

    void eliminate(u32 d) {
        work = plus(work, gather(d));
        done[d] = 1;
        ++eliminated;
        if (!replay) order.push_back(d);
        if (found.empty()) {
            if (field && !dom.hidden[d]) scalar = field->mul(scalar, field->enter(dom.size[d]));
            return;
        }
        out.clear();
        for (u32 u : joint)
            if (u != d) out.push_back(u);
        const u64 joint_cells = dom.cells(joint), out_cells = dom.cells(out), cost = times(joint_cells, found.size());
        work = plus(work, cost);
        widest = std::max(widest, dom.bits(joint));
        u64 mine = 0, gathered = 0; // cells of the tables that go, and of those that were not in memory
        for (u32 f : found) (factors[f].master == none ? mine : gathered) += factors[f].cells;
        if (out_cells > limits.table_cells || plus(plus(live, gathered), out_cells) > limits.live_cells)
            decline("a table of 2^" + std::to_string(int(dom.bits(out))) + " cells after " + std::to_string(eliminated - 1) +
                    " of " + std::to_string(dom.count()) + " domains");
        peak = std::max(peak, plus(plus(live, gathered), out_cells));
        Factor result;
        result.scope = out;
        result.cells = out_cells;
        result.weighted = !dom.hidden[d];
        bool keep = !out.empty();
        if (field) {
            budget.charge(cost);
            compute(d, out_cells, result.data);
            // A table that is the same everywhere is a number.
            keep = false;
            for (u64 c = 1; c < out_cells && !keep; ++c) keep = result.data[c] != result.data[0];
            if (!keep) scalar = field->mul(scalar, result.data[0]);
        }
        for (u32 f : found) {
            factors[f].live = false;
            factors[f].data = {};
        }
        live -= std::min(live, mine);
        if (keep) {
            live = plus(live, out_cells);
            for (u32 u : out) holders[u].push_back(u32(factors.size()));
            factors.push_back(std::move(result));
        }
        if (!replay)
            for (u32 u : out) rank(u);
    }

  public:
    u64 scalar = 0;               // the product of the numbers, as a residue
    u64 work = 0, live = 0, peak = 0; // work: what one pass charges
    std::vector<u32> order;       // the domains as it eliminated them
    bool replay = false;
    double widest = 0;
    u64 eliminated = 0;

    Elimination(const Domains &domains, const Store &tables, const Limits &l, Budget &b, const Field *f,
                const std::vector<u64> *r)
        : dom(domains), store(tables), limits(l), budget(b), field(f), residues(r), holders(domains.count()),
          version(domains.count()), mark(domains.count()), done(domains.count()) {
        if (field) scalar = field->one;
        factors.reserve(store.tables.size());
        for (u32 t = 0; t < store.tables.size(); ++t) {
            const Master &m = store.tables[t];
            Factor f2;
            f2.scope = m.scope;
            f2.cells = m.cells;
            f2.master = t;
            f2.weighted = m.weighted;
            for (u32 u : m.scope) holders[u].push_back(t);
            factors.push_back(std::move(f2));
        }
    }

    // In the order of an earlier pass.
    void run(const std::vector<u32> &earlier) {
        replay = true;
        for (u32 d : earlier) eliminate(d);
    }

    void run() {
        for (u32 d = 0; d < dom.count(); ++d) rank(d);
        for (u32 left = dom.count(); left;) {
            if (queue.empty()) decline("no domain can be eliminated");
            const auto [key, d, v] = queue.top();
            queue.pop();
            if (done[d] || v != version[d]) continue;
            eliminate(d);
            --left;
        }
    }
};

// By halves, so that the factors of a long product stay of similar size.
template <class T> T product(const std::vector<T> &x, size_t lo, size_t hi) {
    if (hi == lo) return T(1);
    if (hi - lo == 1) return x[lo];
    const size_t mid = lo + (hi - lo) / 2;
    return T(product(x, lo, mid) * product(x, mid, hi));
}

// An upper bound on the bits of a product of positive integers, without the product.
struct Bits {
    u64 bits = 0;
    mpz_class part = 1;
    void multiply(const mpz_class &x) {
        part *= x;
        if (mpz_sizeinbase(part.get_mpz_t(), 2) > 4096) flush();
    }
    void flush() {
        bits += mpz_sizeinbase(part.get_mpz_t(), 2);
        part = 1;
    }
};

// Steps 4 and 5 of the README: the plan, then one elimination per prime.
mpq_class solve(Problem &P, const Limits &limits, Budget &budget, Stats &stats) {
    const Domains &dom = P.dom;
    // Table T times its denominator L_T is a table of integers of size at most
    // M_T. With D the product of the L_T, D times the sum is an integer N,
    // |N| <= (assignments of the domains) * (product of the M_T).
    std::vector<mpz_class> denominators;
    Bits bound;
    std::vector<u32> live;
    u64 reduction_work = 0, denominator_limbs = 0;
    if (!limits.plan_only) {
        std::vector<u32> stamp(P.values.size(), none), present;
        mpz_class lcm, size, x;
        for (u32 t = 0; t < P.store.tables.size(); ++t) {
            const Master &m = P.store.tables[t];
            present.clear();
            for (u64 c = 0; c < m.cells; ++c) {
                const u32 id = P.store.ids[m.at + c];
                if (stamp[id] == t) continue;
                if (stamp[id] == none) {
                    live.push_back(id);
                    reduction_work += 64 + mpz_size(P.values[id].get_den_mpz_t()) + mpz_size(P.values[id].get_num_mpz_t());
                }
                stamp[id] = t;
                present.push_back(id);
            }
            budget.charge(m.cells + 8 * present.size());
            lcm = 1;
            size = 1;
            for (u32 id : present) {
                budget.charge(mpz_size(lcm.get_mpz_t()) * mpz_size(P.values[id].get_den_mpz_t()));
                mpz_lcm(lcm.get_mpz_t(), lcm.get_mpz_t(), P.values[id].get_den_mpz_t());
            }
            if (lcm != 1) denominator_limbs += mpz_size(lcm.get_mpz_t());
            if (denominator_limbs > (1ULL << 20)) decline("denominator storage");
            for (u32 id : present) {
                budget.charge(mpz_size(lcm.get_mpz_t()) * (mpz_size(P.values[id].get_num_mpz_t()) + mpz_size(P.values[id].get_den_mpz_t())));
                x = abs(P.values[id].get_num()) * (lcm / P.values[id].get_den());
                if (x > size) size = x;
            }
            if (lcm != 1) denominators.push_back(lcm);
            bound.multiply(size);
            // A pass reads every table, so this many passes cannot fit: no need for the whole bound.
            if (times(bound.bits / 61, P.store.total) > budget.remaining())
                decline("the elimination needs more than " + std::to_string(bound.bits / 61) + " passes over 2^" +
                        std::to_string(int(std::log2(double(P.store.total)))) + " table cells");
        }
        for (u32 d = 0; d < dom.count(); ++d) bound.multiply(circuit::integer(dom.size[d]));
    }
    bound.flush();
    const mpz_class denominator = product(denominators, 0, denominators.size());
    // Every prime is above 2^61, and their product has to exceed 2 |N| < 2^(bits + 1).
    const u64 primes = (bound.bits + 1 + 60) / 61;
    stats.primes = primes;

    auto note = [&](const Elimination &e) {
        stats.eliminated = e.eliminated;
        stats.widest_log2 = e.widest;
        stats.peak_cells = e.peak;
        stats.pass_log2 = std::log2(double(std::max<u64>(e.work, 1)));
    };
    if (limits.plan_only) {
        // Without data: an upper bound, as no table is known to come out constant.
        Elimination plan(dom, P.store, limits, budget, nullptr, nullptr);
        try {
            plan.run();
        } catch (...) {
            note(plan);
            throw;
        }
        note(plan);
        decline("only the plan was asked for");
    }

    mpz_class total = 0, modulus = 1, big_prime, step;
    std::vector<u64> residues(P.values.size());
    std::vector<u32> order;
    u64 prime = u64(1) << 62;
    for (u64 found = 0; found < primes;) {
        prime = prime_below(prime);
        const Field field(prime);
        big_prime = circuit::integer(prime);
        bool usable = true;
        // Only final table entries need residues. Charge the growing CRT operands too.
        budget.charge(reduction_work + denominator_limbs + 8 * (found + 1));
        for (u32 id : live) {
            const u64 den = residue(P.values[id].get_den(), big_prime);
            if (!den) { usable = false; break; }
            u64 r = field.enter(residue(P.values[id].get_num(), big_prime));
            if (den != 1) r = field.mul(r, field.inverse(field.enter(den)));
            residues[id] = r;
        }

        if (!usable) continue;
        Elimination pass(dom, P.store, limits, budget, &field, &residues);
        if (!found) {
            // The first pass chooses the order, within its share of the work:
            // the others follow it and cost no more.
            u64 share = budget.remaining() / primes;
            share -= std::min<u64>(share, reduction_work);
            try {
                budget.limited(share, [&](Budget &) { pass.run(); });
            } catch (const circuit::OutOfBudget &) {
                note(pass);
                decline("the elimination needs " + std::to_string(primes) + " passes of more than 2^" +
                        std::to_string(int(std::log2(double(std::max<u64>(share, 1))))) + " cell operations");
            } catch (...) {
                note(pass);
                throw;
            }
            note(pass);
            order = std::move(pass.order);
        } else {
            pass.run(order);
        }
        const u64 r = field.leave(field.mul(pass.scalar, field.enter(residue(denominator, big_prime))));
        // total + modulus * step = r modulo the prime
        const u64 have = residue(total, big_prime), m = residue(modulus, big_prime);
        const u64 diff = r >= have ? r - have : r + prime - have;
        step = circuit::integer(field.leave(field.mul(field.enter(diff), field.inverse(field.enter(m)))));
        total += modulus * step;
        modulus *= big_prime;
        ++found;
    }
    if (2 * total > modulus) total -= modulus;
    mpq_class answer(total, denominator);
    answer.canonicalize();
    if (!P.scalars.empty()) answer *= product(P.scalars, 0, P.scalars.size());
    if (P.free) {
        mpz_class power;
        mpz_setbit(power.get_mpz_t(), P.free);
        answer *= power;
    }
    if (answer == 0) decline("the count is zero");
    return answer;
}

std::string summary(const Stats &s) {
    std::ostringstream o;
    o << "gates " << s.gates << " weighted " << s.weighted_gates << " domains " << s.domains << " groups " << s.groups
      << " tables " << s.tables << " cells " << s.table_cells << " values " << s.values << " primes " << s.primes
      << " pass 2^" << std::lround(s.pass_log2) << " widest 2^" << std::lround(s.widest_log2) << " peak cells " << s.peak_cells;
    return o.str();
}
} // namespace

std::optional<Answer> count(const Source &source, const Limits &limits, Budget &budget, std::string &detail, Stats *stats) {
    Stats local;
    Stats &s = stats ? *stats : local;
    s = {};
    // Finding the gates and the groups is a few passes over the clauses.
    u64 size = u64(source.variables) + source.clauses;
    for (size_t i = 0; i < source.clauses; ++i) size += source.size(i);
    Budget linear(plus(1024, times(64, size)));
    try {
        Problem problem(source.variables);
        try {
            read(source, limits, linear, budget, s, problem);
        } catch (...) {
            s.read_work = linear.used();
            throw;
        }
        s.read_work = linear.used();
        Answer answer{solve(problem, limits, budget, s), true};
        detail = summary(s);
        return answer;
    } catch (const Decline &d) {
        detail = d.why;
    } catch (const circuit::OutOfBudget &) {
        detail = "work limit";
    }
    if (s.gates) detail += " | " + summary(s);
    return {};
}

} // namespace GanakInt::factor
