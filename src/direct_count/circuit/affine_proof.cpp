// SPDX-License-Identifier: MIT

// Finds the parity equations in the clauses and writes the count proof for the method of affine.cpp: eliminations
// (rule `E`) and case splits. Follows the checker's rules exactly: proof lines name constraints by their position.

#include "affine_proof.hpp"
#include "affine_forms.hpp"
#include "truth_table.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <deque>
#include <iterator>
#include <map>
#include <numeric>
#include <span>
#include <tuple>

namespace GanakInt::circuit {
namespace {

struct Limit {};
constexpr size_t max_text = size_t(1) << 30;

class Writer {
    Budget &budget;

public:
    std::string text;
    explicit Writer(Budget &b) : budget(b) {}
    void word(const char *s) {
        text += s;
        text += ' ';
    }
    void number(uint64_t x) {
        budget.charge(2);
        text += std::to_string(x);
        text += ' ';
        if (text.size() > max_text) throw Limit{};
    }
    void list(const std::vector<int> &xs) {
        for (int x : xs) number(uint64_t(x));
        number(0);
    }
    void form(const Form &f) {
        number(f.constant);
        list(f.vars);
    }
    void end() { text.back() = '\n'; }
};

// A form is true iff the parity of its variables differs from `constant`.
Form literal(int l) { return {{var_of(l)}, l < 0}; }
Disjunction disjunction(const Clause &cl) {
    Disjunction d;
    d.reserve(cl.size());
    for (int l : cl) d.push_back(literal(l));
    return d;
}

// Replaces the clauses by parity equations and clauses.
class Rewriter {
    struct Item {
        Clause cl;
        int id;
    };
    const Formula &formula;
    Budget &budget;
    Writer &out;
    std::vector<Item> items;
    std::vector<int> equations;
    std::map<Form, int> known;
    std::vector<Disjunction> added;
    // A constraint that is false whenever this one is: itself if in use, 0 if always true.
    std::vector<int> stands;
    std::vector<uint8_t> repeats;
    int contradiction = 0;

    int add(Disjunction con, const std::vector<int> &scope, const std::vector<int> &hints) {
        out.word("a");
        out.number(con.size());
        for (const Form &f : con) out.form(f);
        out.list(scope);
        out.list(hints);
        out.end();
        added.push_back(std::move(con));
        stands.push_back(int(stands.size()));
        return stands.back();
    }

    // The checker's order: the first variable changes last, true before false.
    // Bit j of a point is the value of scope[j].
    template <class F> std::vector<int> hints(unsigned width, const std::vector<int> &who, F fails) {
        budget.charge((uint64_t(1) << width) * 4);
        std::vector<int> r;
        for (unsigned t = 0; t < (1u << width); ++t) {
            unsigned x = 0;
            for (unsigned j = 0; j < width; ++j) x |= (~t >> (width - 1 - j) & 1) << j;
            if (fails(x)) r.push_back(who[x]);
        }
        return r;
    }

    void extract(const Clause &scope, std::vector<std::pair<unsigned, int>> &points,
                 const std::vector<unsigned> &occurrences) {
        const unsigned width = unsigned(scope.size()), limit = 1u << width;
        auto keep = [&](unsigned point, int id) {
            Clause cl = scope;
            for (unsigned j = 0; j < width; ++j)
                if (point >> j & 1) cl[j] = -cl[j];
            items.push_back({std::move(cl), id});
        };
        if (points.size() < limit / 2) {
            for (auto [x, id] : points) keep(x, id);
            return;
        }
        budget.charge(uint64_t(limit + width) * width);
        std::vector<int> who(limit);
        for (auto [x, id] : points) who[x] = id;
        if (points.size() == limit) {
            contradiction = add({}, scope, hints(width, who, [](unsigned) { return true; }));
            return;
        }

        // As in affine_recovery.hpp: the hull of the allowed points, with frequent variables free.
        std::array<unsigned, max_point_width> order{}, rows{};
        std::iota(order.begin(), order.begin() + width, 0u);
        std::stable_sort(order.begin(), order.begin() + width, [&](unsigned a, unsigned b) {
            return occurrences[scope[a]] > occurrences[scope[b]];
        });
        const auto reduce = [&](unsigned x) {
            for (unsigned j = 0; j < width; ++j)
                if (x >> order[j] & 1) x ^= rows[order[j]];
            return x;
        };
        unsigned origin = limit, rank = 0;
        for (unsigned x = 0; x < limit; ++x) {
            if (who[x]) continue;
            if (origin == limit) origin = x;
            if (const unsigned row = reduce(x ^ origin)) {
                unsigned j = 0;
                while (!(row >> order[j] & 1)) ++j;
                rows[order[j]] = row;
                if (++rank == width) {
                    for (auto [p, id] : points) keep(p, id);
                    return;
                }
            }
        }
        const unsigned rhs = reduce(origin);
        struct Equation {
            unsigned mask;
            bool value;
            int id;
        };
        std::vector<Equation> found;
        unsigned dependent = 0;
        const auto fails = [](const Equation &e, unsigned x) {
            return bool(std::popcount(x & e.mask) & 1) != e.value;
        };
        for (unsigned i = 0; i < width; ++i) {
            if (rows[i]) continue;
            dependent |= 1u << i;
            Equation e{0, bool(rhs >> i & 1), 0};
            Form f{{}, !e.value};
            for (unsigned j = 0; j < width; ++j)
                if (reduce(1u << j) >> i & 1) {
                    e.mask |= 1u << j;
                    f.vars.push_back(scope[j]);
                }
            auto [at, fresh] = known.try_emplace(f, 0);
            if (fresh) {
                const int id = points.front().second;
                const bool unit = width == 1 && !repeated(id);
                at->second = unit ? id : add({f}, scope, hints(width, who, [&](unsigned x) { return fails(e, x); }));
                equations.push_back(at->second);
            }
            e.id = at->second;
            found.push_back(e);
        }
        ++hulls;
        for (auto [point, id] : points) {
            const auto e = std::find_if(found.begin(), found.end(), [&](const auto &q) { return fails(q, point); });
            if (e != found.end()) {
                stands[id] = e->id;
                continue;
            }
            const unsigned fixed = (limit - 1) & ~dependent;
            Clause cl;
            for (unsigned j = 0; j < width; ++j)
                if (fixed >> j & 1) cl.push_back(point >> j & 1 ? -scope[j] : scope[j]);
            const int shorter = add(disjunction(cl), scope, hints(width, who, [&, p = point](unsigned x) {
                                        return !((x ^ p) & fixed);
                                    }));
            stands[id] = shorter;
            items.push_back({std::move(cl), shorter});
        }
    }

    void tables() {
        std::vector<unsigned> occurrences(formula.n + 1);
        std::map<Clause, std::vector<std::pair<unsigned, int>>> groups;
        std::vector<Item> in;
        in.swap(items);
        for (auto &item : in) {
            budget.charge(4 + 4 * item.cl.size());
            for (int l : item.cl) ++occurrences[var_of(l)];
            if (item.cl.size() > max_point_width) {
                items.push_back(std::move(item));
                continue;
            }
            const auto point = forbidden_point(item.cl);
            groups[std::move(item.cl)].emplace_back(*point, item.id);
        }
        for (auto &[scope, points] : groups) {
            budget.charge(points.size() * std::bit_width(points.size()) + 1);
            std::sort(points.begin(), points.end());
            size_t kept = 0;
            for (auto [x, id] : points) {
                if (kept && points[kept - 1].first == x)
                    stands[id] = points[kept - 1].second;
                else
                    points[kept++] = {x, id};
            }
            points.resize(kept);
            extract(scope, points, occurrences);
            if (contradiction) return;
        }
    }

    // Candidate core | a or core | a | b, as in affine_recovery.hpp.
    static constexpr size_t guard_width = 10, max_tails = 32;
    struct Candidate {
        std::array<int, guard_width - 1> core{};
        unsigned row;
        int a, b, id;
    };
    struct Step {
        int lit;
        int row = 0;     // constraint core | lit or core | -trail[from] | lit
        int from = -1;
    };

    static bool propagate(std::span<const Candidate> group, int assumption, std::vector<Step> &trail, Step &clash,
                          int &against) {
        trail.clear();
        auto enqueue = [&](Step s) {
            for (size_t i = 0; i < trail.size(); ++i) {
                if (trail[i].lit == s.lit) return true;
                if (trail[i].lit == -s.lit) {
                    clash = s;
                    against = int(i);
                    return false;
                }
            }
            trail.push_back(s);
            return true;
        };
        if (assumption) enqueue({assumption});
        for (const auto &p : group)
            if (!p.b && !enqueue({p.a, p.id})) return true;
        for (size_t i = 0; i < trail.size(); ++i)
            for (const auto &p : group) {
                if (!p.b) continue;
                const int l = trail[i].lit;
                if ((p.a == -l && !enqueue({p.b, p.id, int(i)})) || (p.b == -l && !enqueue({p.a, p.id, int(i)})))
                    return true;
            }
        return false;
    }

    // `core` from core | v and core | -v, up to literals that are false with core.
    int resolve(const Clause &core, int v, int with, int without) {
        std::vector<int> scope;
        for (int l : core) scope.push_back(var_of(l));
        scope.push_back(var_of(v));
        return add(disjunction(core), scope, v > 0 ? std::vector{without, with} : std::vector{with, without});
    }

    int refute(Clause core, int assumption, const std::vector<Step> &trail, const Step &clash, int against) {
        if (assumption) core.push_back(-assumption);
        // The constraint core | s.lit.
        auto unit = [&](auto &&self, const Step &s) -> int {
            if (s.from < 0 || !trail[s.from].row) return s.row;
            const int before = self(self, trail[s.from]);
            Clause cl = core;
            if (s.lit != -assumption) cl.push_back(s.lit);
            return resolve(cl, trail[s.from].lit, before, s.row);
        };
        const int last = unit(unit, clash);
        if (!trail[against].row) return last; // against the assumption itself
        const int first = unit(unit, trail[against]);
        return resolve(core, clash.lit, last, first);
    }

    bool shorten() {
        constexpr size_t max_candidates = 262144;
        if (items.size() < 2 || items.size() > 32768) return false;
        size_t count = 0;
        for (const auto &item : items) {
            const auto k = item.cl.size();
            if (k >= 3 && k <= guard_width) count += k + (k > 3 ? k * (k - 1) / 2 : 0);
        }
        budget.charge(items.size() + count * (guard_width + std::bit_width(count)));
        if (!count || count > max_candidates) return false;
        std::vector<Candidate> parts;
        parts.reserve(count);
        for (unsigned row = 0; row < items.size(); ++row) {
            const auto &[cl, id] = items[row];
            const size_t k = cl.size();
            if (k < 3 || k > guard_width) continue;
            for (size_t i = 0; i < k; ++i)
                for (size_t j = i; j < (k > 3 ? k : i + 1); ++j) {
                    Candidate &p = parts.emplace_back();
                    p.row = row;
                    p.id = id;
                    p.a = cl[i];
                    p.b = j == i ? 0 : cl[j];
                    size_t d = 0;
                    for (size_t h = 0; h < k; ++h)
                        if (h != i && h != j) p.core[d++] = cl[h];
                }
        }
        std::sort(parts.begin(), parts.end(), [](const Candidate &a, const Candidate &b) {
            return std::tie(a.core, a.row, a.a, a.b) < std::tie(b.core, b.row, b.a, b.b);
        });

        bool any = false;
        size_t unit_work = 8000000, binary_work = 2000000;
        std::vector<Step> trail, trail2;
        for (size_t i = 0, end; i < parts.size(); i = end) {
            end = i + 1;
            while (end < parts.size() && parts[end].core == parts[i].core) ++end;
            const size_t n = end - i;
            if (n < 2 || n > max_tails) continue;
            const std::span<const Candidate> group(parts.data() + i, n);
            const bool units = std::any_of(group.begin(), group.end(), [](const auto &p) { return !p.b; });
            if (!units && n < 4) continue;
            const size_t cost = 4 * (n + 1) * (n + 1) * (units ? 1 : 2 * n);
            size_t &left = units ? unit_work : binary_work;
            if (cost > left) continue;
            left -= cost;
            budget.charge(cost);
            const Clause core(group[0].core.begin(), std::find(group[0].core.begin(), group[0].core.end(), 0));
            if (std::none_of(group.begin(), group.end(),
                             [&](const auto &p) { return core.size() < items[p.row].cl.size(); }))
                continue;
            Step clash{}, clash2{};
            int against = 0, against2 = 0, id = 0;
            if (units) {
                if (propagate(group, 0, trail, clash, against)) id = refute(core, 0, trail, clash, against);
            } else {
                for (const auto &p : group)
                    if (propagate(group, p.a, trail, clash, against) &&
                        propagate(group, -p.a, trail2, clash2, against2)) {
                        const int no = refute(core, p.a, trail, clash, against);
                        const int yes = refute(core, -p.a, trail2, clash2, against2);
                        id = resolve(core, p.a, yes, no);
                        break;
                    }
            }
            if (!id) continue;
            any = true;
            for (const auto &p : group) {
                auto &item = items[p.row];
                if (core.size() < item.cl.size()) {
                    item = {core, id};
                    stands[p.id] = id;
                    ++shortened;
                }
            }
        }
        return any;
    }

    bool repeated(int id) const { return id <= int(formula.clauses.size()) && repeats[id]; }

public:
    unsigned hulls = 0, shortened = 0;
    size_t num_equations() const { return equations.size(); }
    size_t num_clauses() const { return items.size(); }

    Rewriter(const Formula &f, Budget &b, Writer &w) : formula(f), budget(b), out(w) {}

    std::vector<Disjunction> run() {
        const int num = int(formula.clauses.size());
        stands.resize(num + 1);
        repeats.resize(num + 1);
        std::vector<int> marks(formula.n + 1);
        for (int id = 1; id <= num; ++id) {
            Clause cl = formula.clauses[id - 1];
            budget.charge(1 + 4 * cl.size());
            if (!normalize_clause(cl, marks)) continue;
            stands[id] = id;
            repeats[id] = cl.size() < formula.clauses[id - 1].size();
            if (cl.empty() && !contradiction) contradiction = id;
            items.push_back({std::move(cl), id});
        }
        if (!contradiction) tables();
        if (!contradiction && shorten()) tables();

        std::vector<int> keep;
        if (contradiction) {
            keep = {contradiction};
            for (int id = 1; id <= num; ++id)
                if (stands[id] && id != contradiction) stands[id] = contradiction;
        } else {
            for (auto &item : items)
                if (repeated(item.id) && item.cl.size() <= max_point_width) {
                    std::vector<int> scope;
                    for (int l : item.cl) scope.push_back(var_of(l));
                    budget.charge(uint64_t(1) << scope.size());
                    item.id = stands[item.id] = add(disjunction(item.cl), scope, {item.id});
                }
            keep = equations;
            for (const auto &item : items) keep.push_back(item.id);
        }
        out.word("k");
        out.list(keep);
        out.end();
        std::vector<uint8_t> kept(stands.size());
        for (int id : keep) kept[id] = 1;
        for (int id = 1; id <= num; ++id) {
            if (kept[id]) continue;
            int m = id;
            while (m && !kept[m]) m = stands[m];
            out.word("d");
            out.number(uint64_t(id));
            out.number(uint64_t(m));
            out.end();
        }
        std::vector<Disjunction> r;
        for (int id : keep) r.push_back(id <= num ? disjunction(formula.clauses[id - 1]) : added[id - num - 1]);
        return r;
    }
};

class Prover {
    struct Entry {
        uint32_t at; // in pool
        bool unit;
        uint64_t vars; // bit v % 64 is set for every variable v
        uint32_t row = 0; // where it was before the line `E` that is being built
        bool changed = false; // since then
    };
    using Constraints = std::vector<Entry>;
    // Stack discipline: every visit removes what it added.
    std::deque<Disjunction> pool;
    std::vector<unsigned> occurrences;
    std::vector<int> parent, number;
    std::vector<std::pair<int, uint32_t>> batch; // of the line `E`: variable and row
    std::vector<uint64_t> in_batch; // by variable: the last batch with it in an equation
    uint64_t batches = 0;
    Budget &budget;
    Writer &out;
    size_t live = 0;
    static constexpr unsigned max_depth = 4096;
    static constexpr uint64_t max_nodes = 100000;
    static constexpr size_t max_live = 64000000;

    static size_t size(const Disjunction &d) {
        size_t r = 8;
        for (const Form &f : d) r += 8 + f.vars.size();
        return r;
    }

    Entry store(Disjunction d) {
        Entry e{uint32_t(pool.size()), d.size() == 1, 0};
        for (const Form &f : d)
            for (int v : f.vars) e.vars |= uint64_t(1) << (v % 64);
        const size_t s = size(d);
        budget.charge(s);
        if ((live += s) > max_live) throw Limit{};
        pool.push_back(std::move(d));
        return e;
    }

    void forget(size_t to) {
        for (; pool.size() > to; pool.pop_back()) live -= size(pool.back());
    }

    void occur(const Disjunction &d, int by) {
        for (const Form &f : d)
            for (int v : f.vars) occurrences[v] += unsigned(by);
    }

    // The constraint given that g is true, without x. None if it is always true.
    std::optional<Disjunction> substitute(const Disjunction &in, const Form &g, int x) {
        Disjunction r;
        for (const Form &f : in) {
            Form h;
            if (std::binary_search(f.vars.begin(), f.vars.end(), x)) {
                budget.charge(f.vars.size() + g.vars.size());
                std::set_symmetric_difference(f.vars.begin(), f.vars.end(), g.vars.begin(), g.vars.end(),
                                              std::back_inserter(h.vars));
                h.constant = f.constant == g.constant;
            } else
                h = f;
            if (h.vars.empty()) {
                if (h.constant) return {};
                continue;
            }
            budget.charge(r.size() + 1);
            const auto same = std::find_if(r.begin(), r.end(), [&](const Form &q) { return q.vars == h.vars; });
            if (same == r.end())
                r.push_back(std::move(h));
            else if (same->constant != h.constant)
                return {};
        }
        return r;
    }

    void write_batch() {
        if (batch.empty()) return;
        out.word("E");
        for (auto [x, row] : batch) {
            out.number(uint64_t(x));
            out.number(row);
        }
        out.number(0);
        out.end();
        batch.clear();
    }

    // No equation of a batch may have the variable of another one.
    void add_to_batch(Constraints &R, size_t i, int x) {
        if (batch.empty()) {
            ++batches;
            budget.charge(R.size());
            for (size_t k = 0; k < R.size(); ++k) {
                R[k].row = uint32_t(k);
                R[k].changed = false;
            }
        }
        batch.emplace_back(x, R[i].row);
        for (int v : pool[R[i].at].front().vars) in_batch[v] = batches;
    }

    // Returns false if a constraint became false.
    bool eliminate(Constraints &R, unsigned &dimensions, size_t base) {
        const bool r = eliminate_units(R, dimensions, base);
        write_batch();
        return r;
    }

    bool eliminate_units(Constraints &R, unsigned &dimensions, size_t base) {
        if (std::none_of(R.begin(), R.end(), [](const Entry &e) { return e.unit; })) return true;
        for (const Entry &e : R)
            for (const Form &f : pool[e.at])
                for (int v : f.vars) occurrences[v] = 0;
        for (const Entry &e : R) occur(pool[e.at], 1);
        while (true) {
            // Least fill: an equation with a variable of its own just goes away.
            size_t best = R.size();
            uint64_t cost = UINT64_MAX;
            int x = 0;
            budget.charge(R.size() / 4 + 1);
            for (size_t i = 0; i < R.size() && cost; ++i) {
                if (!R[i].unit || (!batch.empty() && R[i].changed)) continue;
                const auto &vars = pool[R[i].at].front().vars;
                budget.charge(vars.size());
                for (int v : vars) {
                    if (!batch.empty() && in_batch[v] == batches) continue;
                    const uint64_t c = uint64_t(vars.size() - 1) * (occurrences[v] - 1);
                    if (c < cost) {
                        cost = c;
                        best = i;
                        x = v;
                    }
                }
            }
            if (best == R.size()) {
                if (batch.empty()) return true;
                write_batch();
                continue;
            }
            const Form g = pool[R[best].at].front();
            add_to_batch(R, best, x);
            --dimensions;
            occur(pool[R[best].at], -1);
            // Repetitions in clauses of the file go away at the first elimination
            const bool all = !normal;
            size_t kept = 0;
            bool consistent = true;
            for (size_t i = 0; i < R.size(); ++i) {
                if (i == best) continue;
                const Entry e = R[i];
                const auto &old = pool[e.at];
                if (!all && (!(e.vars >> (x % 64) & 1) || std::none_of(old.begin(), old.end(), [&](const Form &f) {
                        return std::binary_search(f.vars.begin(), f.vars.end(), x);
                    }))) {
                    R[kept++] = e;
                    continue;
                }
                occur(old, -1);
                auto d = substitute(old, g, x);
                const bool changed = e.changed || (d && *d != old);
                if (e.at >= base) {
                    live -= size(old) - 8;
                    pool[e.at] = {};
                }
                if (!d) continue;
                occur(*d, 1);
                consistent &= !d->empty();
                R[kept] = store(std::move(*d));
                R[kept].row = e.row;
                R[kept++].changed = changed;
            }
            R.resize(kept);
            if (!consistent) return false;
        }
    }

    int root(int v) {
        while (parent[v] != v) v = parent[v] = parent[parent[v]];
        return v;
    }

    struct Part {
        Constraints R;
        std::vector<int> vars;
    };
    std::vector<Part> split_parts(const Constraints &R) {
        std::vector<int> all;
        for (const Entry &e : R) {
            const int first = pool[e.at].front().vars.front();
            for (const Form &f : pool[e.at]) {
                budget.charge(2 * f.vars.size());
                for (int v : f.vars) {
                    if (!parent[v]) {
                        parent[v] = v;
                        all.push_back(v);
                    }
                    parent[root(v)] = root(first);
                }
            }
        }
        std::vector<Part> parts;
        for (const Entry &e : R) {
            int &id = number[root(pool[e.at].front().vars.front())];
            if (!id) {
                parts.emplace_back();
                id = int(parts.size());
            }
            parts[id - 1].R.push_back(e);
        }
        std::sort(all.begin(), all.end());
        for (int v : all) parts[number[root(v)] - 1].vars.push_back(v);
        for (int v : all) number[v] = 0;
        for (int v : all) parent[v] = 0;
        return parts;
    }

    // Halves, so that the checker goes over every constraint only a few times.
    // Variables without constraints go to the last part.
    mpz_class product(std::span<Part> parts, unsigned free, unsigned depth) {
        if (parts.size() == 1) {
            const auto dimensions = unsigned(parts[0].vars.size()) + free;
            return visit(std::move(parts[0].R), dimensions, depth + 1);
        }
        const auto first = parts.first(parts.size() / 2);
        out.word("p");
        for (const auto &p : first)
            for (int v : p.vars) out.number(uint64_t(v));
        out.number(0);
        out.end();
        mpz_class r = product(first, 0, depth);
        r *= product(parts.subspan(first.size()), free, depth);
        return r;
    }

    mpz_class visit(Constraints R, unsigned dimensions, unsigned depth) {
        if (depth > max_depth || ++nodes > max_nodes) throw Limit{};
        const size_t base = pool.size();
        const size_t entries = R.size();
        if ((live += entries) > max_live) throw Limit{};
        mpz_class r = visit(R, dimensions, depth, base);
        forget(base);
        live -= entries;
        return r;
    }

    Disjunction negated_unit(const Form &f) { return {{f.vars, !f.constant}}; }

    mpz_class visit(Constraints &R, unsigned dimensions, unsigned depth, size_t base) {
        const bool empty = std::any_of(R.begin(), R.end(), [&](const Entry &e) { return pool[e.at].empty(); });
        if (empty || !eliminate(R, dimensions, base)) {
            out.word("f");
            out.end();
            return 0;
        }
        if (R.empty()) {
            out.word("t");
            out.end();
            return mpz_class(1) << dimensions;
        }
        if (auto parts = split_parts(R); parts.size() > 1) {
            for (const auto &p : parts) dimensions -= unsigned(p.vars.size());
            return product(parts, dimensions, depth);
        }

        constexpr size_t inclusion_exclusion = 14;
        if (R.size() <= inclusion_exclusion) {
            const Disjunction last = pool[R.back().at];
            R.pop_back();
            out.word("m");
            out.number(R.size());
            out.end();
            mpz_class all = visit(R, dimensions, depth + 1);
            Constraints fails;
            for (const Form &f : last) fails.push_back(store(negated_unit(f)));
            fails.insert(fails.end(), R.begin(), R.end());
            all -= visit(std::move(fails), dimensions, depth + 1);
            return all;
        }

        std::map<Clause, size_t> frequency;
        const Clause *best = nullptr;
        size_t score = 0;
        for (const Entry &e : R)
            for (const Form &f : pool[e.at]) {
                budget.charge(8 + f.vars.size());
                const size_t s = frequency[f.vars] += 1 + 32 / pool[e.at].size();
                if (s > score) {
                    score = s;
                    best = &f.vars;
                }
            }
        const Form split{*best, false};
        out.word("s");
        out.form(split);
        out.end();
        mpz_class total = 0;
        for (bool flip : {false, true}) {
            Constraints next{store({{split.vars, flip}})};
            next.insert(next.end(), R.begin(), R.end());
            total += visit(std::move(next), dimensions, depth + 1);
        }
        return total;
    }

    bool normal = true;

public:
    uint64_t nodes = 0;
    Prover(unsigned n, Budget &b, Writer &w)
        : occurrences(n + 1), parent(n + 1), number(n + 1), in_batch(n + 1), budget(b), out(w) {}

    mpz_class run(std::vector<Disjunction> cons, unsigned n) {
        Constraints R;
        for (auto &c : cons) {
            for (size_t i = 0; i < c.size() && normal; ++i) {
                budget.charge(i + 1);
                for (size_t j = 0; j < i; ++j) normal &= c[i].vars != c[j].vars;
            }
            R.push_back(store(std::move(c)));
        }
        if (R.empty() || pool[R.front().at].empty()) return visit(std::move(R), n, 0);
        auto parts = split_parts(R);
        for (const auto &p : parts) n -= unsigned(p.vars.size());
        return product(parts, n, 0);
    }
};

} // namespace

std::optional<CountProof> prove_affine(const Formula &formula, Budget &budget, std::string &detail) {
    Writer out(budget);
    try {
        out.word("count");
        out.number(1);
        out.end();
        budget.charge(formula.n + 1);
        Rewriter rewriter(formula, budget, out);
        auto constraints = rewriter.run();
        detail = "parity equations " + std::to_string(rewriter.num_equations()) + " other clauses " +
                 std::to_string(rewriter.num_clauses()) + " hulls " + std::to_string(rewriter.hulls) +
                 " shortened " + std::to_string(rewriter.shortened);
        Prover prover(formula.n, budget, out);
        mpz_class count = prover.run(std::move(constraints), formula.n);
        detail += " nodes " + std::to_string(prover.nodes);
        return CountProof{std::move(count), std::move(out.text)};
    } catch (const Limit &) {
        detail += ", too large";
    } catch (const OutOfBudget &) {
        detail += ", work limit";
    }
    return {};
}

} // namespace GanakInt::circuit
