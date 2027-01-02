// SPDX-License-Identifier: MIT
#include "count.hpp"

#include <array>
#include <bit>
#include <deque>
#include <map>
#include <numeric>
#include <tuple>
#include <unordered_map>

namespace GanakInt::elimination {
namespace {

using circuit::Budget;
using circuit::var_of;
using Key = std::vector<unsigned>;
using Cells = std::vector<mpz_class>;

constexpr unsigned width = 8;
constexpr unsigned max_vars = 200000, max_rows = 500000;

struct Decline {};
void require(bool ok) {
    if (!ok) throw Decline{};
}

uint64_t words(const mpz_class &x) {
    return (mpz_sizeinbase(x.get_mpz_t(), 2) + 63) / 64;
}

struct Hash {
    size_t operator()(const Key &k) const noexcept {
        uint64_t h = 0;
        for (auto v : k) h = (h ^ v) * 1099511628211ULL;
        return h;
    }
};

// The low bit refers to the smallest variable. Table numbers identify
// immutable arrays while referenced, including by search cache entries.
struct Factor {
    unsigned id = 0;
    std::array<unsigned, width> vars{};
    unsigned size = 0;
    bool operator<(const Factor &f) const { return std::tie(vars, id) < std::tie(f.vars, f.id); }
};
using Factors = std::vector<Factor>;

struct Reduced {
    unsigned id = 0;
    unsigned keep = 0;
};

struct Table {
    const Cells *cells;
    unsigned force, ones;
    uint64_t limbs;
    std::array<Reduced, 2 * width> restrictions{};
};

struct Tables {
    Budget &budget;
    std::map<Cells, unsigned> index;
    std::deque<Table> data;
    uint64_t bytes = 0;
    Key vacant;
    std::unordered_map<Key, Reduced, Hash> joins;
    uint64_t join_bytes = 0;

    explicit Tables(Budget &b) : budget(b) {
        data.push_back({}); // factor id zero denotes deletion
    }

    // Drop a coordinate iff both complete slices are identical. Its
    // variable stays live even when the last occurrence goes.
    Reduced make(Cells cells) {
        unsigned mask = unsigned(cells.size()) - 1;
        uint64_t limbs = 1;
        for (auto &x : cells) limbs = std::max(limbs, words(x));
        budget.charge((width + 1) * cells.size() * limbs);
        for (unsigned bit = (mask + 1) / 2; bit; bit >>= 1) {
            unsigned i = 0;
            while (i < cells.size() && cells[i] == cells[i ^ bit]) ++i;
            if (i != cells.size()) continue;
            unsigned out = 0;
            for (unsigned j = 0; j < cells.size(); ++j)
                if (!(j & bit)) cells[out++].swap(cells[j]);
            cells.resize(out);
            mask ^= bit;
        }
        budget.charge(std::bit_width(index.size() + 1) * cells.size() * limbs);
        Cells compact(cells.size());
        for (size_t i = 0; i < cells.size(); ++i) compact[i].swap(cells[i]);
        auto id = vacant.empty() ? unsigned(data.size()) : vacant.back();
        auto [it, fresh] = index.try_emplace(std::move(compact), id);
        if (fresh) {
            auto &a = it->first;
            bytes += 240 + a.size() * (40 + 8 * limbs);
            require(bytes <= (128ULL << 20));
            unsigned yes = 0, no = 0;
            for (unsigned i = 0; i < a.size(); ++i) {
                if (a[i] == 0) continue;
                yes |= i;
                no |= ~i;
            }
            unsigned force = (unsigned(a.size()) - 1) & ~(yes & no);
            if (vacant.empty())
                data.emplace_back();
            else
                vacant.pop_back();
            data[id] = {&a, force, yes & force, limbs};
        }
        return {it->second, mask};
    }

    Reduced restrict_bit(unsigned id, unsigned pos, unsigned b) {
        auto &t = data[id];
        auto &result = t.restrictions[2 * pos + b];
        if (!result.id) {
            Cells slice;
            slice.reserve(t.cells->size() / 2);
            for (unsigned i = 0; i < t.cells->size(); ++i)
                if (((i >> pos) & 1) == b) slice.push_back((*t.cells)[i]);
            result = make(std::move(slice));
            unsigned low = (1u << pos) - 1;
            result.keep = (result.keep & low) | ((result.keep & ~low) << 1);
        }
        return result;
    }
};

struct Problem {
    unsigned n = 0;
    Factors rows;
    unsigned pivot = 0;
};

// One temporary incidence graph per reduction. Removing a factor leaves
// tombstones which are compacted when a variable is next visited.
struct Graph {
    Tables &tables;
    Budget &budget;
    Factors &rows;
    std::vector<Key> occ;
    std::vector<int> value;
    Key pins;
    std::array<Key, width + 1> ready;
    Key dirty;
    std::vector<unsigned> degree;
    std::vector<bool> marked;
    mpz_class scale = 1;
    unsigned free = 0, removed = 0;

    Graph(Tables &t, Problem &p)
        : tables(t), budget(t.budget), rows(p.rows), occ(p.n), value(p.n, -1), degree(p.n, width + 1),
          marked(p.n) {}

    void touch(unsigned x) {
        if (value[x] == -1 && degree[x] != width + 2) {
            degree[x] = width + 2;
            dirty.push_back(x);
        }
    }

    void pin(unsigned x, unsigned b) {
        if (value[x] == -1) {
            value[x] = int(b);
            pins.push_back(x);
        } else if (value[x] != int(b))
            scale = 0;
    }

    void activate(unsigned i) {
        auto &f = rows[i];
        auto &t = tables.data[f.id];
        if (!f.size) {
            auto &c = t.cells->front();
            if (c != 1) {
                budget.charge(words(scale) * words(c));
                scale *= c;
            }
            f.id = 0;
            return;
        }
        for (unsigned j = 0; j < f.size; ++j) {
            unsigned x = f.vars[j];
            occ[x].push_back(i);
            touch(x);
            if ((t.force >> j) & 1) pin(x, (t.ones >> j) & 1);
        }
    }

    void erase(unsigned i) {
        auto &f = rows[i];
        for (unsigned j = 0; j < f.size; ++j) touch(f.vars[j]);
        f.id = 0;
    }

    void add(const std::array<unsigned, width> &vars, Reduced r) {
        Factor out;
        out.id = r.id;
        for (unsigned bits = r.keep; bits; bits &= bits - 1)
            out.vars[out.size++] = vars[std::countr_zero(bits)];
        require(rows.size() < 4'000'000);
        rows.push_back(out);
        activate(unsigned(rows.size() - 1));
    }

    void propagate() {
        while (!pins.empty() && scale != 0) {
            unsigned x = pins.back();
            pins.pop_back();
            budget.charge(1 + occ[x].size() * width);
            for (auto i : occ[x]) {
                if (!rows[i].id) continue;
                auto f = rows[i];
                erase(i);
                unsigned j = 0;
                while (f.vars[j] != x) ++j;
                add(f.vars, tables.restrict_bit(f.id, j, unsigned(value[x])));
                if (scale == 0) return;
            }
        }
    }

    unsigned neighbors(unsigned x, std::array<unsigned, width> &boundary) {
        auto &ids = occ[x];
        budget.charge(1 + width * ids.size());
        std::erase_if(ids, [&](unsigned i) { return !rows[i].id; });
        unsigned size = 0;
        for (auto i : ids) {
            auto &f = rows[i];
            for (unsigned j = 0; j < f.size; ++j) {
                unsigned v = f.vars[j];
                if (v == x || marked[v]) continue;
                if (size == width) {
                    for (auto y : boundary) marked[y] = false;
                    return width + 1;
                }
                boundary[size++] = v;
                marked[v] = true;
            }
        }
        for (unsigned j = 0; j < size; ++j) marked[boundary[j]] = false;
        return size;
    }

    // Adjacent cells correspond to the two values of x. Project each
    // assignment to its local factor index with a small bit permutation.
    void eliminate(unsigned x, std::array<unsigned, width> vars, unsigned d) {
        value[x] = 2;
        if (occ[x].empty()) {
            ++free;
            return;
        }
        ++removed;
        for (unsigned i = 1; i < d; ++i)
            for (unsigned j = i; j && vars[j] < vars[j - 1]; --j) std::swap(vars[j], vars[j - 1]);
        // Memoize the exact local operation, independent of global
        // variable names. Position 0 is x, positions 1..8 its boundary.
        // Each table id fixes the number of packed four-bit positions.
        Key key;
        key.reserve(1 + 2 * occ[x].size());
        key.push_back(d);
        for (auto i : occ[x]) {
            auto &f = rows[i];
            unsigned packed = 0;
            for (unsigned j = 0; j < f.size; ++j) {
                if (f.vars[j] == x) continue;
                unsigned k = 1;
                while (vars[k - 1] != f.vars[j]) ++k;
                packed |= k << (4 * j);
            }
            key.push_back(f.id);
            key.push_back(packed);
            erase(i);
        }
        budget.charge(key.size() * 2);
        if (auto it = tables.joins.find(key); it != tables.joins.end()) {
            add(vars, it->second);
            return;
        }
        const unsigned total = 2u << d;
        Cells product(total, 1);
        uint64_t limbs = 1;
        for (size_t i = 1; i < key.size(); i += 2) {
            auto &t = tables.data[key[i]];
            budget.charge(total * (2 + limbs * t.limbs));
            std::array<unsigned, width + 1> bit{};
            for (unsigned j = 0; (1u << j) < t.cells->size(); ++j)
                bit[(key[i + 1] >> (4 * j)) & 15u] = 1u << j;
            std::array<unsigned, 2 << width> projection;
            projection[0] = 0;
            for (unsigned a = 0; a < total; ++a) {
                if (a) projection[a] = projection[a & (a - 1)] | bit[std::countr_zero(a)];
                auto &w = (*t.cells)[projection[a]];
                if (product[a] != 0 && w != 1) {
                    product[a] *= w;
                    limbs = std::max(limbs, words(product[a]));
                }
            }
        }
        for (unsigned i = 0; i < total / 2; ++i) product[i] = product[2 * i] + product[2 * i + 1];
        product.resize(total / 2);
        auto out = tables.make(std::move(product));
        auto cost = 80 + 4 * key.size();
        if (tables.join_bytes + cost <= (8ULL << 20)) {
            tables.joins.emplace(std::move(key), out);
            tables.join_bytes += cost;
        }
        add(vars, out);
    }

    void reduce(int branch, unsigned pivot) {
        if (branch >= 0) pin(pivot, unsigned(branch));
        // Preserve a narrow input order. Eliminating a suffix cannot
        // widen any preceding cut if each scope spans at most 16 slots.
        bool band = branch < 0 && occ.size() > 32;
        for (auto &f : rows)
            if (f.size && f.vars[f.size - 1] - f.vars[0] > 16) band = false;
        unsigned back = unsigned(occ.size());
        for (unsigned x = 0; x < occ.size(); ++x) touch(x);
        for (unsigned i = 0; i < rows.size(); ++i) activate(i);
        std::array<unsigned, width> vars{};
        while (true) {
            propagate();
            if (scale == 0) return;
            if (band) {
                while (back && value[back - 1] != -1) --back;
                if (!back) break;
                unsigned d = neighbors(back - 1, vars);
                if (d > width) break;
                eliminate(--back, vars, d);
                continue;
            }
            for (unsigned x : dirty) {
                if (value[x] != -1) continue;
                unsigned d = degree[x] = neighbors(x, vars);
                if (d <= width) ready[d].push_back(x);
            }
            dirty.clear();
            unsigned d = 0;
            while (d <= width) {
                auto &q = ready[d];
                while (!q.empty() && (degree[q.back()] != d || value[q.back()] != -1)) q.pop_back();
                if (!q.empty()) break;
                ++d;
            }
            if (d > width) break;
            unsigned x = ready[d].back();
            ready[d].pop_back();
            require(neighbors(x, vars) == d);
            eliminate(x, vars, d);
        }
        scale <<= free;
    }

    std::vector<Problem> split() {
        budget.charge(occ.size() + width * rows.size());
        Key parent(occ.size()), size(occ.size(), 1);
        std::iota(parent.begin(), parent.end(), 0u);
        auto root = [&](unsigned x) {
            while (x != parent[x]) x = parent[x] = parent[parent[x]];
            return x;
        };
        for (auto &f : rows)
            if (f.id) {
                auto a = root(f.vars[0]);
                for (unsigned i = 1; i < f.size; ++i) {
                    auto b = root(f.vars[i]);
                    if (a == b) continue;
                    if (size[b] > size[a]) std::swap(a, b);
                    parent[b] = a;
                    size[a] += size[b];
                }
            }
        std::vector<Problem> parts;
        Key label(occ.size()), pos(occ.size());
        for (unsigned x = 0; x < occ.size(); ++x)
            if (value[x] == -1) {
                unsigned &k = label[root(x)];
                if (!k) {
                    parts.emplace_back();
                    k = unsigned(parts.size());
                }
                pos[x] = parts[k - 1].n++;
            }
        for (auto f : rows)
            if (f.id) {
                auto &p = parts[label[root(f.vars[0])] - 1];
                for (unsigned j = 0; j < f.size; ++j) f.vars[j] = pos[f.vars[j]];
                p.rows.push_back(f);
            }
        std::sort(parts.begin(), parts.end(), [](auto &a, auto &b) { return a.n < b.n; });
        return parts;
    }
};

struct Solver {
    Budget &budget;
    Tables tables;
    std::unordered_map<Key, mpz_class, Hash> cache;
    uint64_t bytes = 0, hits = 0, branches = 0, eliminated = 0;
    const Branching order;
    Solver(Budget &b, Branching o) : budget(b), tables(b), order(o) {}

    unsigned original = 0;

    Problem encode(unsigned n, const circuit::Clauses &rows) {
        original = n;
        require(n <= max_vars && rows.size() <= max_rows);
        budget.charge(n + rows.size() + 1);
        std::vector<int> marks(n + 1);
        Problem p;
        p.n = n;
        auto insert = [&](const circuit::Clause &row) {
            Factor f;
            unsigned bad = 0;
            for (auto lit : row) {
                if (lit < 0) bad |= 1u << f.size;
                f.vars[f.size++] = unsigned(var_of(lit) - 1);
            }
            require(p.rows.size() < max_rows);
            f.id = bad; // temporary, before compiling scopes
            p.rows.push_back(f);
        };
        uint64_t literals = 0;
        for (auto &input : rows) {
            require(input.size() <= 2'000'000 - literals);
            literals += input.size();
            budget.charge(input.size() * (1 + std::bit_width(input.size())));
            auto row = input;
            for (int l : row) require(l && l >= -int(n) && l <= int(n));
            if (!circuit::normalize_clause(row, marks)) continue;
            // Each fresh variable is exactly the OR of the last pair.
            while (row.size() > width) {
                require(p.n < max_vars);
                int y = int(++p.n);
                int b = row.back();
                row.pop_back();
                int a = row.back();
                row.back() = y;
                insert({-a, y});
                insert({-b, y});
                insert({a, b, -y});
            }
            insert(row);
        }
        // A truth-table CNF lists many forbidden assignments to the
        // same scope. Compile their conjunction once, before allocating
        // incidences. Preserve coordinate positions after dropping bits.
        budget.charge(p.rows.size() * (1 + std::bit_width(p.rows.size())));
        std::sort(p.rows.begin(), p.rows.end(), [](const Factor &a, const Factor &b) {
            return std::tie(a.vars, a.size) < std::tie(b.vars, b.size);
        });
        std::map<std::array<unsigned, 9>, Reduced> patterns;
        size_t used = 0;
        for (size_t i = 0; i < p.rows.size();) {
            auto &pending = p.rows[i];
            std::array<unsigned, 9> blocked{};
            blocked[8] = 1u << pending.size;
            do {
                unsigned bad = p.rows[i++].id;
                blocked[bad / 32] |= 1u << (bad % 32);
            } while (i < p.rows.size() && pending.size == p.rows[i].size && pending.vars == p.rows[i].vars);
            budget.charge(1 + std::bit_width(patterns.size()));
            auto &out = patterns[blocked];
            if (!out.id) {
                Cells cells(blocked[8], 1);
                for (unsigned j = 0; j < cells.size(); ++j)
                    if ((blocked[j / 32] >> (j % 32)) & 1u) cells[j] = 0;
                out = tables.make(std::move(cells));
            }
            Factor f;
            f.id = out.id;
            for (unsigned bits = out.keep; bits; bits &= bits - 1)
                f.vars[f.size++] = pending.vars[std::countr_zero(bits)];
            p.rows[used++] = f;
        }
        p.rows.resize(used);
        return p;
    }

    // When the remaining factors have a narrow cut in variable order,
    // condition on that cut in bulk. A frontier state retains exactly
    // the assigned variables still needed by an unfinished factor.
    std::optional<mpz_class> frontier(const Problem &p) {
        // Dense cuts can be much more expensive than branching. Allow
        // wider cuts for local scopes in the original variable order.
        unsigned limit = 16;
        Key last(p.n), slot(p.n);
        std::iota(last.begin(), last.end(), 0u);
        for (auto &f : p.rows) {
            unsigned end = f.vars[f.size - 1];
            if (end - f.vars[0] > 16) limit = 11;
            for (unsigned j = 0; j < f.size; ++j) last[f.vars[j]] = std::max(last[f.vars[j]], end);
        }
        Key forget(p.n);
        unsigned used = 0, cap = 1;
        for (unsigned x = 0; x < p.n; ++x) {
            slot[x] = 1u << std::countr_one(used);
            forget[last[x]] |= slot[x];
            used = (used | slot[x]) & ~forget[x];
            if (used >= (1u << limit)) return std::nullopt;
            cap = std::max(cap, 1u << std::bit_width(used));
        }
        if (p.rows.size() > 2 * p.n && cap > 2048) return std::nullopt;
        if (uint64_t(cap) * (96 + original / 4) > (64ULL << 20)) return std::nullopt;
        budget.charge(2 * cap);
        std::vector<Key> finish(p.n);
        for (unsigned i = 0; i < p.rows.size(); ++i) {
            auto &f = p.rows[i];
            finish[f.vars[f.size - 1]].push_back(i);
        }
        Cells curr(cap), next(cap);
        Key live{0}, pending;
        curr[0] = 1;
        for (unsigned x = 0; x < p.n; ++x) {
            budget.charge(1 + live.size() * 2);
            for (unsigned a : live) {
                for (auto state : {a, a | slot[x]}) {
                    mpz_class mass = curr[a];
                    for (auto i : finish[x]) {
                        auto &f = p.rows[i];
                        unsigned index = 0;
                        for (unsigned j = 0; j < f.size; ++j)
                            if (state & slot[f.vars[j]]) index |= 1u << j;
                        auto &w = (*tables.data[f.id].cells)[index];
                        budget.charge(f.size + words(mass) * words(w));
                        if (!w) {
                            mass = 0;
                            break;
                        }
                        if (w != 1) mass *= w;
                    }
                    if (!mass) continue;
                    unsigned dest = state & ~forget[x];
                    if (!next[dest]) pending.push_back(dest);
                    budget.charge(words(mass));
                    next[dest] += mass;
                }
                curr[a] = 0;
            }
            curr.swap(next);
            live.swap(pending);
            pending.clear();
            if (live.empty()) return 0;
        }
        return curr[0];
    }

    // Before recycling table numbers, purge all keys and slice links
    // using them. Every suspended search key is built only from scopes
    // and tables in its own frame, all of which are explicitly retained.
    std::vector<const std::vector<Problem> *> stack;
    void collect(uint64_t ancestors) {
        if (tables.bytes <= (80ULL << 20)) return;
        budget.charge(ancestors + tables.data.size() + tables.bytes / 16 + bytes / 16);
        cache.clear();
        tables.joins.clear();
        tables.join_bytes = 0;
        bytes = 0;
        std::vector<bool> live(tables.data.size());
        for (auto parts : stack)
            for (auto &p : *parts)
                for (auto &f : p.rows) live[f.id] = true;
        auto &index = tables.index;
        for (auto it = index.begin(); it != index.end();) {
            auto id = it->second;
            auto &t = tables.data[id];
            if (live[id]) {
                t.restrictions = {};
                ++it;
            } else {
                tables.bytes -= 240 + it->first.size() * (40 + 8 * t.limbs);
                tables.vacant.push_back(id);
                t = {};
                it = index.erase(it);
            }
        }
        require(tables.bytes <= (80ULL << 20));
    }

    // Estimate both branch reductions with cached slices. Removing a
    // coordinate from a factor or forcing a local bit can simplify a wide
    // control cone even where most incident factors have large scopes.
    unsigned reduction_pivot(const Problem &p) {
        struct Impact {
            uint64_t degree = 0, drops[2] = {1, 1};
            uint64_t score() const { return drops[0] * drops[1] + degree; }
        };
        budget.charge(p.n + 2 * width * p.rows.size());
        std::vector<Impact> impact(p.n);
        for (auto &f : p.rows) {
            for (unsigned j = 0; j < f.size; ++j) {
                auto &v = impact[f.vars[j]];
                ++v.degree;
                for (unsigned bit = 0; bit < 2; ++bit) {
                    auto slice = tables.restrict_bit(f.id, j, bit);
                    unsigned removed = f.size - 1 - std::popcount(slice.keep);
                    unsigned fixed = std::popcount(tables.data[slice.id].force);
                    v.drops[bit] += 2 * removed + 4 * fixed + ((1u << (width - f.size)) / 32);
                }
            }
        }
        auto best = std::max_element(impact.begin(), impact.end(),
                                     [](const Impact &a, const Impact &b) { return a.score() < b.score(); });
        return unsigned(best - impact.begin());
    }

    mpz_class search(Problem p, int branch, unsigned depth, uint64_t ancestors) {
        require(depth <= 512 && ancestors <= 2'000'000);
        budget.charge(1 + p.n + p.rows.size() * width);
        std::vector<Problem> parts;
        if (depth) collect(ancestors); // p is a copy of one suspended part
        mpz_class result;
        {
            Graph g(tables, p);
            g.reduce(branch, p.pivot);
            eliminated += g.removed;
            if (g.scale == 0) return 0;
            result.swap(g.scale);
            parts = g.split();
        }
        Factors().swap(p.rows);
        stack.push_back(&parts);
        for (auto &part : parts) ancestors += part.rows.size();
        for (auto &part : parts) {
            auto &fs = part.rows;
            budget.charge(fs.size() * (width + std::bit_width(fs.size())));
            std::sort(fs.begin(), fs.end());
            // Dense order-preserving renaming, complete scopes, table ids
            // and repeated factors. The table id also encodes its arity.
            Key key, score(part.n);
            key.reserve(fs.size() * 2);
            for (auto &f : fs) {
                key.push_back(f.id);
                for (unsigned j = 0; j < f.size; ++j) {
                    key.push_back(f.vars[j]);
                    score[f.vars[j]] += 1u << (width - f.size);
                }
            }
            auto it = cache.find(key);
            mpz_class subtotal;
            if (it != cache.end()) {
                ++hits;
                subtotal = it->second;
            } else {
                if (auto total = frontier(part)) {
                    subtotal = std::move(*total);
                } else {
                    ++branches;
                    if (order == Branching::reduction)
                        part.pivot = reduction_pivot(part);
                    else
                        part.pivot = unsigned(std::max_element(score.begin(), score.end()) - score.begin());
                    subtotal = search(part, 0, depth + 1, ancestors);
                    subtotal += search(part, 1, depth + 1, ancestors);
                }
                auto cost = 128 + key.size() * 8 + words(subtotal) * 8;
                if (bytes + cost <= (128ULL << 20)) {
                    bytes += cost;
                    cache.emplace(std::move(key), subtotal);
                }
            }
            if (subtotal == 0) {
                result = 0;
                break;
            }
            budget.charge(words(result) * words(subtotal));
            result *= subtotal;
        }
        stack.pop_back();
        return result;
    }
};

} // namespace

std::optional<mpz_class> count(unsigned n, const circuit::Clauses &rows, Budget &budget,
                               std::string &detail, Branching order) {
    try {
        Solver s(budget, order);
        auto answer = s.search(s.encode(n, rows), -1, 0, 0);
        detail = "eliminated=" + std::to_string(s.eliminated) + " branches=" + std::to_string(s.branches) +
                 " hits=" + std::to_string(s.hits);
        return answer;
    } catch (const circuit::OutOfBudget &) {
        detail = "work limit";
    } catch (const Decline &) {
        detail = "input or storage limit";
    } catch (const std::bad_alloc &) {
        detail.clear();
    }
    return std::nullopt;
}

} // namespace GanakInt::elimination
