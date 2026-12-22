// SPDX-License-Identifier: MIT
#include "search.hpp"
#include "../elimination/proof.hpp"
#include "problem.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <numeric>
#include <unordered_map>

namespace GanakInt::count_proof {
namespace {

using circuit::Budget;
using circuit::var_of;

constexpr size_t max_text = 512ULL << 20;
constexpr size_t max_nodes = 512ULL << 20;
constexpr unsigned max_depth = 3000;
constexpr unsigned table_width = 13; // wider ones are slow to check

struct Declined {
    const char *why;
};

uint64_t mix(uint64_t a, uint64_t b) {
    const auto p = static_cast<unsigned __int128>(a ^ 0x9e3779b97f4a7c15ULL) * (b ^ 0xe7037ed1a0b428dbULL);
    a = uint64_t(p) ^ uint64_t(p >> 64) ^ (a << 23 | a >> 41);
    a = (a ^ (a >> 30)) * 0xbf58476d1ce4e5b9ULL;
    return a ^ (a >> 29);
}

using Key = std::array<uint64_t, 2>;
struct KeyHash {
    size_t operator()(const Key &k) const { return k[0]; }
};

struct Rows {
    std::vector<int> lits;
    std::vector<unsigned> ends;
    size_t size() const { return ends.size(); }
    unsigned begin(size_t i) const { return i ? ends[i - 1] : 0; }
};

// The variables and rows that the checker has, in its order.
struct State {
    std::vector<int> vars; // ascending
    Rows rows;
    size_t weight() const { return vars.size() + rows.size() + rows.lits.size(); }
};

// A component that was counted: either a leaf `b` or a split. Variables of `order` are canonical.
struct Node {
    mpz_class count;
    unsigned uses = 1;
    int split = 0; // as named at the first visit
    unsigned cut = 0;
    uint64_t cells = 0;
    std::vector<unsigned> order;
    long lemma = -1;
};

// As in src/elimination/proof.cpp and lean/Certify/Tables.lean.
void cut_rows(circuit::Clauses &rows, unsigned cut, unsigned top) {
    circuit::Clauses out;
    for (auto &row : rows) {
        size_t at = 0;
        int name = 0;
        while (row.size() - at + (name != 0) > cut) {
            circuit::Clause head;
            if (name) head.push_back(name);
            while (head.size() < cut - 1) head.push_back(row[at++]);
            name = int(++top);
            for (int l : head) out.push_back({-l, name});
            head.push_back(-name);
            out.push_back(std::move(head));
        }
        circuit::Clause tail;
        if (name) tail.push_back(name);
        tail.insert(tail.end(), row.begin() + long(at), row.end());
        out.push_back(std::move(tail));
    }
    rows.swap(out);
}

mpz_class integer(uint64_t x) { return circuit::integer(x); }
mpz_class integer(unsigned __int128 x) {
    return (circuit::integer(uint64_t(x >> 64)) << 64) + circuit::integer(uint64_t(x));
}
mpz_class integer(const mpz_class &x) { return x; }

// The sum of the rule `b`. No entry is more than 2^m, as the names of cuts are determined.
template <class T>
mpz_class table_sum(unsigned m, circuit::Clauses rows, const elimination::TableProof &plan, Budget &budget) {
    struct Table {
        std::vector<unsigned> vars;
        std::vector<T> cells;
    };
    if (plan.cut) cut_rows(rows, plan.cut, m);
    const auto n = unsigned(plan.order.size());
    std::vector<unsigned> rank(n + 1), slot(n + 1);
    for (unsigned i = 0; i < n; ++i) rank.at(plan.order[i]) = i;
    std::vector<std::vector<unsigned>> own(n);
    std::vector<std::vector<Table>> bucket(n);
    for (unsigned i = 0; i < rows.size(); ++i) {
        unsigned first = n;
        for (int l : rows[i]) first = std::min(first, rank[unsigned(var_of(l))]);
        own[first].push_back(i);
    }
    mpz_class scalar = 1;
    std::vector<unsigned> scope, index;
    std::vector<T> all;
    for (unsigned at = 0; at < n; ++at) {
        const unsigned x = plan.order[at];
        scope = {x};
        slot[x] = 1;
        auto add = [&](unsigned v) {
            if (slot[v]) return;
            scope.push_back(v);
            slot[v] = unsigned(scope.size());
        };
        for (unsigned i : own[at])
            for (int l : rows[i]) add(unsigned(var_of(l)));
        for (const Table &t : bucket[at])
            for (unsigned v : t.vars) add(v);
        const size_t size = size_t(1) << scope.size();
        budget.charge(size * (2 + own[at].size() / 4 + 4 * bucket[at].size()) * (std::is_same_v<T, mpz_class> ? 4 : 1));
        all.assign(size, T(1));
        for (unsigned i : own[at]) {
            size_t mask = 0, bad = 0;
            bool taut = false;
            for (int l : rows[i]) {
                const size_t bit = size_t(1) << (slot[unsigned(var_of(l))] - 1);
                taut |= (mask & bit) && ((bad & bit) != 0) != (l < 0);
                mask |= bit;
                if (l < 0) bad |= bit;
            }
            if (taut) continue;
            const size_t others = (size - 1) & ~mask;
            for (size_t s = others;; s = (s - 1) & others) {
                all[s | bad] = 0;
                if (!s) break;
            }
        }
        for (const Table &t : bucket[at]) {
            std::vector<unsigned> weight(scope.size());
            for (size_t j = 0; j < t.vars.size(); ++j) weight[slot[t.vars[j]] - 1] = 1u << j;
            index.assign(size, 0);
            for (size_t i = 1; i < size; ++i) index[i] = index[i & (i - 1)] | weight[size_t(std::countr_zero(i))];
            for (size_t i = 0; i < size; ++i)
                if (all[i] != 0) all[i] *= t.cells[index[i]];
        }
        bucket[at].clear();
        for (unsigned v : scope) slot[v] = 0;
        Table r;
        r.vars.assign(scope.begin() + 1, scope.end());
        r.cells.resize(size / 2);
        for (size_t i = 0; i < size / 2; ++i) r.cells[i] = all[2 * i] + all[2 * i + 1];
        unsigned next = n;
        for (unsigned v : r.vars) next = std::min(next, rank[v]);
        if (next == n)
            scalar *= integer(r.cells[0]);
        else
            bucket[next].push_back(std::move(r));
    }
    return scalar;
}

struct Search {
    Budget &budget;
    std::vector<int> value, local, parent, to;
    std::unordered_map<Key, Node, KeyHash> nodes;
    bool repeats = false;
    size_t node_bytes = 0, text_bytes = 0, splits = 0, tables = 0, hits = 0;
    std::vector<std::string> lemmas;

    Search(unsigned n, Budget &b) : budget(b), value(n + 1), local(n + 1), parent(n + 1), to(n + 1) {
        std::iota(to.begin(), to.end(), 0);
    }

    int name(int lit) const { return lit < 0 ? -to[-lit] : to[lit]; }

    // Eliminates units, all of a round at once. False if a row became empty.
    bool propagate(State &s, std::string *out) {
        for (;;) {
            budget.charge(3 * s.weight());
            std::vector<unsigned> units;
            for (size_t i = 0; i < s.rows.size(); ++i) {
                const unsigned b = s.rows.begin(i), e = s.rows.ends[i];
                if (b == e) return clear(s, units);
                if (e - b != 1) continue;
                const int l = s.rows.lits[b];
                if (value[var_of(l)]) continue;
                value[var_of(l)] = l;
                units.push_back(unsigned(i));
            }
            if (units.empty()) return true;
            if (out) {
                *out += "E ";
                for (unsigned i : units) {
                    word(*out, uint64_t(var_of(name(s.rows.lits[s.rows.begin(i)]))));
                    word(*out, i);
                }
                *out += "0\n";
            }
            Rows r;
            r.lits.reserve(s.rows.lits.size());
            r.ends.reserve(s.rows.size());
            bool empty = false;
            size_t u = 0;
            for (size_t i = 0; i < s.rows.size(); ++i) {
                if (u < units.size() && units[u] == i) {
                    ++u;
                    continue;
                }
                const size_t start = r.lits.size();
                bool sat = false;
                for (unsigned j = s.rows.begin(i); j < s.rows.ends[i] && !sat; ++j) {
                    const int l = s.rows.lits[j], v = var_of(l);
                    if (value[v])
                        sat = value[v] == l;
                    else if (!local[v]) {
                        local[v] = l;
                        r.lits.push_back(l);
                    } else
                        sat = local[v] == -l;
                }
                for (size_t j = start; j < r.lits.size(); ++j) local[var_of(r.lits[j])] = 0;
                if (sat)
                    r.lits.resize(start);
                else {
                    empty |= r.lits.size() == start;
                    r.ends.push_back(unsigned(r.lits.size()));
                }
            }
            std::erase_if(s.vars, [&](int v) { return value[v] != 0; });
            for (unsigned i : units) value[var_of(s.rows.lits[s.rows.begin(i)])] = 0;
            s.rows = std::move(r);
            if (empty) return false;
        }
    }
    bool clear(const State &s, const std::vector<unsigned> &units) {
        for (unsigned i : units) value[var_of(s.rows.lits[s.rows.begin(i)])] = 0;
        return false;
    }

    State condition(const State &s, int lit) const {
        State r;
        r.vars = s.vars;
        r.rows.lits.reserve(s.rows.lits.size() + 1);
        r.rows.lits.push_back(lit);
        r.rows.lits.insert(r.rows.lits.end(), s.rows.lits.begin(), s.rows.lits.end());
        r.rows.ends.reserve(s.rows.size() + 1);
        r.rows.ends.push_back(1);
        for (unsigned e : s.rows.ends) r.rows.ends.push_back(e + 1);
        return r;
    }

    // By smallest variable. Those in no row are left out and counted in `free`.
    std::vector<State> components(const State &s, unsigned &free) {
        budget.charge(s.weight());
        auto root = [&](int v) {
            while (parent[v] != v) v = parent[v] = parent[parent[v]];
            return v;
        };
        for (size_t i = 0; i < s.rows.size(); ++i)
            for (unsigned b = s.rows.begin(i), j = b; j < s.rows.ends[i]; ++j) {
                const int v = var_of(s.rows.lits[j]);
                if (!parent[v]) parent[v] = v;
                const int x = root(v), y = root(var_of(s.rows.lits[b]));
                parent[std::max(x, y)] = std::min(x, y);
            }
        free = 0;
        std::vector<State> parts;
        // A root is the smallest variable of its part. local: number of the part.
        for (int v : s.vars) {
            if (!parent[v]) {
                ++free;
                continue;
            }
            const int r = root(v);
            if (r == v) {
                local[v] = int(parts.size());
                parts.emplace_back();
            } else
                local[v] = local[r];
            parts[size_t(local[v])].vars.push_back(v);
        }
        for (size_t i = 0; i < s.rows.size(); ++i) {
            const unsigned b = s.rows.begin(i), e = s.rows.ends[i];
            Rows &r = parts[size_t(local[var_of(s.rows.lits[b])])].rows;
            r.lits.insert(r.lits.end(), s.rows.lits.begin() + b, s.rows.lits.begin() + e);
            r.ends.push_back(unsigned(r.lits.size()));
        }
        for (int v : s.vars) local[v] = parent[v] = 0;
        return parts;
    }

    // Equal for problems that differ in names only, if colours can tell the variables apart.
    // images[i] is the literal that has the name i + 1.
    Key canonical(const State &s, std::vector<int> &images) {
        const size_t m = s.vars.size();
        for (size_t i = 0; i < m; ++i) local[s.vars[i]] = int(i);
        auto at = [&](int l) { return size_t(local[var_of(l)]) * 2 + (l < 0); };
        images.resize(m);
        if (m > 4000)
            std::copy(s.vars.begin(), s.vars.end(), images.begin());
        else {
            std::vector<uint64_t> colour(2 * m, 1), sum(2 * m), pair(m);
            std::vector<unsigned> by(m);
            std::iota(by.begin(), by.end(), 0u);
            size_t classes = 1;
            auto refine = [&](unsigned rounds) {
                while (rounds-- && classes < m) {
                    budget.charge(3 * s.weight());
                    std::fill(sum.begin(), sum.end(), 0);
                    for (size_t i = 0; i < s.rows.size(); ++i) {
                        uint64_t h = 0;
                        for (unsigned j = s.rows.begin(i); j < s.rows.ends[i]; ++j)
                            h += mix(colour[at(s.rows.lits[j])], 3);
                        h = mix(h, s.rows.ends[i] - s.rows.begin(i));
                        for (unsigned j = s.rows.begin(i); j < s.rows.ends[i]; ++j) {
                            const size_t a = at(s.rows.lits[j]);
                            sum[a] += mix(h, colour[a]);
                        }
                    }
                    for (size_t i = 0; i < 2 * m; ++i) sum[i] = mix(sum[i], colour[i]);
                    for (size_t i = 0; i < 2 * m; ++i) colour[i] = mix(sum[i], sum[i ^ 1]);
                    for (size_t i = 0; i < m; ++i)
                        pair[i] = mix(std::max(colour[2 * i], colour[2 * i + 1]),
                                      std::min(colour[2 * i], colour[2 * i + 1]));
                    std::sort(by.begin(), by.end(), [&](unsigned a, unsigned b) {
                        return pair[a] != pair[b] ? pair[a] < pair[b] : a < b;
                    });
                    size_t now = 1;
                    for (size_t i = 1; i < m; ++i) now += pair[by[i]] != pair[by[i - 1]];
                    if (now <= classes) {
                        classes = now;
                        break;
                    }
                    classes = now;
                }
            };
            refine(8);
            for (unsigned k = 0; k < 24 && m <= 200 && classes < m; ++k) {
                size_t i = 1;
                while (pair[by[i]] != pair[by[i - 1]]) ++i;
                auto &c = colour[2 * by[i - 1]];
                c = mix(c, 5);
                const size_t before = classes;
                refine(1);
                if (classes > before) refine(8);
            }
            for (size_t i = 0; i < m; ++i) {
                const unsigned x = by[i];
                images[i] = colour[2 * x] < colour[2 * x + 1] ? -s.vars[x] : s.vars[x];
            }
        }
        for (size_t i = 0; i < m; ++i) local[var_of(images[i])] = images[i] < 0 ? -int(i) - 1 : int(i) + 1;
        budget.charge(4 * s.weight());
        std::vector<Key> rows(s.rows.size());
        for (size_t i = 0; i < rows.size(); ++i) {
            Key k{};
            for (unsigned b = s.rows.begin(i), j = b; j < s.rows.ends[i]; ++j) {
                const int l = s.rows.lits[j], c = l < 0 ? -local[-l] : local[l];
                const auto start = s.rows.lits.begin();
                if (repeats && std::find(start + b, start + j, l) != start + j) continue;
                k[0] += mix(uint64_t(int64_t(c)), 11);
                k[1] += mix(uint64_t(int64_t(c)), 13);
            }
            rows[i] = k;
        }
        std::sort(rows.begin(), rows.end());
        rows.erase(std::unique(rows.begin(), rows.end()), rows.end());
        for (int v : s.vars) local[v] = 0;
        Key k{m, m};
        for (const Key &r : rows) k = {mix(mix(k[0], r[0]), r[1]), mix(mix(k[1], r[1]), r[0])};
        return k;
    }

    // Eliminates by degree. Good variables to split on are in the bag that cuts the rest into the
    // smallest parts, or in the core that is too dense for this.
    int choose(const State &s, unsigned &width) {
        const size_t m = s.vars.size();
        for (size_t i = 0; i < m; ++i) local[s.vars[i]] = int(i);
        std::vector<std::vector<unsigned>> adj(m);
        std::vector<std::array<double, 2>> seen(m, {0.01, 0.01});
        budget.charge(s.weight());
        for (size_t i = 0; i < s.rows.size(); ++i) {
            const unsigned b = s.rows.begin(i), e = s.rows.ends[i];
            const double w = std::ldexp(1.0, -int(std::min(e - b, 40u)));
            for (unsigned j = b; j < e; ++j) {
                const auto x = unsigned(local[var_of(s.rows.lits[j])]);
                seen[x][s.rows.lits[j] < 0] += w;
                // A long row is cut, so it only links neighbours.
                const bool cut = e - b > 8;
                for (unsigned k = cut && j > b ? j - 1 : b; k < (cut ? std::min(j + 2, e) : e); ++k)
                    if (const auto y = unsigned(local[var_of(s.rows.lits[k])]); y != x) adj[x].push_back(y);
            }
        }
        for (int v : s.vars) local[v] = 0;
        for (auto &a : adj) {
            budget.charge(a.size());
            std::sort(a.begin(), a.end());
            a.erase(std::unique(a.begin(), a.end()), a.end());
        }
        std::vector<std::vector<unsigned>> buckets(m + 1);
        std::vector<bool> gone(m);
        for (unsigned x = 0; x < m; ++x) buckets[adj[x].size()].push_back(x);
        constexpr size_t dense = 40;
        std::vector<unsigned> order, next, core;
        width = 0;
        size_t low = 0;
        while (low < m) {
            if (buckets[low].empty()) {
                ++low;
                continue;
            }
            const unsigned x = buckets[low].back();
            buckets[low].pop_back();
            if (gone[x] || adj[x].size() != low) continue;
            if (low > dense) break;
            gone[x] = true;
            order.push_back(x);
            width = std::max(width, unsigned(low));
            const auto &bag = adj[x];
            for (unsigned y : bag) {
                budget.charge(4 * (bag.size() + adj[y].size()));
                next.clear();
                std::set_union(adj[y].begin(), adj[y].end(), bag.begin(), bag.end(), std::back_inserter(next));
                std::erase_if(next, [&](unsigned z) { return z == y || z == x; });
                adj[y].swap(next);
                buckets[adj[y].size()].push_back(y);
                low = std::min(low, adj[y].size());
            }
        }
        for (unsigned x = 0; x < m; ++x)
            if (!gone[x]) core.push_back(x);
        std::vector<unsigned> cut;
        if (!core.empty()) {
            width = std::max(width, unsigned(core.size()));
            cut = std::move(core);
        } else {
            std::vector<unsigned> when(m), below(m, 1);
            for (unsigned i = 0; i < m; ++i) when[order[i]] = i;
            for (unsigned i = 0; i < m; ++i) {
                const unsigned x = order[i];
                if (2 * below[i] >= m || adj[x].empty()) {
                    cut = adj[x];
                    cut.push_back(x);
                    break;
                }
                unsigned p = unsigned(m);
                for (unsigned y : adj[x]) p = std::min(p, when[y]);
                below[p] += below[i];
            }
        }
        auto score = [&](unsigned x) { return seen[x][0] * seen[x][1]; };
        unsigned best = cut.at(0);
        for (unsigned x : cut)
            if (score(x) > score(best) || (score(x) == score(best) && x < best)) best = x;
        return s.vars[best];
    }

    std::optional<elimination::TableProof> sum_out(const State &s, mpz_class &sum) {
        std::vector<unsigned> vars(s.vars.size());
        std::iota(vars.begin(), vars.end(), 1u);
        for (size_t i = 0; i < s.vars.size(); ++i) local[s.vars[i]] = int(i) + 1;
        circuit::Clauses rows(s.rows.size());
        for (size_t i = 0; i < rows.size(); ++i)
            for (unsigned j = s.rows.begin(i); j < s.rows.ends[i]; ++j) {
                const int l = s.rows.lits[j];
                rows[i].push_back(l < 0 ? -local[-l] : local[l]);
            }
        for (int v : s.vars) local[v] = 0;
        const uint64_t before = budget.used();
        auto plan = elimination::prove_tables(vars, rows, budget, {.width = table_width, .cells = 1ULL << 17});
        budget.charge(4 * (budget.used() - before)); // it charges little for its sets
        if (plan) {
            const auto m = unsigned(vars.size());
            sum = m < 64 ? table_sum<uint64_t>(m, rows, *plan, budget)
                  : m < 128 ? table_sum<unsigned __int128>(m, rows, *plan, budget)
                            : table_sum<mpz_class>(m, rows, *plan, budget);
        }
        return plan;
    }

    mpz_class count(State s, unsigned depth) {
        if (!propagate(s, nullptr)) return 0;
        unsigned free;
        auto parts = components(s, free);
        s = {};
        mpz_class r = 1;
        r <<= free;
        for (State &p : parts) r *= count_part(std::move(p), depth);
        return r;
    }

    mpz_class count_part(State s, unsigned depth) {
        if (depth > max_depth) throw Declined{"depth"};
        std::vector<int> images;
        const Key key = canonical(s, images);
        if (const auto it = nodes.find(key); it != nodes.end()) {
            ++it->second.uses;
            ++hits;
            return it->second.count;
        }
        Node node;
        unsigned width;
        const int pivot = choose(s, width);
        std::optional<elimination::TableProof> plan;
        if (width <= table_width + 2) plan = sum_out(s, node.count);
        if (plan) {
            ++tables;
            node.cut = plan->cut;
            node.cells = plan->cells;
            const auto m = unsigned(s.vars.size());
            for (unsigned i = 0; i < m; ++i) local[var_of(images[i])] = int(i) + 1;
            for (unsigned x : plan->order) node.order.push_back(x > m ? x : unsigned(local[s.vars[x - 1]]));
            for (int v : s.vars) local[v] = 0;
        } else {
            ++splits;
            node.split = pivot;
            State other = condition(s, -pivot);
            State first = condition(s, pivot);
            s = {};
            node.count = count(std::move(first), depth + 1);
            node.count += count(std::move(other), depth + 1);
        }
        node_bytes += 160 + node.order.size() * 4 + mpz_size(node.count.get_mpz_t()) * 8;
        if (node_bytes > max_nodes) throw Declined{"space"};
        mpz_class r = node.count;
        nodes.emplace(key, std::move(node));
        return r;
    }

    // The same visits in the same order as count(), so that ties fall the same way.
    void write(State s, std::string &out) {
        if (!propagate(s, &out)) {
            out += "f\n";
            return;
        }
        unsigned free;
        auto parts = components(s, free);
        s = {};
        write_parts(parts, 0, parts.size(), free, out);
        if (text_bytes + out.size() > max_text) throw Declined{"proof size"};
    }

    void write_parts(std::vector<State> &parts, size_t from, size_t end, unsigned free, std::string &out) {
        if (from == end) {
            out += "t\n";
            return;
        }
        if (end - from == 1 && !free) {
            write_part(std::move(parts[from]), out);
            return;
        }
        const size_t mid = end - from == 1 ? end : (from + end) / 2;
        out += "p ";
        for (size_t i = from; i < mid; ++i)
            for (int v : parts[i].vars) word(out, uint64_t(var_of(to[v])));
        out += "0\n";
        write_parts(parts, from, mid, 0, out);
        write_parts(parts, mid, end, free, out);
    }

    void write_part(State s, std::string &out) {
        std::vector<int> images;
        Node &node = nodes.at(canonical(s, images));
        const bool leaf = !node.split;
        if (node.uses == 1 || (leaf && !node.cut && node.cells <= 256)) {
            write_node(node, s, images, out);
            return;
        }
        if (node.lemma < 0) {
            std::vector<int> saved(images.size());
            for (size_t i = 0; i < images.size(); ++i) {
                const int v = var_of(images[i]);
                saved[i] = to[v];
                to[v] = images[i] < 0 ? -int(i) - 1 : int(i) + 1;
            }
            std::string body = "l ";
            word(body, s.vars.size());
            word(body, s.rows.size());
            for (size_t i = 0; i < s.rows.size(); ++i) {
                word(body, s.rows.ends[i] - s.rows.begin(i));
                for (unsigned j = s.rows.begin(i); j < s.rows.ends[i]; ++j) literal_form(body, name(s.rows.lits[j]));
            }
            body.back() = '\n';
            write_node(node, s, images, body);
            for (size_t i = 0; i < images.size(); ++i) to[var_of(images[i])] = saved[i];
            node.lemma = long(lemmas.size());
            text_bytes += body.size();
            lemmas.push_back(std::move(body));
        }
        out += "c ";
        word(out, uint64_t(node.lemma));
        for (int l : images) out += std::to_string(name(l)) + ' ';
        out += "0\n";
    }

    void write_node(const Node &node, State &s, const std::vector<int> &images, std::string &out) {
        budget.charge(s.weight());
        if (!node.split) {
            const auto m = unsigned(images.size());
            unsigned top = 0;
            for (int l : images) top = std::max(top, unsigned(var_of(name(l))));
            out += "b ";
            word(out, node.cut);
            for (unsigned x : node.order) word(out, x > m ? top + (x - m) : unsigned(var_of(name(images[x - 1]))));
            out += "0\n";
            return;
        }
        out += "s ";
        literal_form(out, name(node.split));
        out.back() = '\n';
        State other = condition(s, -node.split);
        State first = condition(s, node.split);
        s = {};
        write(std::move(first), out);
        write(std::move(other), out);
    }
};

// Units that follow by propagation, as lines `a`: one round of `E` then does for all.
void derive_units(unsigned n, circuit::Clauses &rows, std::string &text, Budget &budget) {
    constexpr size_t longest = 8; // the hints double with each literal
    std::vector<std::vector<unsigned>> watch(n + 1);
    std::vector<int> value(n + 1), queue;
    std::vector<unsigned> reason(n + 1);
    auto set = [&](int l, unsigned i) {
        value[var_of(l)] = l;
        reason[var_of(l)] = i;
        queue.push_back(l);
    };
    for (unsigned i = 0; i < rows.size(); ++i) {
        budget.charge(1 + rows[i].size());
        if (rows[i].size() == 1 && !value[var_of(rows[i][0])]) set(rows[i][0], i);
        if (rows[i].size() > 1 && rows[i].size() <= longest)
            for (int l : rows[i]) watch[var_of(l)].push_back(i);
    }
    for (size_t q = 0; q < queue.size(); ++q)
        for (unsigned i : watch[var_of(queue[q])]) {
            const circuit::Clause c = rows[i];
            budget.charge(1 + c.size());
            int open = 0;
            bool done = false;
            for (int l : c) {
                const int v = value[var_of(l)];
                done |= v == l || (!v && open && open != l);
                if (!v) open = l;
            }
            if (done || !open) continue;
            text += "a 1 ";
            literal_form(text, open);
            std::vector<int> scope;
            for (int l : c)
                if (std::find(scope.begin(), scope.end(), var_of(l)) == scope.end() && l != open)
                    scope.push_back(var_of(l));
            for (int v : scope) word(text, uint64_t(v));
            word(text, uint64_t(var_of(open)));
            text += "0 ";
            for (unsigned mask = 0; mask < 1u << scope.size(); ++mask) {
                unsigned hint = i;
                for (size_t j = 0; j < scope.size(); ++j) {
                    const bool is = !(mask >> (scope.size() - 1 - j) & 1);
                    if (is != (value[scope[j]] > 0)) hint = reason[scope[j]];
                }
                word(text, hint + 1);
            }
            text += "0\n";
            rows.push_back({open});
            set(open, unsigned(rows.size() - 1));
        }
}

// Which rows to keep. For each other one of the first `clauses`, the reason: it is always true, or
// a kept row is part of it.
std::vector<unsigned> prune(unsigned n, circuit::Clauses rows, size_t clauses, std::string &text, bool &repeats,
                            Budget &budget) {
    std::vector<unsigned> by, keep;
    std::vector<int> mark(n + 1);
    std::string gone;
    for (unsigned i = 0; i < rows.size(); ++i) {
        const size_t size = rows[i].size();
        budget.charge(1 + size);
        if (circuit::normalize_clause(rows[i], mark)) {
            by.push_back(i);
            repeats |= rows[i].size() != size;
        } else
            gone += "d " + std::to_string(i + 1) + " 0\n";
    }
    std::stable_sort(by.begin(), by.end(), [&](unsigned a, unsigned b) { return rows[a].size() < rows[b].size(); });
    std::vector<std::vector<unsigned>> occ(2 * size_t(n) + 2); // kept ones, by their first literal
    for (unsigned i : by) {
        auto at = [](int l) { return size_t(var_of(l)) * 2 + (l < 0); };
        unsigned part = 0;
        for (int l : rows[i]) mark[var_of(l)] = l;
        for (int l : rows[i])
            for (unsigned j : occ[at(l)]) {
                budget.charge(rows[j].size());
                if (std::all_of(rows[j].begin(), rows[j].end(), [&](int k) { return mark[var_of(k)] == k; })) {
                    part = j + 1;
                    break;
                }
                if (part) break;
            }
        for (int l : rows[i]) mark[var_of(l)] = 0;
        if (part) {
            if (i < clauses) gone += "d " + std::to_string(i + 1) + ' ' + std::to_string(part) + '\n';
            continue;
        }
        keep.push_back(i);
        if (!rows[i].empty()) occ[at(rows[i][0])].push_back(i);
    }
    std::sort(keep.begin(), keep.end());
    text += "k ";
    for (unsigned i : keep) word(text, i + 1);
    text += "0\n" + gone;
    return keep;
}

} // namespace

std::optional<circuit::CountProof> prove_search(const circuit::Formula &formula, Budget &budget, std::string &detail) {
    try {
        Search s(formula.n, budget);
        std::string head = "count 1\n", tree;
        State root;
        root.vars.resize(formula.n);
        std::iota(root.vars.begin(), root.vars.end(), 1);
        circuit::Clauses rows = formula.clauses;
        derive_units(formula.n, rows, head, budget);
        for (unsigned i : prune(formula.n, rows, formula.clauses.size(), head, s.repeats, budget)) {
            const auto &c = rows[i];
            root.rows.lits.insert(root.rows.lits.end(), c.begin(), c.end());
            root.rows.ends.push_back(unsigned(root.rows.lits.size()));
        }
        circuit::CountProof proof;
        proof.count = s.count(root, 0);
        s.write(std::move(root), tree);
        proof.text = std::move(head);
        for (std::string &l : s.lemmas) {
            proof.text += l;
            std::string().swap(l);
        }
        proof.text += tree;
        detail = "search, splits=" + std::to_string(s.splits) + " tables=" + std::to_string(s.tables) +
                 " reused=" + std::to_string(s.hits) + " lemmas=" + std::to_string(s.lemmas.size());
        return proof;
    } catch (const circuit::OutOfBudget &) {
        detail = "search, work limit";
    } catch (const Declined &d) {
        detail = std::string("search, too much ") + d.why;
    } catch (const std::bad_alloc &) {
        detail = "search, memory";
    }
    return std::nullopt;
}

} // namespace GanakInt::count_proof
