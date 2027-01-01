// SPDX-License-Identifier: MIT
#include "count.hpp"
#include "../circuit/formula.hpp"

#include <algorithm>
#include <array>
#include <cstring>
#include <queue>

namespace GanakInt::star {
namespace {
using circuit::Budget;
using circuit::Clauses;
using circuit::Projection;

constexpr unsigned none = UINT32_MAX;
// The weights of the separator graph are a dense matrix.
constexpr unsigned max_separator = 1024;

// A dense structure would exceed max_cells.
struct TooLarge {};
void room(uint64_t cells) {
    if (cells > max_cells) throw TooLarge{};
}

// ---------------------------------------------------------------- input

// The clauses after unit propagation. Variables are one-based.
struct Input {
    unsigned n = 0;
    std::vector<std::vector<int>> rows;
    std::vector<uint8_t> used, visible;
    unsigned free_visible = 0; // visible, in no clause, not assigned
    unsigned letters = 0;      // visible and used
    bool conflict = false;
};

Input propagate(unsigned n, const Clauses &clauses, const Projection *visible, Budget &budget) {
    Input in;
    in.n = n;
    in.visible.assign(n + 1, 1);
    if (visible)
        for (unsigned v = 1; v <= n; ++v) in.visible[v] = (*visible)[v] != 0;
    std::vector<std::vector<int>> rows;
    std::vector<int> marks(n + 1);
    size_t literals = 0;
    for (const auto &c : clauses) {
        budget.charge(c.size() + 1);
        auto row = c;
        if (!circuit::normalize_clause(row, marks)) continue;
        if (row.empty()) {
            in.conflict = true;
            return in;
        }
        literals += row.size();
        rows.push_back(std::move(row));
    }
    budget.charge(2 * literals + n);
    auto index = [](int l) { return 2 * size_t(l < 0 ? -l : l) + (l < 0); };
    std::vector<uint32_t> start(2 * size_t(n) + 3), list(literals);
    for (const auto &r : rows)
        for (int l : r) ++start[index(l) + 1];
    for (size_t i = 1; i < start.size(); ++i) start[i] += start[i - 1];
    {
        auto at = start;
        for (uint32_t i = 0; i < rows.size(); ++i)
            for (int l : rows[i]) list[at[index(l)]++] = i;
    }
    std::vector<int8_t> value(n + 1, -1);
    std::vector<uint32_t> open(rows.size());
    std::vector<uint8_t> satisfied(rows.size());
    std::vector<int> queue;
    auto assign = [&](int l) {
        const unsigned v = circuit::var_of(l);
        if (value[v] < 0) {
            value[v] = l > 0;
            queue.push_back(l);
        } else if (value[v] != (l > 0)) {
            in.conflict = true;
        }
    };
    for (uint32_t i = 0; i < rows.size(); ++i) {
        open[i] = uint32_t(rows[i].size());
        if (open[i] == 1) assign(rows[i][0]);
    }
    for (size_t head = 0; head < queue.size() && !in.conflict; ++head) {
        const int l = queue[head];
        for (uint32_t k = start[index(l)]; k < start[index(l) + 1]; ++k) satisfied[list[k]] = 1;
        for (uint32_t k = start[index(-l)]; k < start[index(-l) + 1]; ++k) {
            const uint32_t i = list[k];
            if (satisfied[i] || --open[i] > 1) continue;
            int unit = 0;
            bool done = false;
            for (int x : rows[i]) {
                const int8_t val = value[circuit::var_of(x)];
                if (val < 0)
                    unit = x;
                else if (val == (x > 0))
                    done = true;
            }
            if (done) continue;
            if (!unit) {
                in.conflict = true;
                break;
            }
            assign(unit);
        }
    }
    if (in.conflict) return in;
    in.used.assign(n + 1, 0);
    for (auto &r : rows) {
        bool done = false;
        size_t kept = 0;
        for (int x : r) {
            const int8_t val = value[circuit::var_of(x)];
            if (val < 0)
                r[kept++] = x;
            else if (val == (x > 0))
                done = true;
        }
        if (done) continue;
        r.resize(kept);
        if (r.empty()) {
            in.conflict = true;
            return in;
        }
        for (int x : r) in.used[circuit::var_of(x)] = 1;
        in.rows.push_back(std::move(r));
    }
    for (unsigned v = 1; v <= n; ++v) {
        if (!in.visible[v]) continue;
        if (in.used[v])
            ++in.letters;
        else if (value[v] < 0)
            ++in.free_visible;
    }
    return in;
}

// Clause indices of every variable.
struct Occurrences {
    std::vector<uint32_t> start, list;
    Occurrences(unsigned n, const std::vector<std::vector<int>> &rows) : start(n + 2) {
        size_t literals = 0;
        for (const auto &r : rows) {
            literals += r.size();
            for (int l : r) ++start[circuit::var_of(l) + 1];
        }
        for (size_t i = 1; i < start.size(); ++i) start[i] += start[i - 1];
        list.resize(literals);
        auto at = start;
        for (uint32_t i = 0; i < rows.size(); ++i)
            for (int l : rows[i]) list[at[circuit::var_of(l)]++] = i;
    }
    unsigned count(unsigned v) const { return start[v + 1] - start[v]; }
};

// ---------------------------------------------------------------- separator

struct Split {
    std::vector<unsigned> separator;
    std::vector<unsigned> component; // per variable; none: separator or unused
    unsigned components = 0;
};

class Components {
  protected:
    const Input &in;
    Budget &budget;
    Occurrences occ;
    std::vector<unsigned> parent, size, stamp, roots;
    std::vector<uint8_t> inside;
    unsigned clock = 0;

    unsigned find(unsigned x) {
        while (parent[x] != x) x = parent[x] = parent[parent[x]];
        return x;
    }
    // The components that share a clause with v, in `roots`. Returns the size after joining them with v.
    unsigned touched(unsigned v) {
        roots.clear();
        ++clock;
        unsigned total = 1;
        for (uint32_t k = occ.start[v]; k < occ.start[v + 1]; ++k) {
            const auto &row = in.rows[occ.list[k]];
            budget.charge(row.size() + 1);
            for (int l : row) {
                const unsigned u = circuit::var_of(l);
                if (!inside[u]) continue;
                const unsigned r = find(u);
                if (stamp[r] == clock) continue;
                stamp[r] = clock;
                roots.push_back(r);
                total += size[r];
            }
        }
        return total;
    }
    void join(unsigned v, unsigned total) {
        inside[v] = 1;
        parent[v] = v;
        size[v] = total;
        for (unsigned r : roots) parent[r] = v;
    }
    Split finish(std::vector<unsigned> separator) {
        Split s;
        s.component.assign(in.n + 1, none);
        std::vector<unsigned> id(in.n + 1, none);
        for (unsigned v = 1; v <= in.n; ++v) {
            if (!inside[v]) continue;
            const unsigned r = find(v);
            if (id[r] == none) id[r] = s.components++;
            s.component[v] = id[r];
        }
        std::sort(separator.begin(), separator.end());
        s.separator = std::move(separator);
        return s;
    }

  public:
    Components(const Input &input, Budget &b)
        : in(input), budget(b), occ(input.n, input.rows), parent(input.n + 1), size(input.n + 1, 1),
          stamp(input.n + 1), inside(input.n + 1) {}

    // The components left by a given separator.
    Split given(const std::vector<unsigned> &separator) {
        std::vector<uint8_t> cut(in.n + 1);
        for (unsigned v : separator) cut[v] = 1;
        for (unsigned v = 1; v <= in.n; ++v)
            if (in.used[v] && !cut[v]) join(v, touched(v));
        std::vector<unsigned> kept;
        for (unsigned v : separator)
            if (in.used[v]) kept.push_back(v);
        return finish(std::move(kept));
    }

    // A balanced separator of visible variables: no component has more than
    // half of the used variables. Variables enter in ascending order of
    // their number of clauses, hidden ones first, until one would make a
    // component too large. The rest is the candidate cut. Then candidates
    // are given back, always the one that touches the fewest components
    // (then the smallest result), while the result stays within half.
    std::optional<Split> search(std::string &detail) {
        std::vector<unsigned> order;
        for (unsigned v = 1; v <= in.n; ++v)
            if (in.used[v]) order.push_back(v);
        const unsigned half = unsigned(order.size() / 2);
        budget.charge(order.size() * 8);
        std::sort(order.begin(), order.end(), [&](unsigned a, unsigned b) {
            if (in.visible[a] != in.visible[b]) return in.visible[a] < in.visible[b];
            if (occ.count(a) != occ.count(b)) return occ.count(a) < occ.count(b);
            return a < b;
        });
        std::vector<unsigned> cut;
        for (size_t i = 0; i < order.size(); ++i) {
            const unsigned v = order[i], total = touched(v);
            if (total <= half) {
                join(v, total);
                continue;
            }
            if (!in.visible[v]) {
                detail = "hidden variables connect more than half of the formula";
                return {};
            }
            cut.assign(order.begin() + i, order.end());
            break;
        }
        if (cut.empty()) {
            detail = "no separator needed";
            return {};
        }
        std::sort(cut.begin(), cut.end());
        for (;;) {
            bool again = false;
            unsigned best = none, best_count = 0, best_total = 0;
            size_t kept = 0;
            for (unsigned v : cut) {
                const unsigned total = touched(v);
                if (roots.size() <= 1 && total <= half) {
                    join(v, total);
                    again = true;
                    continue;
                }
                cut[kept++] = v;
                const unsigned count = unsigned(roots.size());
                if (best == none || count < best_count || (count == best_count && total < best_total)) {
                    best = v;
                    best_count = count;
                    best_total = total;
                }
            }
            cut.resize(kept);
            if (again) continue;
            if (best == none || best_total > half) break;
            join(best, touched(best));
            cut.erase(std::find(cut.begin(), cut.end(), best));
        }
        if (cut.empty()) {
            detail = "no separator";
            return {};
        }
        auto split = finish(std::move(cut));
        if (split.components < 2) {
            detail = "no separator";
            return {};
        }
        return split;
    }
};

// ---------------------------------------------------------------- leaves

enum Kind : uint8_t { Sep, Letter, Hidden };

struct Leaf {
    std::vector<unsigned> vars;            // the variable of each local index
    std::vector<uint8_t> kind;
    std::vector<unsigned> sep;             // index into the separator, or none
    std::vector<std::vector<int>> clauses; // signed one-based local indices
    std::vector<uint32_t> start, list;     // per local index: its clauses, as 2 * clause + positive
    unsigned separators = 0;

    void index() {
        start.assign(vars.size() + 1, 0);
        size_t literals = 0;
        for (const auto &c : clauses) {
            literals += c.size();
            for (int l : c) ++start[circuit::var_of(l)];
        }
        for (size_t i = 1; i < start.size(); ++i) start[i] += start[i - 1];
        list.resize(literals);
        std::vector<uint32_t> at(start.begin(), start.end() - 1);
        for (uint32_t i = 0; i < clauses.size(); ++i)
            for (int l : clauses[i]) list[at[circuit::var_of(l) - 1]++] = 2 * i + (l > 0);
    }
    // Occurrences of local variable v (zero-based).
    const uint32_t *begin(unsigned v) const { return list.data() + start[v]; }
    const uint32_t *end(unsigned v) const { return list.data() + start[v + 1]; }
    unsigned degree(unsigned v) const { return start[v + 1] - start[v]; }
};

std::vector<Leaf> make_leaves(const Input &in, const Split &split, Budget &budget) {
    std::vector<unsigned> sep_index(in.n + 1, none);
    for (unsigned i = 0; i < split.separator.size(); ++i) sep_index[split.separator[i]] = i;
    // The clauses inside the separator form one more leaf.
    std::vector<Leaf> leaves(split.components + 1);
    std::vector<unsigned> local(in.n + 1, none), owner(in.n + 1, none);
    std::vector<uint32_t> first(split.components + 2), by_leaf(in.rows.size()), leaf_of(in.rows.size());
    for (uint32_t i = 0; i < in.rows.size(); ++i) {
        budget.charge(in.rows[i].size() + 1);
        unsigned leaf = split.components;
        for (int l : in.rows[i])
            if (split.component[circuit::var_of(l)] != none) {
                leaf = split.component[circuit::var_of(l)];
                break;
            }
        leaf_of[i] = leaf;
        ++first[leaf + 1];
    }
    for (size_t i = 1; i < first.size(); ++i) first[i] += first[i - 1];
    {
        auto at = first;
        for (uint32_t i = 0; i < in.rows.size(); ++i) by_leaf[at[leaf_of[i]]++] = i;
    }
    for (unsigned leaf = 0; leaf <= split.components; ++leaf) {
        Leaf &f = leaves[leaf];
        for (uint32_t k = first[leaf]; k < first[leaf + 1]; ++k) {
            const auto &row = in.rows[by_leaf[k]];
            budget.charge(row.size() + 1);
            f.clauses.emplace_back();
            for (int l : row) {
                const unsigned v = circuit::var_of(l);
                if (owner[v] != leaf) {
                    owner[v] = leaf;
                    local[v] = unsigned(f.vars.size());
                    f.vars.push_back(v);
                    f.sep.push_back(sep_index[v]);
                    f.kind.push_back(sep_index[v] != none ? Sep : in.visible[v] ? Letter : Hidden);
                    f.separators += sep_index[v] != none;
                }
                f.clauses.back().push_back(l < 0 ? -int(local[v] + 1) : int(local[v] + 1));
            }
        }
    }
    leaves.erase(std::remove_if(leaves.begin(), leaves.end(), [](const Leaf &f) { return f.clauses.empty(); }),
                 leaves.end());
    // The leaf with the most separator variables first, ties in the order of the input.
    std::stable_sort(leaves.begin(), leaves.end(),
                     [](const Leaf &a, const Leaf &b) { return a.separators > b.separators; });
    for (auto &f : leaves) f.index();
    return leaves;
}

// Shortest distances from the separator variables of a leaf. Passing through
// a clause of k literals costs k-1, so a wide clause does not make its
// variables neighbours. near: the separator variables at that distance, as
// a bit set over the separator.
struct Distances {
    unsigned words = 1;
    std::vector<uint32_t> dist;
    std::vector<uint64_t> near;
    const uint64_t *set(unsigned v) const { return &near[size_t(v) * words]; }
    unsigned count(unsigned v) const {
        unsigned c = 0;
        for (unsigned w = 0; w < words; ++w) c += unsigned(__builtin_popcountll(set(v)[w]));
        return c;
    }
};

Distances distances(const Leaf &leaf, unsigned separators, Budget &budget) {
    Distances d;
    const unsigned n = unsigned(leaf.vars.size());
    d.words = std::max(1u, (separators + 63) / 64);
    budget.charge(size_t(n) * d.words + n);
    d.dist.assign(n, none);
    d.near.assign(size_t(n) * d.words, 0);
    using Entry = std::pair<uint32_t, unsigned>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> heap;
    for (unsigned v = 0; v < n; ++v)
        if (leaf.kind[v] == Sep) {
            d.dist[v] = 0;
            d.near[size_t(v) * d.words + leaf.sep[v] / 64] |= 1ULL << (leaf.sep[v] % 64);
            heap.push({0, v});
        }
    std::vector<uint8_t> done(n);
    while (!heap.empty()) {
        const auto [at, v] = heap.top();
        heap.pop();
        if (done[v] || at > d.dist[v]) continue;
        done[v] = 1;
        for (const uint32_t *c = leaf.begin(v); c != leaf.end(v); ++c) {
            const auto &row = leaf.clauses[*c >> 1];
            const uint32_t next = at + uint32_t(row.size()) - 1;
            budget.charge(row.size() * d.words + 1);
            for (int l : row) {
                const unsigned a = circuit::var_of(l) - 1;
                if (leaf.kind[a] == Sep || done[a] || next > d.dist[a]) continue;
                uint64_t *to = &d.near[size_t(a) * d.words];
                const uint64_t *from = &d.near[size_t(v) * d.words];
                if (next < d.dist[a]) {
                    d.dist[a] = next;
                    std::copy(from, from + d.words, to);
                    heap.push({next, a});
                } else {
                    for (unsigned w = 0; w < d.words; ++w) to[w] |= from[w];
                }
            }
        }
    }
    return d;
}

// One order of the separator for all leaves. Two separator variables are
// linked when a leaf variable is equally near to both, or when a clause
// joins leaf variables that are nearest to different ones. The order is a
// greedy chain: start at the least linked variable, continue with the one
// most linked to the recent ones.
std::vector<unsigned> separator_order(const std::vector<Leaf> &leaves, unsigned separators, Budget &budget) {
    constexpr uint64_t scale = 1 << 20;
    budget.charge(size_t(separators) * separators);
    std::vector<uint64_t> weight(size_t(separators) * separators);
    std::vector<unsigned> a_bits, b_bits;
    auto bits = [&](const Distances &d, unsigned v, std::vector<unsigned> &out) {
        out.clear();
        for (unsigned w = 0; w < d.words; ++w)
            for (uint64_t x = d.set(v)[w]; x; x &= x - 1) out.push_back(w * 64 + unsigned(__builtin_ctzll(x)));
    };
    auto link = [&](const std::vector<unsigned> &as, const std::vector<unsigned> &bs, uint64_t amount) {
        budget.charge(as.size() * bs.size() + 1);
        for (unsigned a : as)
            for (unsigned b : bs)
                if (a != b) {
                    weight[size_t(a) * separators + b] += amount;
                    weight[size_t(b) * separators + a] += amount;
                }
    };
    std::vector<unsigned> own;
    for (const Leaf &leaf : leaves) {
        if (!leaf.separators) continue;
        const Distances d = distances(leaf, separators, budget);
        for (unsigned v = 0; v < leaf.vars.size(); ++v) {
            if (leaf.kind[v] == Sep) continue;
            const unsigned count = d.count(v);
            if (count < 2) continue;
            bits(d, v, a_bits);
            link(a_bits, a_bits, scale / (2 * uint64_t(count - 1)));
        }
        for (const auto &row : leaf.clauses) {
            own.clear();
            for (int l : row) {
                const unsigned v = circuit::var_of(l) - 1;
                if (leaf.kind[v] != Sep && d.dist[v] != none) own.push_back(v);
            }
            for (size_t i = 0; i < own.size(); ++i)
                for (size_t j = i + 1; j < own.size(); ++j) {
                    budget.charge(d.words);
                    if (std::equal(d.set(own[i]), d.set(own[i]) + d.words, d.set(own[j]))) continue;
                    bits(d, own[i], a_bits);
                    bits(d, own[j], b_bits);
                    link(a_bits, b_bits, scale / (uint64_t(a_bits.size()) * b_bits.size() * (own.size() - 1)));
                }
        }
    }
    std::vector<uint64_t> total(separators), score(separators);
    for (unsigned a = 0; a < separators; ++a)
        for (unsigned b = 0; b < separators; ++b) total[a] += weight[size_t(a) * separators + b];
    std::vector<unsigned> order;
    std::vector<uint8_t> placed(separators);
    while (order.size() < separators) {
        unsigned pick = none;
        for (unsigned s = 0; s < separators; ++s) {
            if (placed[s]) continue;
            if (pick == none || score[s] > score[pick] || (score[s] == score[pick] && total[s] < total[pick]))
                pick = s;
        }
        if (score[pick] == 0) {
            // A new chain starts at the least linked variable.
            pick = none;
            for (unsigned s = 0; s < separators; ++s)
                if (!placed[s] && (pick == none || total[s] < total[pick])) pick = s;
        }
        placed[pick] = 1;
        order.push_back(pick);
        for (unsigned s = 0; s < separators; ++s)
            if (!placed[s]) score[s] = score[s] / 2 + weight[size_t(pick) * separators + s];
    }
    return order;
}

// ---------------------------------------------------------------- automaton of a leaf

// Layer t holds the states after the first t variables of `order`. A state
// stands for a set of prefixes with the same future. `next[t]` has two
// entries per state of layer t: the successors for the values 0 and 1 of
// the variable, -1 if there is none. A hidden variable has one successor,
// in the first entry.
struct Automaton {
    std::vector<unsigned> order; // local variables
    std::vector<uint8_t> kind;
    std::vector<unsigned> width;
    std::vector<std::vector<int32_t>> next;
    bool dead = false; // no model: the leaf function is zero
};

// Interned bit sets of equal width.
struct Pool {
    unsigned words = 1;
    std::vector<uint64_t> data;
    std::vector<uint32_t> table;

    void reset(unsigned w) {
        words = w;
        data.clear();
        table.assign(64, none);
    }
    uint32_t size() const { return uint32_t(data.size() / words); }
    const uint64_t *at(uint32_t i) const { return &data[size_t(i) * words]; }
    static uint64_t hash(const uint64_t *s, unsigned w) {
        uint64_t h = 0x9E3779B97F4A7C15ULL;
        for (unsigned i = 0; i < w; ++i) {
            h ^= s[i] + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2);
            h *= 0xFF51AFD7ED558CCDULL;
            h ^= h >> 32;
        }
        return h;
    }
    void insert(uint32_t id) {
        size_t at_ = hash(at(id), words) & (table.size() - 1);
        while (table[at_] != none) at_ = (at_ + 1) & (table.size() - 1);
        table[at_] = id;
    }
    uint32_t intern(const uint64_t *s) {
        size_t at_ = hash(s, words) & (table.size() - 1);
        while (table[at_] != none) {
            if (!std::memcmp(at(table[at_]), s, words * sizeof(uint64_t))) return table[at_];
            at_ = (at_ + 1) & (table.size() - 1);
        }
        const uint32_t id = size();
        data.insert(data.end(), s, s + words);
        table[at_] = id;
        if (size_t(id + 1) * 2 > table.size()) {
            table.assign(table.size() * 2, none);
            for (uint32_t i = 0; i <= id; ++i) insert(i);
        }
        return id;
    }
    // Same sets and ids with more words.
    void widen(unsigned w) {
        room(data.capacity() + uint64_t(size()) * w);
        std::vector<uint64_t> wide(size_t(size()) * w);
        for (uint32_t i = 0; i < size(); ++i) std::copy(at(i), at(i) + words, &wide[size_t(i) * w]);
        const uint32_t count = size();
        data = std::move(wide);
        words = w;
        std::fill(table.begin(), table.end(), none);
        for (uint32_t i = 0; i < count; ++i) insert(i);
    }
};

// A state of the sweep is a set of alternatives; an alternative is the set
// of clauses that have a placed variable, an unplaced one and no true
// literal yet. Hidden variables are existential: both values go into the
// same state. An alternative that contains another is dropped, since
// whatever completes it completes the smaller one.
class Sweep {
    struct Layer {
        Pool open;                   // alternatives
        std::vector<uint32_t> items; // the alternatives of every state, ascending within a state
        std::vector<uint32_t> start; // state i is items[start[i]] .. items[start[i + 1]]

        size_t count() const { return start.size() - 1; }
        uint64_t cost() const { return items.size(); } // alternatives over all states
        void clear() {
            items.clear();
            start.assign(1, 0);
        }
    };
    struct Trial {
        Layer layer;
        std::vector<int32_t> next;
        std::vector<uint32_t> table; // the states of `layer` by content, open addressing
        bool aborted = false;
    };
    // What a new state costs beyond its alternatives: sorting, hashing, a probe.
    static constexpr uint64_t state_work = 16;
    struct Key {
        uint64_t cost;
        size_t states;
        uint32_t dist;
        unsigned degree, var;
        bool operator<(const Key &o) const {
            if (cost != o.cost) return cost < o.cost;
            if (states != o.states) return states < o.states;
            if (dist != o.dist) return dist < o.dist;
            if (degree != o.degree) return degree > o.degree;
            return var < o.var;
        }
    };

    const Leaf &leaf;
    const Distances &far;
    Budget &budget;
    std::vector<uint32_t> remaining, touched, slot, open_list, free_slots;
    std::vector<uint8_t> placed, is_open, dirty;
    std::vector<unsigned> seen, open_count, candidates;
    unsigned fresh = 0, clock = 0;
    Layer cur;
    std::vector<uint64_t> sat[2], add[2], close, scratch;
    std::vector<int32_t> memo[2];
    std::vector<uint32_t> ids, keep;
    std::vector<std::pair<unsigned, uint32_t>> by_size;

  public:
    Automaton out;

    Sweep(const Leaf &l, const Distances &d, Budget &b)
        : leaf(l), far(d), budget(b), remaining(l.clauses.size()), touched(l.clauses.size()),
          slot(l.clauses.size(), none), placed(l.vars.size()), is_open(l.clauses.size()),
          dirty(l.vars.size(), 1), seen(l.vars.size()), open_count(l.vars.size()) {
        for (size_t i = 0; i < l.clauses.size(); ++i) remaining[i] = uint32_t(l.clauses[i].size());
        cur.open.reset(1);
        const uint64_t empty = 0;
        cur.open.intern(&empty);
        cur.items = {0};
        cur.start = {0, 1};
        out.width.push_back(1);
    }

    bool dead() const { return cur.count() == 0; }

    // A separator variable, in its turn.
    void place(unsigned v) {
        Trial t;
        evaluate(v, UINT64_MAX, t);
        commit(v, t);
    }

    // The variables of a slice. First comes any variable, of this slice or
    // a later one, that is already in two open clauses (or would close all
    // of its clauses) and whose placement does not add alternatives: one
    // that the placed variables determine, or one shared by many slices.
    // Otherwise the variable of the slice with the fewest unplaced
    // neighbours is next, so that a started part is finished before another
    // one is opened; ties go to the fewest resulting alternatives.
    void place(const std::vector<unsigned> &slice) {
        std::vector<unsigned> group;
        for (unsigned v : slice)
            if (!placed[v]) group.push_back(v);
        Trial best, trial;
        while (!dead()) {
            bool found = false;
            Key best_key{};
            auto consider = [&](unsigned v, uint64_t bound) {
                evaluate(v, bound, trial);
                if (trial.aborted) return false;
                const Key key = key_of(v, trial);
                if (!found || key < best_key) {
                    found = true;
                    best_key = key;
                    std::swap(best, trial);
                }
                return true;
            };
            collect();
            for (unsigned v : candidates)
                if (!consider(v, cur.cost())) dirty[v] = 0;
            if (!found) {
                unsigned fewest = none;
                for (unsigned v : group)
                    if (!placed[v]) fewest = std::min(fewest, neighbours(v));
                for (unsigned v : group)
                    if (!placed[v] && open_count[v] == fewest) consider(v, found ? best_key.cost : UINT64_MAX);
            }
            if (!found) break;
            commit(best_key.var, best);
        }
    }

  private:
    Key key_of(unsigned v, const Trial &t) const {
        return {t.layer.cost(), t.layer.count(), far.dist[v], leaf.degree(v), v};
    }

    // The unplaced variables that share a clause with v; also left in open_count[v].
    unsigned neighbours(unsigned v) {
        ++clock;
        unsigned count = 0;
        for (const uint32_t *k = leaf.begin(v); k != leaf.end(v); ++k) {
            const auto &row = leaf.clauses[*k >> 1];
            budget.charge(row.size() + 1);
            for (int l : row) {
                const unsigned u = circuit::var_of(l) - 1;
                if (u == v || placed[u] || seen[u] == clock) continue;
                seen[u] = clock;
                ++count;
            }
        }
        return open_count[v] = count;
    }

    // Unplaced variables that may be worth placing now and have a newly
    // placed neighbour since they were last tried.
    void collect() {
        candidates.clear();
        ++clock;
        size_t kept = 0;
        for (uint32_t c : open_list) {
            if (!is_open[c]) continue;
            open_list[kept++] = c;
            budget.charge(leaf.clauses[c].size() + 1);
            for (int l : leaf.clauses[c]) {
                const unsigned v = circuit::var_of(l) - 1;
                if (placed[v] || leaf.kind[v] == Sep || !dirty[v]) continue;
                if (seen[v] != clock) {
                    seen[v] = clock;
                    open_count[v] = 0;
                }
                if (++open_count[v] == 2) candidates.push_back(v);
            }
        }
        open_list.resize(kept);
        // One open clause: only if the variable closes all of its clauses.
        for (uint32_t c : open_list) {
            budget.charge(leaf.clauses[c].size() + 1);
            for (int l : leaf.clauses[c]) {
                const unsigned v = circuit::var_of(l) - 1;
                if (placed[v] || seen[v] != clock || open_count[v] != 1) continue;
                open_count[v] = 0;
                bool closes = true;
                for (const uint32_t *k = leaf.begin(v); k != leaf.end(v); ++k) closes &= remaining[*k >> 1] == 1;
                budget.charge(leaf.degree(v) + 1);
                if (closes)
                    candidates.push_back(v);
                else
                    dirty[v] = 0;
            }
        }
        std::sort(candidates.begin(), candidates.end());
    }

    // The slots that the clauses opened by v would get, without taking them.
    template <class F> void new_slots(unsigned v, F use) {
        size_t taken = 0;
        unsigned next = fresh;
        for (const uint32_t *k = leaf.begin(v); k != leaf.end(v); ++k) {
            if (touched[*k >> 1]) continue;
            const uint32_t s = taken < free_slots.size() ? free_slots[free_slots.size() - 1 - taken] : next++;
            ++taken;
            use(*k, s);
        }
    }

    void evaluate(unsigned v, uint64_t bound, Trial &t) {
        unsigned needed = fresh;
        new_slots(v, [&](uint32_t, uint32_t s) { needed = std::max(needed, s + 1); });
        if (needed > cur.open.words * 64) {
            const unsigned words = (needed + 63) / 64;
            budget.charge(uint64_t(cur.open.size()) * words * 2);
            cur.open.widen(words);
        }
        const unsigned w = cur.open.words;
        for (auto *m : {&sat[0], &sat[1], &add[0], &add[1], &close}) m->assign(w, 0);
        for (const uint32_t *k = leaf.begin(v); k != leaf.end(v); ++k) {
            const uint32_t c = *k >> 1;
            if (!touched[c]) continue;
            const uint64_t bit = 1ULL << (slot[c] % 64);
            sat[*k & 1][slot[c] / 64] |= bit;
            if (remaining[c] == 1) close[slot[c] / 64] |= bit;
        }
        // A clause that v opens stays unsatisfied under the value that makes its literal false.
        new_slots(v, [&](uint32_t code, uint32_t s) { add[!(code & 1)][s / 64] |= 1ULL << (s % 64); });
        budget.charge(leaf.degree(v) * 2 + w * 5 + cur.open.size() * 2 + cur.count() * 2 + 1);

        Layer &to = t.layer;
        to.open.reset(w);
        to.clear();
        t.aborted = false;
        t.next.assign(cur.count() * 2, -1);
        t.table.assign(64, none);
        memo[0].assign(cur.open.size(), -2);
        memo[1].assign(cur.open.size(), -2);
        scratch.resize(w);
        const bool hidden = leaf.kind[v] == Hidden;
        auto step = [&](uint32_t id, unsigned b) {
            int32_t &known = memo[b][id];
            if (known != -2) return known;
            budget.charge(3 * w + 8);
            const uint64_t *from = cur.open.at(id);
            bool conflict = false;
            for (unsigned i = 0; i < w; ++i) {
                scratch[i] = (from[i] & ~sat[b][i]) | add[b][i];
                conflict |= (scratch[i] & close[i]) != 0;
            }
            return known = conflict ? -1 : int32_t(to.open.intern(scratch.data()));
        };
        auto hash_of = [](const uint32_t *x, size_t n) {
            uint64_t h = 0xCBF29CE484222325ULL;
            for (size_t i = 0; i < n; ++i) h = (h ^ x[i]) * 0x100000001B3ULL;
            return size_t(h ^ (h >> 29));
        };
        // The state of the alternatives in `ids`.
        auto state = [&]() -> int32_t {
            budget.charge(2 * ids.size() + state_work);
            minimal(to.open);
            if (ids.empty()) return -1;
            size_t at = hash_of(ids.data(), ids.size()) & (t.table.size() - 1);
            for (; t.table[at] != none; at = (at + 1) & (t.table.size() - 1)) {
                const uint32_t s = t.table[at];
                if (to.start[s + 1] - to.start[s] == ids.size() &&
                    std::equal(ids.begin(), ids.end(), to.items.begin() + to.start[s]))
                    return int32_t(s);
            }
            const uint32_t s = uint32_t(to.count());
            to.items.insert(to.items.end(), ids.begin(), ids.end());
            to.start.push_back(uint32_t(to.items.size()));
            t.table[at] = s;
            if (size_t(s + 1) * 2 > t.table.size()) {
                t.table.assign(t.table.size() * 2, none);
                for (uint32_t i = 0; i <= s; ++i) {
                    size_t slot_ = hash_of(&to.items[to.start[i]], to.start[i + 1] - to.start[i]) &
                                   (t.table.size() - 1);
                    while (t.table[slot_] != none) slot_ = (slot_ + 1) & (t.table.size() - 1);
                    t.table[slot_] = i;
                }
            }
            return int32_t(s);
        };
        for (size_t i = 0; i < cur.count(); ++i) {
            const uint32_t *from = &cur.items[cur.start[i]], *end = &cur.items[0] + cur.start[i + 1];
            if (hidden) {
                ids.clear();
                for (const uint32_t *id = from; id != end; ++id)
                    for (unsigned b = 0; b < 2; ++b)
                        if (const int32_t next = step(*id, b); next >= 0) ids.push_back(uint32_t(next));
                t.next[2 * i] = state();
            } else {
                for (unsigned b = 0; b < 2; ++b) {
                    ids.clear();
                    for (const uint32_t *id = from; id != end; ++id)
                        if (const int32_t next = step(*id, b); next >= 0) ids.push_back(uint32_t(next));
                    t.next[2 * i + b] = state();
                }
            }
            budget.charge(2 * size_t(end - from));
            if (to.cost() > bound) {
                t.aborted = true;
                return;
            }
        }
    }

    // Sort `ids`, drop duplicates and the sets that contain another one.
    void minimal(const Pool &pool) {
        std::sort(ids.begin(), ids.end());
        ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
        if (ids.size() < 2) return;
        const unsigned w = pool.words;
        auto bits = [&](uint32_t id) {
            unsigned c = 0;
            for (unsigned i = 0; i < w; ++i) c += unsigned(__builtin_popcountll(pool.at(id)[i]));
            return c;
        };
        by_size.clear();
        for (uint32_t id : ids) by_size.push_back({bits(id), id});
        std::sort(by_size.begin(), by_size.end());
        keep.clear();
        size_t smaller = 0; // kept sets with fewer bits than the current one
        for (size_t i = 0; i < by_size.size(); ++i) {
            if (i && by_size[i].first != by_size[i - 1].first) smaller = keep.size();
            const uint64_t *mine = pool.at(by_size[i].second);
            bool contains = false;
            budget.charge(smaller * w + 1);
            for (size_t k = 0; k < smaller && !contains; ++k) {
                const uint64_t *other = pool.at(keep[k]);
                bool subset = true;
                for (unsigned x = 0; x < w && subset; ++x) subset = (other[x] & ~mine[x]) == 0;
                contains = subset;
            }
            if (!contains) keep.push_back(by_size[i].second);
        }
        ids.assign(keep.begin(), keep.end());
        std::sort(ids.begin(), ids.end());
    }

    void commit(unsigned v, Trial &t) {
        new_slots(v, [&](uint32_t code, uint32_t s) { slot[code >> 1] = s; });
        for (const uint32_t *k = leaf.begin(v); k != leaf.end(v); ++k) {
            const uint32_t c = *k >> 1;
            if (touched[c]) continue;
            if (!free_slots.empty() && free_slots.back() == slot[c])
                free_slots.pop_back();
            else
                fresh = std::max(fresh, slot[c] + 1);
        }
        for (const uint32_t *k = leaf.begin(v); k != leaf.end(v); ++k) {
            const uint32_t c = *k >> 1;
            ++touched[c];
            if (--remaining[c] == 0) {
                is_open[c] = 0;
                free_slots.push_back(slot[c]);
                slot[c] = none;
                continue;
            }
            if (!is_open[c]) {
                is_open[c] = 1;
                open_list.push_back(c);
            }
            budget.charge(leaf.clauses[c].size());
            for (int l : leaf.clauses[c]) dirty[circuit::var_of(l) - 1] = 1;
        }
        placed[v] = 1;
        std::swap(cur, t.layer);
        out.order.push_back(v);
        out.kind.push_back(leaf.kind[v]);
        out.next.push_back(std::move(t.next));
        out.width.push_back(unsigned(cur.count()));
        budget.charge(cur.count() + 1);
    }
};

Automaton compile(const Leaf &leaf, const std::vector<unsigned> &position, unsigned separators, Budget &budget) {
    const Distances d = distances(leaf, separators, budget);
    const unsigned n = unsigned(leaf.vars.size());
    // Each leaf variable goes into the slice of the earliest of its nearest separator variables.
    std::vector<std::pair<unsigned, unsigned>> slice; // (position or none, variable)
    std::vector<std::pair<unsigned, unsigned>> own;   // separator variables by position
    for (unsigned v = 0; v < n; ++v) {
        if (leaf.kind[v] == Sep) {
            own.push_back({position[leaf.sep[v]], v});
            continue;
        }
        unsigned first = none;
        for (unsigned w = 0; w < d.words; ++w)
            for (uint64_t x = d.set(v)[w]; x; x &= x - 1)
                first = std::min(first, position[w * 64 + unsigned(__builtin_ctzll(x))]);
        slice.push_back({first, v});
    }
    budget.charge(2 * size_t(n) + 1);
    std::sort(own.begin(), own.end());
    std::sort(slice.begin(), slice.end());
    Sweep sweep(leaf, d, budget);
    std::vector<unsigned> group;
    size_t at = 0;
    auto take = [&](unsigned pos) {
        group.clear();
        for (; at < slice.size() && slice[at].first == pos; ++at) group.push_back(slice[at].second);
        sweep.place(group);
    };
    for (const auto &[pos, v] : own) {
        if (sweep.dead()) break;
        sweep.place(v);
        take(pos);
    }
    // Without separator variables the whole leaf is one slice.
    if (!sweep.dead()) take(none);
    sweep.out.dead = sweep.dead();
    return std::move(sweep.out);
}

// ---------------------------------------------------------------- arithmetic modulo a prime

__extension__ typedef unsigned __int128 u128;

uint64_t mul(uint64_t a, uint64_t b, uint64_t p) { return uint64_t(u128(a) * b % p); }
uint64_t power(uint64_t a, uint64_t e, uint64_t p) {
    uint64_t r = 1;
    for (; e; e >>= 1, a = mul(a, a, p))
        if (e & 1) r = mul(r, a, p);
    return r;
}
bool is_prime(uint64_t n) {
    for (uint64_t q : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37})
        if (n % q == 0) return n == q;
    uint64_t d = n - 1;
    unsigned s = 0;
    for (; d % 2 == 0; d /= 2) ++s;
    for (uint64_t a : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37}) {
        uint64_t x = power(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool composite = true;
        for (unsigned i = 1; i < s && composite; ++i) {
            x = mul(x, x, n);
            composite = x != n - 1;
        }
        if (composite) return false;
    }
    return true;
}

// The entries are below 2^61, so 32 products fit into 128 bits.
struct Dot {
    uint64_t p;
    u128 sum = 0;
    unsigned pending = 0;
    void add(uint64_t a, uint64_t b) {
        sum += u128(a) * b;
        if (++pending == 32) {
            sum %= p;
            pending = 0;
        }
    }
    uint64_t value() const { return uint64_t(sum % p); }
};

// A function of the separator assignment as a product of matrices: one pair
// per level (separator variable), mats[k][b] of dims[k] x dims[k+1], with
// dims.front() == dims.back() == 1.
struct Chain {
    std::vector<unsigned> level; // positions in the separator order, ascending
    std::vector<unsigned> dims;
    std::vector<std::array<std::vector<uint64_t>, 2>> mats;
};

// The linear representation of a leaf: a state of the automaton before each
// separator variable is a coordinate; an entry counts the words of the
// leaf's own letters that lead from one state to the other.
// Without separator variables it is a number.
struct Compiled {
    Chain chain;
    uint64_t scalar = 1;
};

Compiled represent(const Automaton &a, const std::vector<unsigned> &levels, uint64_t p, Budget &budget) {
    const unsigned n = unsigned(a.order.size());
    uint64_t held = 0;
    // Rows of `m` are vectors over layer `from`; move them to layer `to`.
    auto run = [&](std::vector<uint64_t> &m, unsigned rows, unsigned from, unsigned to) {
        std::vector<uint64_t> out;
        for (unsigned t = from; t < to; ++t) {
            const unsigned w = a.width[t], w2 = a.width[t + 1];
            room(held + m.capacity() + out.capacity() + uint64_t(rows) * w2);
            budget.charge(size_t(rows) * (w * 2 + w2) + 1);
            out.assign(size_t(rows) * w2, 0);
            const bool hidden = a.kind[t] == Hidden;
            for (unsigned r = 0; r < rows; ++r)
                for (unsigned i = 0; i < w; ++i) {
                    const uint64_t x = m[size_t(r) * w + i];
                    if (!x) continue;
                    for (unsigned b = 0; b < (hidden ? 1u : 2u); ++b) {
                        const int32_t j = a.next[t][2 * i + b];
                        if (j < 0) continue;
                        uint64_t &cell = out[size_t(r) * w2 + unsigned(j)];
                        cell += x;
                        if (cell >= p) cell -= p;
                    }
                }
            m.swap(out);
        }
    };
    Compiled c;
    std::vector<unsigned> cuts;
    for (unsigned t = 0; t < n; ++t)
        if (a.kind[t] == Sep) cuts.push_back(t);
    std::vector<uint64_t> alpha{1};
    if (cuts.empty()) {
        run(alpha, 1, 0, n);
        c.scalar = alpha.empty() ? 0 : alpha[0];
        return c;
    }
    run(alpha, 1, 0, cuts[0]);
    c.chain.level = levels;
    c.chain.dims.push_back(1);
    for (size_t k = 0; k < cuts.size(); ++k) {
        const unsigned t = cuts[k], to = k + 1 < cuts.size() ? cuts[k + 1] : n;
        const unsigned rows = a.width[t], w1 = a.width[t + 1];
        c.chain.mats.emplace_back();
        for (unsigned b = 0; b < 2; ++b) {
            room(held + alpha.capacity() + uint64_t(rows) * w1);
            held += alpha.capacity();
            budget.charge(size_t(rows) * w1 + 1);
            std::vector<uint64_t> m(size_t(rows) * w1);
            for (unsigned i = 0; i < rows; ++i)
                if (const int32_t j = a.next[t][2 * i + b]; j >= 0) m[size_t(i) * w1 + unsigned(j)] = 1;
            run(m, rows, t + 1, to);
            if (k == 0) {
                // Fold the initial vector into the first pair.
                const unsigned w = a.width[to];
                room(held + m.capacity() + w);
                std::vector<uint64_t> first(w);
                budget.charge(size_t(rows) * w + 1);
                for (unsigned j = 0; j < w; ++j) {
                    Dot dot{p};
                    for (unsigned i = 0; i < rows; ++i) dot.add(alpha[i], m[size_t(i) * w + j]);
                    first[j] = dot.value();
                }
                m.swap(first);
            }
            held -= alpha.capacity();
            held += m.capacity();
            room(held);
            c.chain.mats.back()[b] = std::move(m);
        }
        c.chain.dims.push_back(a.width[to]);
    }
    return c;
}

// Rows in reduced echelon form.
struct Echelon {
    unsigned n;
    uint64_t p;
    Budget &budget;
    std::vector<std::vector<uint64_t>> rows;
    std::vector<unsigned> pivot;

    void insert(std::vector<uint64_t> v) {
        for (size_t q = 0; q < rows.size(); ++q) {
            const uint64_t f = v[pivot[q]];
            if (!f) continue;
            budget.charge(n - pivot[q]);
            const uint64_t g = p - f;
            for (unsigned j = pivot[q]; j < n; ++j)
                if (rows[q][j]) v[j] = uint64_t((u128(g) * rows[q][j] + v[j]) % p);
        }
        unsigned at = 0;
        while (at < n && !v[at]) ++at;
        if (at == n) return;
        const uint64_t inverse = power(v[at], p - 2, p);
        budget.charge(n - at);
        for (unsigned j = at; j < n; ++j)
            if (v[j]) v[j] = mul(v[j], inverse, p);
        for (size_t q = 0; q < rows.size(); ++q) {
            const uint64_t f = rows[q][at];
            if (!f) continue;
            budget.charge(n - at);
            const uint64_t g = p - f;
            for (unsigned j = at; j < n; ++j)
                if (v[j]) rows[q][j] = uint64_t((u128(g) * v[j] + rows[q][j]) % p);
        }
        rows.push_back(std::move(v));
        pivot.push_back(at);
    }
};

// The product of `a` with a leaf (or `a` alone), restricted to the vectors
// that some prefix of separator values reaches. `a` has one level per
// separator variable; the leaf only some of them, elsewhere it is the identity.
Chain forward(const Chain &a, const Chain *leaf, uint64_t p, Budget &budget) {
    const size_t levels = a.mats.size();
    Chain out;
    out.level = a.level;
    out.dims.push_back(1);
    std::vector<std::vector<uint64_t>> basis{{1}}, products;
    std::vector<uint64_t> t;
    uint64_t held = 0; // cells of the matrices of `out`
    unsigned d = 1;
    size_t at = 0; // next level of the leaf
    for (size_t k = 0; k < levels; ++k) {
        const unsigned r = a.dims[k], r2 = a.dims[k + 1];
        const bool here = leaf && at < leaf->level.size() && leaf->level[at] == a.level[k];
        const unsigned d2 = here ? leaf->dims[at + 1] : d;
        room(held + uint64_t(basis.size()) * 2 * r2 * d2 + uint64_t(r) * d2);
        products.clear();
        for (const auto &v : basis)
            for (unsigned b = 0; b < 2; ++b) {
                const auto &m = a.mats[k][b];
                const std::vector<uint64_t> *mid = &v;
                if (here) {
                    const auto &l = leaf->mats[at][b];
                    budget.charge(size_t(r) * d * d2 + 1);
                    t.assign(size_t(r) * d2, 0);
                    for (unsigned i = 0; i < r; ++i)
                        for (unsigned y = 0; y < d2; ++y) {
                            Dot dot{p};
                            for (unsigned x = 0; x < d; ++x)
                                if (const uint64_t e = v[size_t(i) * d + x]) dot.add(e, l[size_t(x) * d2 + y]);
                            t[size_t(i) * d2 + y] = dot.value();
                        }
                    mid = &t;
                }
                budget.charge(size_t(r) * r2 * d2 + 1);
                std::vector<uint64_t> image(size_t(r2) * d2);
                for (unsigned j = 0; j < r2; ++j)
                    for (unsigned y = 0; y < d2; ++y) {
                        Dot dot{p};
                        for (unsigned i = 0; i < r; ++i)
                            if (const uint64_t e = (*mid)[size_t(i) * d2 + y]) dot.add(e, m[size_t(i) * r2 + j]);
                        image[size_t(j) * d2 + y] = dot.value();
                    }
                products.push_back(std::move(image));
            }
        Echelon next{r2 * d2, p, budget, {}, {}};
        for (const auto &image : products) next.insert(image);
        const unsigned rank = unsigned(next.rows.size());
        out.mats.emplace_back();
        for (unsigned b = 0; b < 2; ++b) {
            auto &m = out.mats.back()[b];
            m.resize(basis.size() * rank);
            for (size_t i = 0; i < basis.size(); ++i)
                for (unsigned j = 0; j < rank; ++j) m[i * rank + j] = products[2 * i + b][next.pivot[j]];
        }
        budget.charge(basis.size() * rank * 2 + 1);
        held += 2 * uint64_t(basis.size()) * rank;
        out.dims.push_back(rank);
        basis = std::move(next.rows);
        d = d2;
        at += here;
    }
    return out;
}

Chain reversed(const Chain &a) {
    const size_t levels = a.mats.size();
    Chain out;
    out.level = a.level; // only equality with itself matters
    out.dims.assign(a.dims.rbegin(), a.dims.rend());
    out.mats.resize(levels);
    for (size_t k = 0; k < levels; ++k) {
        const unsigned r = a.dims[k], c = a.dims[k + 1];
        for (unsigned b = 0; b < 2; ++b) {
            auto &m = out.mats[levels - 1 - k][b];
            m.resize(size_t(r) * c);
            for (unsigned i = 0; i < r; ++i)
                for (unsigned j = 0; j < c; ++j) m[size_t(j) * r + i] = a.mats[k][b][size_t(i) * c + j];
        }
    }
    return out;
}

// Keep only what a prefix reaches, then only what a suffix can tell apart.
Chain reduce(const Chain &a, const Chain *leaf, uint64_t p, Budget &budget) {
    const Chain f = forward(a, leaf, p, budget);
    // A zero rank annihilates this prime only. Never reverse an empty basis.
    if (f.dims.back() == 0) return {};
    budget.charge(f.mats.size() + 1);
    Chain out = reversed(forward(reversed(f), nullptr, p, budget));
    out.level = a.level;
    return out;
}

uint64_t sum_all(const Chain &a, uint64_t p, Budget &budget) {
    std::vector<uint64_t> v{1}, next;
    for (size_t k = 0; k < a.mats.size(); ++k) {
        const unsigned r = a.dims[k], c = a.dims[k + 1];
        budget.charge(size_t(r) * c + 1);
        next.assign(c, 0);
        for (unsigned j = 0; j < c; ++j) {
            Dot dot{p};
            for (unsigned i = 0; i < r; ++i) {
                uint64_t e = a.mats[k][0][size_t(i) * c + j] + a.mats[k][1][size_t(i) * c + j];
                if (e >= p) e -= p;
                dot.add(v[i], e);
            }
            next[j] = dot.value();
        }
        v.swap(next);
    }
    return v.empty() ? 0 : v[0];
}

// ---------------------------------------------------------------- the count

std::optional<mpz_class> solve(const Input &in, const Split &split, uint64_t work_left, uint64_t product_work,
                               Budget &budget, std::string &detail, std::string &stage, Stats &stats) {
    const unsigned separators = unsigned(split.separator.size());
    stats.separator = separators;
    if (separators > max_separator) {
        detail = "separator of " + std::to_string(separators) + " variables";
        return {};
    }
    const std::vector<Leaf> leaves = make_leaves(in, split, budget);
    stats.leaves = unsigned(leaves.size());
    const std::vector<unsigned> order = separator_order(leaves, separators, budget);
    std::vector<unsigned> position(separators);
    for (unsigned i = 0; i < separators; ++i) position[order[i]] = i;

    std::vector<Automaton> automata;
    std::vector<std::vector<unsigned>> levels;
    for (const Leaf &leaf : leaves) {
        stage = "leaf " + std::to_string(automata.size() + 1) + " of " + std::to_string(leaves.size()) + " (" +
                std::to_string(leaf.vars.size()) + " variables, separator " + std::to_string(separators) + ")";
        // One leaf may not spend more than a quarter of what the whole search may.
        automata.push_back(
            budget.limited(work_left / 4, [&](Budget &b) { return compile(leaf, position, separators, b); }));
        const Automaton &a = automata.back();
        if (a.dead) {
            detail = "a leaf has no model";
            return mpz_class(0);
        }
        for (unsigned w : a.width) {
            stats.peak_states = std::max(stats.peak_states, w);
            stats.states += w;
        }
        levels.emplace_back();
        for (unsigned v : a.order)
            if (leaf.kind[v] == Sep) levels.back().push_back(position[leaf.sep[v]]);
    }
    stats.work = budget.used();

    // The count is below 2^letters. Take primes below 2^61 until their product exceeds it.
    const size_t primes = size_t(in.letters) / 60 + 1;
    stats.primes = unsigned(primes);
    stage = "the product of " + std::to_string(leaves.size()) + " leaves (separator " + std::to_string(separators) +
            ")";
    Budget product(product_work);
    mpz_class total = 0, modulus = 1;
    uint64_t p = (1ULL << 61) + 1;
    for (size_t i = 0; i < primes; ++i) {
        do p -= 2;
        while (!is_prime(p));
        Chain all;
        for (unsigned k = 0; k < separators; ++k) {
            all.level.push_back(k);
            all.mats.push_back({std::vector<uint64_t>{1}, std::vector<uint64_t>{1}});
        }
        all.dims.assign(separators + 1, 1);
        uint64_t scalar = 1;
        for (size_t l = 0; l < automata.size(); ++l) {
            Compiled c = represent(automata[l], levels[l], p, product);
            if (c.chain.level.empty()) {
                scalar = mul(scalar, c.scalar, p);
                continue;
            }
            const Chain leaf = reduce(c.chain, nullptr, p, product);
            if (leaf.dims.empty()) { scalar = 0; break; }
            all = reduce(all, &leaf, p, product);
            if (all.dims.empty()) { scalar = 0; break; }
            // The first prime is a lower bound for each of the others.
            if (i == 0 && product.used() > product_work / primes) {
                detail = "the product would need more than " + std::to_string(product.used() * primes) +
                         " units, over " + std::to_string(product_work);
                return {};
            }
            if (i == 0) {
                for (unsigned d : leaf.dims) stats.leaf_rank = std::max(stats.leaf_rank, d);
                for (unsigned d : all.dims) stats.product_rank = std::max(stats.product_rank, d);
            }
        }
        const uint64_t residue = scalar ? mul(scalar, sum_all(all, p, product), p) : 0;
        // Chinese remaindering: total + modulus * t = residue (mod p).
        const uint64_t have = mpz_fdiv_ui(total.get_mpz_t(), p);
        const uint64_t m = mpz_fdiv_ui(modulus.get_mpz_t(), p);
        const uint64_t t = mul((residue + p - have) % p, power(m, p - 2, p), p);
        total += modulus * circuit::integer(t);
        modulus *= circuit::integer(p);
        stats.product_work = product.used();
    }
    total <<= in.free_visible;
    detail = "separator " + std::to_string(separators) + ", leaves " + std::to_string(stats.leaves) +
             ", peak states " + std::to_string(stats.peak_states) + ", leaf rank " +
             std::to_string(stats.leaf_rank) + ", product rank " + std::to_string(stats.product_rank) + ", primes " +
             std::to_string(stats.primes) + ", product work " + std::to_string(stats.product_work);
    return total;
}

template <class F>
std::optional<mpz_class> run(unsigned n, const Clauses &clauses, const Projection *visible, uint64_t work,
                             uint64_t product_work, std::string &detail, Stats *stats, F split) {
    Stats local;
    Stats &s = stats ? *stats : local;
    s = Stats{};
    Budget budget(work);
    detail.clear();
    std::string stage = "unit propagation";
    std::optional<mpz_class> result;
    try {
        const Input in = propagate(n, clauses, visible, budget);
        stage = "the search for a separator";
        if (in.conflict) {
            detail = "contradiction by unit propagation";
            result = mpz_class(0);
        } else if (in.rows.empty()) {
            detail = "no clauses";
            result = mpz_class(1) << in.free_visible;
        } else if (const auto parts = split(in, budget, detail)) {
            result = solve(in, *parts, work, product_work, budget, detail, stage, s);
        }
    } catch (const circuit::OutOfBudget &) {
        detail = "work limit in " + stage;
    } catch (const TooLarge &) {
        detail = "memory limit in " + stage;
    } catch (const std::bad_alloc &) {
        detail = "memory";
    }
    if (!s.work) s.work = budget.used();
    return result;
}
} // namespace

std::optional<mpz_class> count(unsigned n, const Clauses &clauses, const Projection *visible, uint64_t work,
                               uint64_t product_work, std::string &detail, Stats *stats) {
    return run(n, clauses, visible, work, product_work, detail, stats,
               [](const Input &in, Budget &budget, std::string &why) {
                   // The search for a separator may not spend more than a quarter of the work.
                   return budget.limited(budget.remaining() / 4,
                                         [&](Budget &b) { return Components(in, b).search(why); });
               });
}

std::optional<mpz_class> count_with_separator(unsigned n, const Clauses &clauses, const Projection *visible,
                                              const std::vector<unsigned> &separator, uint64_t work,
                                              uint64_t product_work, std::string &detail, Stats *stats) {
    return run(n, clauses, visible, work, product_work, detail, stats,
               [&](const Input &in, Budget &budget, std::string &) -> std::optional<Split> {
                   return Components(in, budget).given(separator);
               });
}

} // namespace GanakInt::star
