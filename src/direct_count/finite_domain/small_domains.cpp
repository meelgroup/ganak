// SPDX-License-Identifier: MIT
// Bit-sliced exact counting for binary CSPs with at most eight live labels
// per domain. An aligned column index is only an internal label numbering.
#include "subtotal.hpp"

#include <algorithm>
#include <numeric>

namespace GanakInt::finite_domain {
namespace {
// Each bit denotes one domain. Each search column stores the domains in
// which a particular label is still allowed.
struct Mask {
    std::array<Word, 4> data{};
    void add(int v) { data[v / 64] |= bit(v % 64); }
    int size() const {
        int count = 0;
        for (auto v : data)
            count += std::popcount(v);
        return count;
    }
    int first() const {
        for (int i = 0; i < 4; ++i) {
            if (data[i])
                return 64 * i + std::countr_zero(data[i]);
        }
        return max_domains;
    }
    explicit operator bool() const { return (data[0] | data[1] | data[2] | data[3]) != 0; }
    Mask operator|(const Mask &rhs) const {
        Mask result;
        for (int i = 0; i < 4; ++i)
            result.data[i] = data[i] | rhs.data[i];
        return result;
    }
    Mask operator&(const Mask &rhs) const {
        Mask result;
        for (int i = 0; i < 4; ++i)
            result.data[i] = data[i] & rhs.data[i];
        return result;
    }
    Mask operator-(const Mask &rhs) const {
        Mask result;
        for (int i = 0; i < 4; ++i)
            result.data[i] = data[i] & ~rhs.data[i];
        return result;
    }
    bool operator==(const Mask &) const = default;
    bool operator<(const Mask &rhs) const { return data < rhs.data; }
};
using Tables = std::vector<std::vector<std::vector<Word>>>;
using Neighbors = std::vector<std::vector<int>>;
struct SearchState {
    Budget &budget;
    uint64_t nodes = 0;
    void charge(uint64_t amount) { budget.charge(amount); }
};

using Labels = std::array<int, 8>;
struct Layer {
    Mask adjacent;
    // row[a][b] contains the variables losing value b when this one takes a.
    std::array<std::array<Mask, 8>, 8> row{};
    std::array<unsigned char, 8> targets{};
};
struct Program {
    int width = 0;
    std::array<Mask, 8> initial{}, exception[8]{};
    Mask active{};
    bool aligned = true;
    // Every relation is unchanged by every permutation of the labels, as in
    // a graph coloring. Then the count of a state does not depend on which
    // label owns which column.
    bool label_symmetric = true;
    std::vector<Layer> layer;
    std::array<Mask, max_domains> flag{};
    // Contract a variable if every compatible assignment to its remaining
    // neighbours has exactly the same number of extensions. No equality of
    // local labels or completeness of a neighbourhood is assumed.
    int constant_extensions(int u, Mask boundary) const {
        int extensions = -1;
        auto visit = [&](auto &self, Mask left, const std::array<Mask, 8> &domains) -> bool {
            if (!left) {
                int count = 0;
                for (int a = 0; a < width; ++a)
                    count += bool(domains[a] & flag[u]);
                if (extensions < 0)
                    extensions = count;
                return extensions == count;
            }
            const int v = left.first();
            left = left - flag[v];
            for (int a = 0; a < width; ++a)
                if (domains[a] & flag[v]) {
                    auto child = domains;
                    for (Word cols = layer[v].targets[a]; cols;) {
                        int b = take(cols);
                        child[b] = child[b] - layer[v].row[a][b];
                    }
                    if (!self(self, left, child))
                        return false;
                }
            return true;
        };
        // If the boundary is inconsistent there are no global solutions.
        return visit(visit, boundary, initial) ? std::max(extensions, 0) : -1;
    }
    mpz_class contract(SearchState &tick) {
        mpz_class multiplier = 1;
        Mask pending = active;
        while (pending) {
            const int u = pending.first();
            pending = pending - flag[u];
            const auto boundary = layer[u].adjacent & active;
            if (boundary.size() > 3)
                continue;
            // constant_extensions tries every boundary assignment.
            tick.charge(uint64_t(1) << (3 * boundary.size()));
            const int factor = constant_extensions(u, boundary);
            if (factor < 0)
                continue;
            if (!factor)
                return 0;
            multiplier *= factor;
            active = active - flag[u];
            for (auto &col : initial)
                col = col - flag[u];
            pending = pending | boundary;
        }
        return multiplier;
    }
    Program(int n, const Domains &live, const Tables &tab, const Neighbors &adj, SearchState &tick)
        : layer(n) {
        std::vector<Labels> values(n), index(n);
        std::vector<int> sizes(n);
        for (int u = 0; u < n; ++u) {
            require(live[u] && std::popcount(live[u]) <= 8);
            for (Word x = live[u]; x;)
                values[u][sizes[u]++] = take(x);
            width = std::max(width, sizes[u]);
            flag[u].add(u);
            active = active | flag[u];
        }
        // A missing reverse arc would invalidate order-independent search.
        // Validate incidence even when called outside the usual compiler.
        std::vector<Mask> arcs(n);
        for (int u = 0; u < n; ++u) {
            require(int(tab[u].size()) == n);
            for (int v : adj[u]) {
                require(v >= 0 && v < n && u != v);
                arcs[u] = arcs[u] | flag[v];
            }
        }
        for (int u = 0; u < n; ++u)
            for (int v : adj[u])
                require(bool(arcs[v] & flag[u]));
        // Traverse a spanning forest. Align as many forbidden pairs as
        // possible. Unmatched and conflicting pairs remain explicit.
        std::vector<unsigned char> seen(n);
        for (int pass = width; pass >= 1; --pass)
            for (int root = 0; root < n; ++root) {
                if (seen[root] || sizes[root] != pass)
                    continue;
                std::iota(index[root].begin(), index[root].end(), 0);
                std::vector<int> q{root};
                seen[root] = 1;
                for (size_t j = 0; j < q.size(); ++j) {
                    int u = q[j];
                    tick.charge(1 + adj[u].size());
                    require(int(tab[u].size()) == n);
                    for (int v : adj[u]) {
                        require(v >= 0 && v < n && u != v);
                        require(tab[u][v].size() >= size_t(std::bit_width(live[u])));
                        if (seen[v])
                            continue;
                        seen[v] = 1;
                        q.push_back(v);
                        unsigned avail = (1u << width) - 1;
                        index[v].fill(-1);
                        for (int i = 0; i < sizes[u]; ++i) {
                            auto ban = tab[u][v][values[u][i]] & live[v];
                            if (!std::has_single_bit(ban))
                                continue;
                            int k = std::popcount(live[v] & (ban - 1));
                            int a = index[u][i];
                            if (index[v][k] >= 0)
                                continue;
                            index[v][k] = a;
                            avail &= ~(1u << a);
                        }
                        for (int k = 0; k < sizes[v]; ++k)
                            if (index[v][k] < 0) {
                                index[v][k] = std::countr_zero(avail);
                                avail &= avail - 1;
                            }
                    }
                }
            }
        for (int u = 0; u < n; ++u) {
            tick.charge(1 + adj[u].size());
            auto &L = layer[u];
            for (int i = 0; i < sizes[u]; ++i) {
                int a = index[u][i];
                initial[a] = initial[a] | flag[u];
            }
            for (int v : adj[u]) {
                require(tab[v][u].size() >= size_t(std::bit_width(live[v])));
                for (int i = 0; i < sizes[u]; ++i) {
                    int a = index[u][i];
                    Word ban = tab[u][v][values[u][i]] & live[v];
                    for (int j = 0; j < sizes[v]; ++j) {
                        int b = index[v][j];
                        bool forward = ban & bit(values[v][j]);
                        bool reverse = tab[v][u][values[v][j]] & bit(values[u][i]);
                        require(forward == reverse);
                        if (!forward)
                            continue;
                        L.adjacent = L.adjacent | flag[v];
                        L.row[a][b] = L.row[a][b] | flag[v];
                        L.targets[a] |= uint8_t(1u << b);
                        if (a != b)
                            aligned = false;
                    }
                }
            }
        }
        // A transposition can be used only where both transposed columns
        // agree and the binary tables are unchanged by that permutation.
        for (int u = 0; u < n; ++u) {
            auto &L = layer[u];
            for (int a = 0; a < width; a++)
                for (int b = a + 1; b < width; b++) {
                    bool mismatch = !(L.row[a][a] == L.row[b][b]);
                    if (!aligned) {
                        mismatch |= !(L.row[a][b] == L.row[b][a]);
                        for (int i = 0; i < width && !mismatch; ++i)
                            if (i != a && i != b)
                                mismatch = !(L.row[i][a] == L.row[i][b] && L.row[a][i] == L.row[b][i]);
                    }
                    if (mismatch) {
                        exception[a][b] = exception[a][b] | flag[u];
                        label_symmetric = false;
                    }
                }
        }
    }
};

// Once enough satisfying leaves have been seen, test whether recursive
// subproblems recur. A fixed solver call owns the table. After propagation
// the union of live columns is the active set and the compiled relations
// are immutable. Column order is retained unless the labels are
// interchangeable. Then states that differ by a permutation of columns have
// the same count, and sorting the columns gives one key for all of them.
// Columns beyond the program width are empty in every state, so a matching
// permutation can always keep them in place.
template <int K> struct DomainMemo {
    using Key = std::array<Word, 4 * K>;
    static constexpr unsigned slot_bits = 15;
    struct Entry {
        Key key{};
        Subtotal count;
    };
    std::vector<Entry> table;
    unsigned leaves = 0;
    Word queries = 0, hits = 0;
    bool enabled = false;

    Subtotal leaf() {
        if (leaves < 64 && ++leaves == 64)
            enabled = true;
        return 1;
    }
    template <class State, class Compute>
    Subtotal evaluate(const State &d, bool label_symmetric, Compute compute) {
        if (table.empty())
            table.resize(1u << slot_bits);
        State canonical = d;
        if (label_symmetric)
            std::sort(canonical.begin(), canonical.end());
        const auto key = std::bit_cast<Key>(canonical);
        Word h = 0;
        for (Word v : key)
            h = std::rotl(h ^ v, 25) * 0x9e3779b97f4a7c15ULL;
        auto &e = table[h >> (64 - slot_bits)];
        if (++queries == 16384 && hits < queries / 100)
            enabled = false;
        // An empty slot has an all-zero key. Empty states return at leaf().
        if (e.key == key) {
            ++hits;
            return e.count;
        }
        Subtotal value = compute();
        // Descendants may have reused this slot. Replace the entire entry.
        e = {key, value};
        return value;
    }
};

template <int K, bool Diagonal> struct Run {
    using State = std::array<Mask, K>;
    const Program &p;
    SearchState &tick;
    static void classify(const State &d, Mask &any, Mask &two, Mask &three) {
        if constexpr (K == 3) {
            Mask x = d[0] | d[1], y = d[0] & d[1];
            any = x | d[2];
            two = y | (x & d[2]);
            three = y & d[2];
        } else if constexpr (K == 4) {
            Mask t = d[0] | d[1], a = d[0] & d[1], s = d[2] | d[3], b = d[2] & d[3];
            any = t | s;
            two = a | b | (t & s);
            three = (a & s) | (b & t);
        } else {
            any = two = three = Mask{};
            for (auto col : d) {
                three = three | (two & col);
                two = two | (any & col);
                any = any | col;
            }
        }
    }
    static void apply(State &d, const Layer &l, int a) {
        if constexpr (Diagonal)
            d[a] = d[a] - l.row[a][a];
        else
            for (Word cols = l.targets[a]; cols;) {
                int b = take(cols);
                d[b] = d[b] - l.row[a][b];
            }
    }
    static Mask fewest(const State &d, Mask active) {
        if constexpr (K <= 3)
            return active;
        if constexpr (K == 4) {
            Mask x = active - (d[0] & d[1] & d[2] & d[3]);
            return x ? x : active;
        }
        std::array<Mask, K> levels{};
        for (int i = 0; i < K; ++i) {
            for (int j = i; j; --j)
                levels[j] = levels[j] | (levels[j - 1] & d[i]);
            levels[0] = levels[0] | d[i];
        }
        for (int i = 3; i < K; ++i)
            if (auto x = active - levels[i])
                return x;
        return active;
    }
    int choose(const State &d, Mask active, Mask tight) const {
        const auto candidate = tight ? tight : fewest(d, active);
        int score = -1, answer = -1;
        for (int w = 0; w < 4; ++w)
            for (Word avail = candidate.data[w]; avail;) {
                int u = 64 * w + take(avail);
                const Layer &l = p.layer[u];
                int value = (l.adjacent & active).size();
                if (tight && (l.adjacent & tight)) {
                    int total = 0, peak = 0;
                    for (int a = 0; a < K; ++a)
                        if (d[a] & p.flag[u]) {
                            int hits = 0;
                            if constexpr (Diagonal)
                                hits = (l.row[a][a] & tight & d[a]).size();
                            else
                                for (Word cols = l.targets[a]; cols;) {
                                    int b = take(cols);
                                    hits += (l.row[a][b] & tight & d[b]).size();
                                }
                            total += hits;
                            peak = std::max(peak, hits);
                        }
                    value += 6 * total - 4 * peak;
                }
                if (value > score) {
                    answer = u;
                    score = value;
                }
            }
        return answer;
    }
    DomainMemo<K> memo{};
    Subtotal count(State d, Mask active) {
        // A node classifies the labels, looks up the memo, may split
        // components and scans the active domains for a branching choice.
        // Measured on Track 1 inputs: about ten units per label plus one
        // per active domain.
        ++tick.nodes;
        tick.budget.charge(10 * K + active.size());
        Mask tight;
        for (;;) {
            if (!active)
                return memo.leaf();
            Mask any, two, three;
            classify(d, any, two, three);
            if (!(any == active))
                return 0;
            Mask forced = active - two;
            if (!forced) {
                tight = active - three;
                break;
            }
            int v = forced.first();
            Mask f = p.flag[v];
            int a = 0;
            while (!(d[a] & f))
                ++a;
            d[a] = d[a] - f;
            active = active - f;
            apply(d, p.layer[v], a);
        }
        // Below this size a component split is cheap enough to try at every
        // node. Independent parts multiply, and each part has a smaller,
        // more reusable memo key.
        constexpr int split_limit = 36;
        if (active.size() <= split_limit) {
            const Mask part = component(d, active);
            if (!(part == active)) {
                State inside = d, outside = d;
                for (auto &col : inside)
                    col = col & part;
                for (auto &col : outside)
                    col = col - part;
                Subtotal total = count(inside, part);
                if (!total.zero())
                    total.multiply(count(outside, active - part));
                return total;
            }
        }
        if (memo.enabled && active.size() <= 64)
            return memo.evaluate(d, p.label_symmetric, [&] { return branch(d, active, tight); });
        return branch(d, active, tight);
    }
    // Domains still connected to the first active domain by a forbidden
    // pair of labels that both are still allowed.
    Mask component(const State &d, Mask active) const {
        Mask reached, front = p.flag[active.first()];
        while (front) {
            reached = reached | front;
            Mask next;
            while (front) {
                const int u = front.first();
                front = front - p.flag[u];
                const Layer &l = p.layer[u];
                for (int a = 0; a < K; ++a)
                    if (d[a] & p.flag[u])
                        for (Word cols = l.targets[a]; cols;) {
                            const int b = take(cols);
                            next = next | (l.row[a][b] & d[b]);
                        }
            }
            front = (next & active) - reached;
        }
        return reached;
    }
    Subtotal branch(State d, Mask active, Mask tight) {
        int v = choose(d, active, tight);
        Mask f = p.flag[v];
        active = active - f;
        int idx[K], mult[K], num = 0;
        for (int a = 0; a < K; ++a)
            if (d[a] & f) {
                d[a] = d[a] - f;
                int k = 0;
                for (; k < num; ++k) {
                    int b = idx[k];
                    if (d[a] == d[b] && !(p.exception[b][a] & (active | f)))
                        break;
                    // Even when a global transposition fails, equal projected
                    // children represent identical remaining assignments.
                    if constexpr (!Diagonal) {
                        bool eq = true;
                        for (int j = 0; j < K && eq; ++j)
                            eq = (d[j] - p.layer[v].row[a][j]) == (d[j] - p.layer[v].row[b][j]);
                        if (eq)
                            break;
                    }
                }
                if (k == num) {
                    idx[k] = a;
                    mult[k] = 0;
                    ++num;
                }
                ++mult[k];
            }
        Subtotal total = 0;
        for (int k = 0; k < num; ++k) {
            auto next = d;
            apply(next, p.layer[v], idx[k]);
            total.add(count(next, active), mult[k]);
        }
        return total;
    }
    Subtotal start() {
        State d;
        std::copy_n(p.initial.begin(), K, d.begin());
        return count(d, p.active);
    }
};

template <int Width> mpz_class execute(const Program &program, SearchState &state) {
    if (program.aligned)
        return Run<Width, true>{program, state}.start().integer();
    return Run<Width, false>{program, state}.start().integer();
}

} // namespace

mpz_class count_small_domains(const Problem &problem, Budget &budget, std::string &detail) {
    SearchState state{budget};
    Program program(problem.n, problem.domain, problem.row, problem.adj, state);
    const auto factor = program.contract(state);
    detail = "relations width=" + std::to_string(program.width) + (program.aligned ? " aligned" : " full") +
             (program.label_symmetric ? " symmetric" : "") +
             " contracted=" + std::to_string(problem.n - program.active.size());
    if (!factor || !program.active)
        return factor;
    mpz_class count;
    if (program.width <= 3)
        count = execute<3>(program, state);
    else if (program.width == 4)
        count = execute<4>(program, state);
    else if (program.width == 5)
        count = execute<5>(program, state);
    else
        count = execute<8>(program, state);
    detail += " nodes=" + std::to_string(state.nodes);
    return mpz_class(count * factor);
}

} // namespace GanakInt::finite_domain
