// SPDX-License-Identifier: MIT
#include "color_projection.hpp"

#include <algorithm>
#include <bit>
#include <map>
#include <numeric>
#include <sstream>
#include <unordered_set>

namespace GanakInt::finite_domain::color_projection {
namespace {
using Word = uint64_t;
struct Unsupported {};
struct DenseImages {};
void require(bool condition) {
    if (!condition) throw Unsupported{};
}

using Key = std::array<Word, 4>;
struct Hash {
    size_t operator()(const Key &key) const noexcept {
        Word h = 0;
        for (auto v : key) h = (h ^ v) * 0x9e3779b97f4a7c15ULL;
        return h ^ (h >> 32);
    }
};

struct Graph {
    int n = 0, k = 0, bits = 0;
    std::vector<int> pin;
    std::vector<std::vector<int>> adj;
    bool full = false;
    std::vector<std::array<Key, 7>> image;
    std::vector<int> shown;
};

// The incidence pattern only proposes a partition. Check every clause on
// local bit patterns. A wide clause forbids one pair of codes. A local
// clause deletes codes, while units will be applied after alignment.
Graph decode(int nv, const circuit::Clauses &rows, const circuit::Projection &visible,
             const Prices &prices, circuit::Budget &work, const std::vector<int> &vars,
             circuit::Clauses *blocks) {
    require(nv > 0 && nv <= 768);
    int width = 0;
    for (const auto &row : rows) {
        width = std::max(width, int(row.size()));
    }
    require(width == 4 || width == 6);
    work.charge(nv * 8 + rows.size() * 20);
    const int b = width / 2;
    std::vector<std::vector<int>> occur(nv + 1);
    for (int j = 0; j < int(rows.size()); ++j)
        if (int(rows[j].size()) == width)
            for (int x : rows[j]) occur[std::abs(x)].push_back(j);
    std::vector<int> group(nv + 1), offset(nv + 1), sizes(nv);
    std::map<std::vector<int>, int> index;
    Graph g;
    g.full = std::count(visible.begin(), visible.end(), 1) == nv;
    for (int x = 1; x <= nv; ++x) {
        require(!occur[x].empty());
        auto [it, fresh] = index.emplace(occur[x], g.n);
        if (fresh) ++g.n;
        group[x] = it->second;
        offset[x] = sizes[group[x]]++;
        require(offset[x] < b);
        if (visible[x] && (!g.full || prices[x][0] != 1 || prices[x][1] != 1))
            g.shown.push_back(x);
    }
    const int n = g.n;
    require(n * b == nv && n <= 256 && g.shown.size() <= (g.full ? 16 : 256));
    g.bits = int(g.shown.size());
    const unsigned codes = (1u << (1 << b)) - 1;
    std::vector<unsigned> domain(n, codes), units(n, codes);
    work.charge(8 * n * n);
    std::vector<std::array<unsigned, 8>> ban(n * n);
    g.adj.resize(n);
    for (const auto &row : rows) {
        const int u = group[std::abs(row.front())];
        int v = -1;
        unsigned pattern[2]{}, mask[2]{};
        for (int x : row) {
            int var = std::abs(x), other = group[var] != u;
            if (other) {
                if (v == -1) v = group[var];
                require(v == group[var]);
            }
            unsigned bit = 1u << offset[var];
            require(!(mask[other] & bit));
            mask[other] |= bit;
            if (x < 0) pattern[other] |= bit;
        }
        if (v == -1) {
            auto &live = row.size() == 1 ? units[u] : domain[u];
            for (unsigned a = 0; a < (1u << b); ++a)
                if ((a & mask[0]) == pattern[0]) live &= ~(1u << a);
        } else {
            // Distinct variables on exactly two vertices, hence two full codes.
            require(int(row.size()) == width);
            ban[u * n + v][pattern[0]] |= 1u << pattern[1];
            ban[v * n + u][pattern[1]] |= 1u << pattern[0];
        }
    }
    g.k = std::popcount(domain[0]);
    require(g.k >= 3 && g.k <= 7 && (g.k <= 5 || n <= 128));
    for (int u = 0; u < n; ++u) {
        require(std::popcount(domain[u]) == g.k);
        for (int v = 0; v < n; ++v) {
            auto &table = ban[u * n + v];
            if (std::any_of(table.begin(), table.end(), [](unsigned m) { return m != 0; }))
                g.adj[u].push_back(v);
        }
    }
    // Sparse graphs can have enormous numbers of colorings and be easy
    // to decompose by ordinary counting. Avoid enumerating such graphs.
    if (n > 24)
        for (const auto &neighbors : g.adj) require(int(neighbors.size()) >= g.k);
    // Transport labels across edges. Each forbidden-pair table, including
    // every non-tree edge, must be exactly equality in the transported basis.
    std::vector<std::array<int, 7>> code(n);
    std::vector<bool> linked(n);
    std::vector<int> queue{0};
    linked[0] = true;
    unsigned allowed = domain[0];
    for (int c = 0; c < g.k; ++c) {
        code[0][c] = std::countr_zero(allowed);
        allowed &= allowed - 1;
    }
    for (size_t j = 0; j < queue.size(); ++j) {
        int u = queue[j];
        for (int v : g.adj[u]) {
            unsigned covered = 0;
            for (int c = 0; c < g.k; ++c) {
                unsigned m = ban[u * n + v][code[u][c]] & domain[v];
                require(std::has_single_bit(m));
                covered |= m;
                if (!linked[v]) code[v][c] = std::countr_zero(m);
                require(m == (1u << code[v][c]));
            }
            require(covered == domain[v]);
            if (!linked[v]) {
                linked[v] = true;
                queue.push_back(v);
            }
        }
    }
    require(int(queue.size()) == n);
    g.pin.assign(n, -1);
    g.image.resize(n);
    for (int u = 0; u < n; ++u) {
        unsigned live = units[u] & domain[u];
        if (live == domain[u]) continue;
        require(std::has_single_bit(live));
        for (int c = 0; c < g.k; ++c)
            if (live == (1u << code[u][c])) g.pin[u] = c;
    }
    for (int j = 0; j < g.bits; ++j) {
        int x = g.shown[j], u = group[x];
        for (int c = 0; c < g.k; ++c)
            if ((code[u][c] >> offset[x]) & 1) g.image[u][c][j / 64] |= Word{1} << (j % 64);
    }
    if (blocks) {
        const auto start = blocks->size();
        blocks->resize(start + n);
        for (int x = 1; x <= nv; ++x)
            (*blocks)[start + group[x]].push_back(vars[x - 1]);
    }
    return g;
}

// Distinct components have disjoint projection bits. Verify all of
// them before searching any of them, then take the Cartesian product.
// Return global price indices so the temporary local CNFs can be freed.
std::vector<Graph> split(unsigned n, const circuit::Clauses &rows,
                         const circuit::Projection &visible, const Prices &prices,
                         circuit::Budget &work, Answer &total, circuit::Clauses *blocks) {
    require(n && n <= max_vars && !rows.empty() && rows.size() <= max_rows);
    require(visible.size() == n + 1 && prices.size() == n + 1 && !visible[0]);
    work.charge(6 * n + 15 * rows.size());
    std::vector<std::vector<unsigned>> incident(n + 1);
    for (unsigned j = 0; j < rows.size(); ++j) {
        require(!rows[j].empty() && rows[j].size() <= 6);
        for (int x : rows[j]) {
            require(x && x >= -int(n) && x <= int(n));
            incident[std::abs(x)].push_back(j);
        }
    }
    std::vector<Graph> components;
    std::vector<int> local(n + 1);
    std::vector<bool> visited(rows.size());
    for (unsigned root = 1; root <= n; ++root) {
        require(visible[root] <= 1);
        require(visible[root] || (prices[root][0] == 1 && prices[root][1] == 1));
        if (local[root]) continue;
        if (incident[root].empty()) {
            if (visible[root]) {
                total.models *= 2;
                total.mass *= prices[root][0] + prices[root][1];
            }
            continue;
        }
        std::vector<int> vars{int(root)};
        local[root] = -1;
        circuit::Clauses block;
        for (size_t j = 0; j < vars.size(); ++j) {
            for (unsigned i : incident[vars[j]]) {
                if (visited[i]) continue;
                visited[i] = true;
                block.push_back(rows[i]);
                for (int x : rows[i]) {
                    int v = std::abs(x);
                    if (local[v]) continue;
                    local[v] = -1;
                    vars.push_back(v);
                    require(vars.size() <= 768);
                }
            }
        }
        std::sort(vars.begin(), vars.end());
        circuit::Projection show(vars.size() + 1);
        Prices weights(vars.size() + 1);
        for (int j = 0; j < int(vars.size()); ++j) {
            local[vars[j]] = j + 1;
            show[j + 1] = visible[vars[j]];
            weights[j + 1] = prices[vars[j]];
        }
        for (auto &row : block)
            for (int &x : row) x = x < 0 ? -local[-x] : local[x];
        auto g = decode(int(vars.size()), block, show, weights, work, vars, blocks);
        for (auto &x : g.shown) x = vars[x - 1];
        components.push_back(std::move(g));
    }
    return components;
}

struct Stats {
    Word decisions = 0, conflicts = 0, forced = 0;
};

// Projected counting needs a collision-checked set of extendible tuples.
// With no hidden variables each full assignment counts exactly once.
// In that case the tuple needs only priced bits and stores multiplicity.
struct Images {
    std::unordered_set<Key, Hash> distinct;
    std::vector<Word> multiplicity;
    Word models = 0;

    template<class F> void visit(F f) const {
        for (const Key &key : distinct) f(key, 1);
        for (size_t j = 0; j < multiplicity.size(); ++j)
            if (multiplicity[j]) f(Key{j}, multiplicity[j]);
    }
};

template<int W> struct Mask {
    Word w[W]{};
    void add(int v) { w[v / 64] |= Word{1} << (v % 64); }
    void remove(int v) { w[v / 64] &= ~(Word{1} << (v % 64)); }
    bool has(int v) const { return (w[v / 64] >> (v % 64)) & 1; }
    int size() const {
        int s = 0;
        for (auto m : w) s += std::popcount(m);
        return s;
    }
    int pop() {
        for (int i = 0; i < W; ++i)
            if (w[i]) {
                int v = std::countr_zero(w[i]);
                w[i] &= w[i] - 1;
                return 64 * i + v;
            }
        return -1;
    }
    Mask operator&(const Mask &other) const {
        Mask out;
        for (int i = 0; i < W; ++i) out.w[i] = w[i] & other.w[i];
        return out;
    }
    bool any() const {
        Word r = 0;
        for (auto m : w) r |= m;
        return r;
    }
};

template<int W, bool Wide> struct State {
    Mask<W> open, avail[Wide ? 7 : 5], low, high, pending, above;
    unsigned used = 0;

    // low + 2*high encodes (2 - remaining colors) mod 4. For six
    // or seven colors an extra bit distinguishes 6/7 from 2/3.
    // pending distinguishes one from five and catches empty domains.
    void add(int v, int k) {
        open.add(v);
        if constexpr (Wide) above.add(v);
        if ((10 - k) & 1) low.add(v);
        if ((10 - k) & 2) high.add(v);
        for (int c = 0; c < k; ++c) avail[c].add(v);
    }

    bool assign(int v, int c, const Mask<W> &neighbors) {
        open.remove(v);
        used |= 1u << c;
        Word bad = 0;
        for (int i = 0; i < W; ++i) {
            Word lost = open.w[i] & neighbors.w[i] & avail[c].w[i];
            bad |= lost & pending.w[i];
            avail[c].w[i] ^= lost;
            Word next = lost & ~(low.w[i] | high.w[i]);
            if constexpr (Wide) {
                pending.w[i] |= next & ~above.w[i];
                above.w[i] &= ~next; // six becomes five
            } else pending.w[i] |= next;
            high.w[i] ^= lost & low.w[i];
            low.w[i] ^= lost;
        }
        return !bad;
    }

    Mask<W> two() const {
        Mask<W> out;
        for (int i = 0; i < W; ++i) out.w[i] = open.w[i] & ~(low.w[i] | high.w[i]);
        return out;
    }
};

template<int W, bool Wide = false> class Search {
    const Graph &g;
    circuit::Budget &work;
    Stats &st;
    Images &seen;
    bool alternate;
    Mask<W> adj[64 * W], projected;
    int paint[64 * W]{};
    std::vector<int> observed;
    std::vector<std::array<int, 7>> permutations;
    struct Saturated {};
    unsigned pilot = 0, deep = 0;


    // Renaming unfixed colors need not preserve the projection or its
    // price. Restore *all* names, deduplicate images, price only once.
    void model(unsigned used, Word ways = 1) {
        work.charge(permutations.size() * (20 + observed.size()));
        for (const auto &p : permutations) {
            if (g.full) {
                // Permutations agreeing on used colors produce the same
                // coloring. Order the unused images to keep just one.
                int last = -1;
                bool first = true;
                for (int c = 0; c < g.k; ++c)
                    if (!(used & (1u << c))) {
                        if (p[c] < last) first = false;
                        last = p[c];
                    }
                if (!first) continue;
                Word key = 0;
                for (int v : observed) key |= g.image[v][p[paint[v]]][0];
                require(ways <= UINT64_MAX - seen.models);
                seen.multiplicity[key] += ways;
                seen.models += ways;
            } else {
                Key key{};
                for (int v : observed) {
                    const Key &part = g.image[v][p[paint[v]]];
                    for (int j = 0; j < 4; ++j) key[j] |= part[j];
                }
                seen.distinct.insert(key);
            }
        }
        if (g.full) return;
        seen.models = seen.distinct.size();
        require(seen.models <= 12'000'000);
        if (g.bits < 64 && seen.models == (Word{1} << g.bits)) throw Saturated{};
    }

    // Once few vertices remain, peel unpriced leaves. Edges between
    // disjoint color lists are inert. Leave every variable in the state
    // until the whole residual graph can be summed: peeled vertices are
    // skipped for branching only, not for propagation or counting.
    Mask<W> peel(const State<W, Wide> &s) {
        Mask<W> core = s.open;
        int order[24], parent[24], length = 0;
        bool changed;
        do {
            changed = false;
            Mask<W> pending = core;
            work.charge(5 * core.size());
            for (int u; (u = pending.pop()) >= 0;) {
                if (projected.has(u)) continue;
                Mask<W> partners;
                for (int c = 0; c < g.k; ++c)
                    if (s.avail[c].has(u))
                        for (int j = 0; j < W; ++j) partners.w[j] |= s.avail[c].w[j];
                auto neighbors = core & adj[u] & partners;
                if (neighbors.size() > 1) continue;
                parent[length] = neighbors.pop();
                order[length++] = u;
                core.remove(u);
                changed = true;
            }
        } while (changed && core.any());
        if (core.any()) return core;

        // A forest without price bits. Pass the number of extensions for
        // each possible color to its parent, excluding that same color.
        // Counts here are bounded by 5^24 or 7^22. Prefix totals are checked above.
        Word mass[64 * W][7];
        work.charge(10 * length);
        for (int j = 0; j < length; ++j) {
            int u = order[j];
            for (int c = 0; c < g.k; ++c) mass[u][c] = s.avail[c].has(u);
        }
        Word ways = 1;
        for (int j = 0; j < length; ++j) {
            int u = order[j], v = parent[j];
            Word sum = 0;
            for (int c = 0; c < g.k; ++c) sum += mass[u][c];
            if (v == -1) {
                ways *= sum;
            } else {
                for (int c = 0; c < g.k; ++c) mass[v][c] *= sum - mass[u][c];
            }
        }
        // Count each naming of the prefix once. All extensions, including
        // every naming of colors absent from the prefix, are in ways.
        model(s.used, ways);
        return core;
    }

    bool solve(State<W, Wide> &s, unsigned depth = 0) {
        int v;
        unsigned forced = 0;
        while ((v = s.pending.pop()) >= 0) {
            // Exactly one column contains v.
            int c = s.avail[1].has(v) + 2 * s.avail[2].has(v)
                    + 3 * s.avail[3].has(v) + 4 * s.avail[4].has(v);
            if constexpr (Wide) c += 5 * s.avail[5].has(v) + 6 * s.avail[6].has(v);
            paint[v] = c;
            ++forced;
            if (!s.assign(v, c, adj[v])) {
                ++st.conflicts;
                st.forced += forced;
                work.charge(5 + forced * W);
                return false;
            }
        }
        st.forced += forced;
        work.charge(12 + forced * W);
        if (!s.open.any()) {
            model(s.used);
            // Once all color names are in use, each non-forced decision
            // has at least two children. Many long successful paths in
            // the first few branches predict an expensive enumeration.
            // This heuristic can only abandon the whole attempt.
            if (!g.full && st.decisions <= 2048 && ++pilot <= 128) {
                deep += depth >= 36;
                if (pilot == 128 && deep >= 96) throw DenseImages{};
            }
            return true;
        }

        auto core = s.open;
        if (g.full && core.size() <= (Wide ? 22 : 24)) {
            core = peel(s);
            if (!core.any()) return true;
        }
        // Prefer vertices with two choices, then three.
        ++st.decisions;
        auto two = s.two() & core;
        auto three = core & s.low & s.high;
        if constexpr (Wide)
            for (int i = 0; i < W; ++i) {
                two.w[i] &= ~s.above.w[i];
                three.w[i] &= ~s.above.w[i];
            }
        auto candidates = two;
        if (!candidates.any()) candidates = three;
        if constexpr (Wide) {
            for (int k = 4; k <= 6 && !candidates.any(); ++k)
                for (int i = 0; i < W; ++i) {
                    Word mask = k == 4 ? s.high.w[i] & ~s.low.w[i] :
                                k == 5 ? s.low.w[i] & ~s.high.w[i] : s.above.w[i] & ~s.low.w[i];
                    candidates.w[i] = core.w[i] & mask;
                }
        }
        if (!candidates.any()) candidates = core;
        int best = -1, score = -1;
        while ((v = candidates.pop()) >= 0) {
            auto neighbors = adj[v] & core;
            int value = 0;
            // Each common color costs one choice at a neighbor. Favor
            // intersections which leave a forced color, then a pair.
            for (int c = 0; c < g.k; ++c) {
                if (!s.avail[c].has(v)) continue;
                auto hit = neighbors & s.avail[c];
                value += hit.size() + (alternate ? 3 : 5) * (hit & two).size() + (hit & three).size();
            }
            if (value > score || (alternate && value == score)) {
                score = value;
                best = v;
            }
        }
        // Below the last visible assignment, any one witness suffices.
        bool hidden = !g.full && !(s.open & projected).any();
        bool found = false;
        depth += !hidden && s.used == (1u << g.k) - 1;
        for (int c = 0; c < g.k; ++c) {
            if (!s.avail[c].has(best)) continue;
            // Keep only the first unused color. All pinned colors are in
            // used before the search starts. Other unused columns agree.
            if (!(s.used & (1u << c)) && (~s.used & ((1u << c) - 1))) continue;
            auto child = s;
            paint[best] = c;
            if (child.assign(best, c, adj[best]) && solve(child, depth)) {
                if (hidden) return true;
                found = true;
            }
        }
        return found;
    }

public:
    Search(const Graph &graph, circuit::Budget &budget, Stats &stats, Images &images, bool other)
        : g(graph), work(budget), st(stats), seen(images), alternate(other) {}

    void run() {
        if (g.full) seen.multiplicity.resize(size_t{1} << g.bits);
        State<W, Wide> s;
        for (int v = 0; v < g.n; ++v) {
            for (int u : g.adj[v]) adj[v].add(u);
            s.add(v, g.k);
            for (int c = 0; c < g.k; ++c)
                if (g.image[v][c] != Key{}) {
                    observed.push_back(v);
                    projected.add(v);
                    break;
                }
        }
        for (int v = 0; v < g.n; ++v)
            if (int c = g.pin[v]; c >= 0) {
                s.pending.remove(v);
                if (!s.avail[c].has(v) || !s.assign(v, c, adj[v])) return;
                paint[v] = c;
            }
        std::array<int, 7> p{0, 1, 2, 3, 4, 5, 6};
        do {
            bool ok = true;
            for (int c = 0; c < g.k; ++c)
                if ((s.used & (1u << c)) && p[c] != c) ok = false;
            if (ok) permutations.push_back(p);
        } while (std::next_permutation(p.begin(), p.begin() + g.k));
        try {
            solve(s);
        } catch (const Saturated &) {}
    }
};

// Clear denominators once. Precompute products on short blocks of price
// bits to avoid a long chain of rational products for every projection.
mpq_class price(const Graph &g, const Prices &prices, const Images &images, circuit::Budget &work) {
    mpz_class denominator = 1, sum = 0;
    std::vector<std::vector<mpz_class>> table;
    std::vector<int> shifts;
    for (int start = 0; start < g.bits; start += 8) {
        std::vector<mpz_class> block{1};
        bool weighted = false;
        for (int j = start; j < std::min(start + 8, g.bits); ++j) {
            const auto &w = prices[g.shown[j]];
            weighted |= w[0] != 1 || w[1] != 1;
            mpz_class d = lcm(w[0].get_den(), w[1].get_den());
            denominator *= d;
            mpz_class a = w[0].get_num() * (d / w[0].get_den());
            mpz_class b = w[1].get_num() * (d / w[1].get_den());
            size_t length = block.size();
            block.resize(2 * length);
            for (size_t i = 0; i < length; ++i) {
                block[i + length] = block[i] * b;
                block[i] *= a;
            }
        }
        if (weighted) {
            table.push_back(std::move(block));
            shifts.push_back(start);
        }
    }
    if (table.empty()) return circuit::integer(images.models);
    work.charge((images.distinct.size() + images.multiplicity.size()) * (10 + 20 * table.size()));
    images.visit([&](const Key &key, Word count) {
        mpz_class term = circuit::integer(count);
        for (size_t j = 0; j < table.size(); ++j) {
            int shift = shifts[j];
            term *= table[j][(key[shift / 64] >> (shift % 64)) & 255];
        }
        sum += term;
    });
    mpq_class result(sum, denominator);
    result.canonicalize();
    return result;
}
} // namespace

std::optional<Answer> count(unsigned n, const circuit::Clauses &rows,
                             const circuit::Projection &visible, const Prices &prices,
                             circuit::Budget &work, bool alternate, std::string &detail,
                             std::string *certificate) {
    Stats stats;
    Answer total{1, 1};
    std::optional<Answer> answer;
    bool recognized = false;
    try {
        circuit::Clauses groups;
        const auto blocks = split(n, rows, visible, prices, work, total, certificate ? &groups : nullptr);
        recognized = true;
        for (const auto &g : blocks) {
            Images images;
            if (g.k > 5) Search<2, true>(g, work, stats, images, alternate).run();
            else if (g.n <= 128) Search<2>(g, work, stats, images, alternate).run();
            else if (g.n <= 192) Search<3>(g, work, stats, images, alternate).run();
            else Search<4>(g, work, stats, images, alternate).run();
            total.mass *= price(g, prices, images, work);
            total.models *= circuit::integer(images.models);
            if (!images.models) break;
        }
        answer.emplace(std::move(total));
        if (certificate) *certificate = bit_certificate(groups);
    } catch (const DenseImages &) {
        detail = "many deep successful paths in pilot";
        return {};
    } catch (const Unsupported &) {
    } catch (const circuit::OutOfBudget &) {
    }
    if (recognized) {
        std::ostringstream s;
        s << "decisions " << stats.decisions << " conflicts " << stats.conflicts
          << " forced " << stats.forced;
        if (answer) s << " models " << answer->models;
        detail = s.str();
    }
    return answer;
}
} // namespace GanakInt::finite_domain::color_projection
