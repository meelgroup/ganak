// SPDX-License-Identifier: MIT
#include "integer.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <iterator>
#include <map>
#include <numeric>
#include <set>
#include <tuple>

namespace GanakInt::priced::integer {
namespace {
using Vars = circuit::Clause;
using Prices2 = std::array<Gaussian, 2>;
using Graph = std::vector<std::set<int>>;
constexpr unsigned max_cliques = 6;
using Degrees = std::array<unsigned, max_cliques>;
constexpr unsigned max_volume = 65536;
constexpr uint64_t max_live = 1536ull << 20;

unsigned volume(const Degrees &d) {
    unsigned size = 1;
    for (auto v : d) {
        require(v < max_volume && size <= max_volume / (1 + v));
        size *= 1 + v;
    }
    return size;
}

Degrees plus(Degrees a, const Degrees &b) {
    for (unsigned j = 0; j < max_cliques; ++j)
        a[j] += b[j];
    return a;
}

struct Clique {
    Prices2 price;
    unsigned order;
    std::vector<Gaussian> kernel;
    uint64_t length = 0;
};

struct Instance {
    Graph graph;
    std::vector<Degrees> member;
    std::vector<Clique> cliques;
    std::vector<const Factor *> local;
};

struct Compare {
    bool operator()(const Prices2 &a, const Prices2 &b) const {
        return std::tie(a[0].real, a[0].imag, a[1].real, a[1].imag) <
               std::tie(b[0].real, b[0].imag, b[1].real, b[1].imag);
    }
};

// For an entire connected component of equal-price two-bit supports,
// require every pair to occur exactly once. No edge is inferred or dropped.
Instance recognize(unsigned n, const std::vector<Factor> &input, Budget &budget) {
    require(n <= 512 && input.size() <= 10000);
    std::map<Prices2, std::vector<const Factor *>, Compare> buckets;
    Instance p{Graph(n + 1), std::vector<Degrees>(n + 1), {}, {}};
    std::set<Vars> pairs;
    for (const auto &f : input) {
        budget.charge(1 + f.vars.size());
        require(f.vars.size() <= 4);
        int last = 0;
        for (int v : f.vars) {
            require(v > last && v <= int(n));
            last = v;
        }
        if (f.vars.size() != 2) {
            p.local.push_back(&f);
            continue;
        }
        budget.charge((8 + 2 * words(f.prices[0].length()) + 2 * words(f.prices[1].length())) *
                      (1 + std::bit_width(input.size())));
        require(pairs.insert(f.vars).second);
        buckets[f.prices].push_back(&f);
    }

    for (const auto &[pair, edges] : buckets) {
        if (edges.size() < 6) {
            p.local.insert(p.local.end(), edges.begin(), edges.end());
            continue;
        }
        budget.charge(4 * n + 10 * edges.size());
        std::vector<Vars> adj(n + 1);
        for (const auto *f : edges) {
            adj[f->vars[0]].push_back(f->vars[1]);
            adj[f->vars[1]].push_back(f->vars[0]);
        }
        std::vector<bool> seen(n + 1), taken(n + 1);
        for (int v = 1; v <= int(n); ++v) {
            if (adj[v].empty() || seen[v]) continue;
            Vars component{v};
            seen[v] = true;
            for (size_t j = 0; j < component.size(); ++j)
                for (int x : adj[component[j]])
                    if (!seen[x]) {
                        seen[x] = true;
                        component.push_back(x);
                    }
            const auto k = unsigned(component.size());
            if (k < 4 || !std::all_of(component.begin(), component.end(),
                                     [&](int x) { return adj[x].size() + 1 == k; }))
                continue;
            require(k <= 64 && p.cliques.size() < max_cliques);
            for (int x : component) {
                taken[x] = true;
                p.member[x][p.cliques.size()] = 1;
            }
            p.cliques.push_back({pair, k, {}, 0});
        }
        for (const auto *f : edges)
            if (!taken[f->vars[0]]) p.local.push_back(f);
    }

    require(!p.cliques.empty());
    Degrees half{};
    for (size_t j = 0; j < p.cliques.size(); ++j)
        half[j] = p.cliques[j].order / 2;
    (void)volume(half);
    for (const auto *f : p.local) {
        budget.charge(1 + f->vars.size() * f->vars.size());
        for (int v : f->vars)
            for (int x : f->vars)
                if (x != v) p.graph[v].insert(x);
    }
    return p;
}

struct Cut {
    Vars separator;
    std::array<Vars, 2> sides;
};

// Keep two ordinary bits live. Balance the counts carried by each side,
// then favor the smaller maximum coefficient array. A separator outside
// the cliques makes the two side degrees add to the entire clique size.
Cut split(const Instance &p, Budget &budget) {
    const auto &g = p.graph;
    uint64_t visits = 0;
    for (const auto &adj : g) visits += adj.size();
    Cut best;
    std::array<unsigned, 4> score{};
    for (int a = 1; a < int(g.size()); ++a) {
        if (p.member[a] != Degrees{}) continue;
        for (int b = a + 1; b < int(g.size()); ++b) {
            budget.charge();
            if (p.member[b] != Degrees{}) continue;
            budget.charge((12 + max_cliques) * g.size() + visits);
            std::vector<bool> seen(g.size());
            seen[a] = seen[b] = true;
            std::vector<Vars> parts;
            for (int v = 1; v < int(g.size()); ++v) {
                if (seen[v]) continue;
                auto &q = parts.emplace_back();
                seen[v] = true;
                q.push_back(v);
                for (unsigned i = 0; i < q.size(); ++i)
                    for (int x : g[q[i]])
                        if (!seen[x]) {
                            seen[x] = true;
                            q.push_back(x);
                        }
            }
            if (parts.size() < 2) continue;
            std::stable_sort(parts.begin(), parts.end(),
                             [](const auto &x, const auto &y) { return x.size() > y.size(); });
            Cut c{{a, b}, {}};
            std::array<Degrees, 2> counts{};
            for (const auto &part : parts) {
                unsigned i = c.sides[0].size() < c.sides[1].size() ? 0 : 1;
                for (int x : part) {
                    c.sides[i].push_back(x);
                    counts[i] = plus(counts[i], p.member[x]);
                }
            }
            unsigned imbalance = 0;
            for (size_t i = 0; i < p.cliques.size(); ++i)
                imbalance += unsigned(std::abs(int(counts[0][i]) - int(counts[1][i])));
            if (imbalance > 2 * max_cliques) continue;
            unsigned size = 0;
            try {
                size = std::max(volume(counts[0]), volume(counts[1]));
            } catch (const Unsupported &) {
                continue;
            }
            std::array<unsigned, 4> value{imbalance, size, unsigned(parts.size()),
                                          unsigned(std::max(c.sides[0].size(), c.sides[1].size()))};
            if (best.separator.empty() || value < score) {
                score = value;
                best = std::move(c);
            }
        }
    }
    require(!best.separator.empty());
    return best;
}

Vars order_side(const Graph &graph, const Vars &side, const Vars &sep, Budget &budget) {
    auto g = graph;
    Vars todo = side, result, q = sep;
    std::vector<int> distance(g.size(), -1);
    for (int s : sep) distance[s] = 0;
    for (size_t i = 0; i < q.size(); ++i)
        for (int v : g[q[i]])
            if (distance[v] < 0) {
                distance[v] = distance[q[i]] + 1;
                q.push_back(v);
            }
    while (!todo.empty()) {
        budget.charge(1 + 6 * todo.size());
        auto key = [&](int v) { return std::tuple(g[v].size(), -distance[v], v); };
        auto it = std::min_element(todo.begin(), todo.end(), [&](int x, int y) { return key(x) < key(y); });
        int v = *it;
        result.push_back(v);
        todo.erase(it);
        require(g[v].size() <= 8);
        budget.charge(1 + 4 * g[v].size() * g[v].size());
        for (int x : g[v]) {
            g[x].erase(v);
            for (int y : g[v])
                if (x != y) g[x].insert(y);
        }
    }
    return result;
}

// Each table assigns a polynomial to each assignment of its scope. The
// exponent of axis j counts the eliminated ones in clique j. Dense mixed
// radix indexing makes independent products ordinary convolutions.
struct Table {
    Vars vars;
    Degrees degree{};
    uint64_t length = 0, bytes = 0;
    std::vector<Gaussian> data;
    unsigned size() const { return volume(degree); }
    unsigned rows() const { return 1u << vars.size(); }
    bool contains(int x) const { return std::binary_search(vars.begin(), vars.end(), x); }
    unsigned offset(unsigned mask, const Vars &universe) const {
        unsigned result = 0, next = 0;
        for (size_t j = 0; j < universe.size() && next < vars.size(); ++j)
            if (vars[next] == universe[j])
                result |= ((mask >> j) & 1u) << next++;
        require(next == vars.size());
        return result * size();
    }
};

unsigned index(const Degrees &exponent, const Degrees &shape) {
    unsigned result = 0;
    for (unsigned j = max_cliques; j--;)
        result = result * (shape[j] + 1) + exponent[j];
    return result;
}

std::vector<unsigned> embed(const Table &t, const Degrees &shape) {
    std::vector<unsigned> offsets(t.size());
    for (unsigned i = 0; i < offsets.size(); ++i) {
        Degrees exponent{};
        unsigned k = i;
        for (unsigned j = 0; j < max_cliques; ++j) {
            exponent[j] = k % (1 + t.degree[j]);
            k /= 1 + t.degree[j];
        }
        offsets[i] = index(exponent, shape);
    }
    return offsets;
}

Gaussian difference(const Gaussian &a, const Gaussian &b) {
    return {a.real - b.real, a.imag - b.imag};
}

Gaussian sum(Gaussian a, const Gaussian &b) {
    a.add(b);
    return a;
}

Gaussian half(Gaussian a) {
    require(mpz_even_p(a.real.get_mpz_t()) && mpz_even_p(a.imag.get_mpz_t()));
    a.real >>= 1;
    a.imag >>= 1;
    return a;
}

void add_product(Gaussian &out, Gaussian x, const Gaussian &y) {
    x.multiply(y);
    out.add(x);
}

// Exactly k(m-k) pairs disagree in an m-clique of Hamming weight k.
// Extract the minimum common power before forming the symmetric kernel.
// No division by a price is needed, including a zero price.
Gaussian kernels(Instance &p, Budget &budget) {
    Gaussian scalar{1, 0};
    uint64_t bytes = 0;
    for (auto &c : p.cliques) {
        const unsigned m = c.order, most = m * m / 4;
        const auto length = std::max(c.price[0].length(), c.price[1].length());
        bytes += (m + 1) * (128 + 16 * words((length + 1) * most));
        require(bytes <= 32ull << 20);
        for (unsigned j = most; j < m * (m - 1) / 2; ++j)
            pay_product(scalar, c.price[0], budget);
        for (unsigned k = 0; k <= m; ++k) {
            auto &z = c.kernel.emplace_back(Gaussian{1, 0});
            for (unsigned i = 0; i < most; ++i)
                pay_product(z, c.price[i < k * (m - k)], budget);
            c.length = std::max(c.length, z.length());
        }
    }
    return scalar;
}

class Pass {
    const Instance &p;
    const Cut &cut;
    Budget &budget;
    const bool dry;
    uint64_t live = 0, peak = 0;

    // Prepay the entire pass using only dimensions and magnitude bounds.
    // Called with at most 2^9 rows and 2^16 entries per polynomial.
    void charge(uint64_t iterations, uint64_t cost) {
        if (!dry || !iterations) return;
        require(cost <= budget.remaining() / iterations);
        budget.charge(cost * iterations);
    }

    Table make(Vars vars, const Degrees &degree, uint64_t length) {
        require(vars.size() <= 9 && length <= (1u << 26));
        Table t{std::move(vars), degree, length, 0, {}};
        uint64_t entries = uint64_t(t.size()) * t.rows();
        t.bytes = entries * (128 + 16 * words(length));
        live += t.bytes;
        peak = std::max(live, peak);
        require(live <= max_live);
        charge(entries, 2);
        if (!dry) t.data.resize(entries);
        return t;
    }

    Table seed(const Factor &f) {
        auto t = make(f.vars, {}, std::max(f.prices[0].length(), f.prices[1].length()));
        charge(t.rows(), 2 + 2 * words(t.length));
        if (!dry)
            for (unsigned i = 0; i < t.rows(); ++i)
                t.data[i] = f.prices[std::popcount(i) & 1];
        return t;
    }

    Table join(Table a, Table b) {
        Vars both;
        std::set_union(a.vars.begin(), a.vars.end(), b.vars.begin(), b.vars.end(), std::back_inserter(both));
        const auto length = a.length + b.length + 1 + std::bit_width(std::min(a.size(), b.size()) - 1);
        auto out = make(std::move(both), plus(a.degree, b.degree), length);
        const uint64_t cells = uint64_t(out.rows()) * a.size() * b.size();
        charge(cells, 12 + 4 * words(a.length) * words(b.length) + 2 * words(length));
        live -= a.bytes + b.bytes;
        if (dry) return out;
        auto ai = embed(a, out.degree), bi = embed(b, out.degree);
        for (unsigned r = 0; r < out.rows(); ++r) {
            auto x = a.offset(r, out.vars), y = b.offset(r, out.vars);
            auto z = r * out.size();
            for (unsigned i = 0; i < ai.size(); ++i)
                for (unsigned j = 0; j < bi.size(); ++j)
                    add_product(out.data[z + ai[i] + bi[j]], a.data[x + i], b.data[y + j]);
        }
        return out;
    }

    Table forget(Table a, int v) {
        auto scope = a.vars;
        auto pos = unsigned(std::lower_bound(scope.begin(), scope.end(), v) - scope.begin());
        require(pos < scope.size() && scope[pos] == v);
        scope.erase(scope.begin() + pos);
        auto out = make(std::move(scope), plus(a.degree, p.member[v]), a.length + 1);
        charge(uint64_t(a.size()) * a.rows(), 8 + 2 * words(out.length));
        live -= a.bytes;
        if (dry) return out;
        auto offset = embed(a, out.degree);
        auto shift = index(p.member[v], out.degree);
        for (unsigned r = 0; r < a.rows(); ++r) {
            const unsigned low = r & ((1u << pos) - 1);
            const unsigned row = low | ((r >> (pos + 1)) << pos);
            const unsigned base = row * out.size() + (((r >> pos) & 1u) ? shift : 0);
            for (unsigned i = 0; i < offset.size(); ++i)
                out.data[base + offset[i]].add(a.data[r * a.size() + i]);
        }
        return out;
    }

    Table combine(std::vector<Table> ins) {
        require(!ins.empty());
        auto key = [](const Table &t) { return std::pair(t.size(), t.length); };
        std::stable_sort(ins.begin(), ins.end(), [&](const auto &a, const auto &b) { return key(a) < key(b); });
        auto t = std::move(ins[0]);
        for (size_t i = 1; i < ins.size(); ++i)
            t = join(std::move(t), std::move(ins[i]));
        return t;
    }

    Table eliminate(const Vars &order) {
        std::vector<bool> inside(p.graph.size());
        for (int x : order) inside[x] = true;
        std::vector<Table> tables;
        for (const auto *f : p.local)
            if (std::any_of(f->vars.begin(), f->vars.end(), [&](int x) { return inside[x]; }))
                tables.push_back(seed(*f));
        for (int x : order) {
            charge(tables.size(), 8);
            std::vector<Table> here, later;
            for (auto &t : tables)
                (t.contains(x) ? here : later).push_back(std::move(t));
            if (here.empty())
                here.push_back(seed({{x}, {Gaussian{1, 0}, Gaussian{1, 0}}}));
            later.push_back(forget(combine(std::move(here)), x));
            tables = std::move(later);
        }
        return combine(std::move(tables));
    }

    // Apply K[a+b] to each coefficient line of one axis. Complementing
    // both indices leaves K unchanged. For a pair of reversed inputs x,y
    // and weights u,v, the two outputs xu+yv and xv+yu follow from
    // (x+y)(u+v) and (x-y)(u-v). An unpaired midpoint contributes twice
    // to the sum and zero to the difference.
    Table transform(Table t, unsigned axis, unsigned other) {
        const auto &c = p.cliques[axis];
        require(t.degree[axis] + other == c.order);
        auto degree = t.degree;
        degree[axis] = other;
        const auto m = t.degree[axis] + 1, n = other + 1;
        const auto length = t.length + c.length + 1 + std::bit_width(m - 1);
        auto out = make(t.vars, degree, length);
        const auto width = uint64_t(t.size()) * t.rows() / m;
        const auto products = width * ((n + 1) / 2) * ((m + 1) / 2) * 2;
        charge(products, 16 + 4 * words(t.length + 1) * words(c.length + 1) + 8 * words(length + 2));
        live -= t.bytes;
        if (dry) return out;
        unsigned stride = 1;
        for (unsigned j = 0; j < axis; ++j) stride *= degree[j] + 1;
        for (unsigned i = 0; i < width; ++i) {
            unsigned base = (i / stride) * stride, offset = i % stride;
            auto in = [&](unsigned a) -> const Gaussian & { return t.data[base * m + offset + a * stride]; };
            auto result = [&](unsigned b) -> Gaussian & { return out.data[base * n + offset + b * stride]; };
            for (unsigned b = 0; b < (n + 1) / 2; ++b) {
                Gaussian even{}, odd{};
                for (unsigned a = 0; a < m / 2; ++a) {
                    const unsigned rev = m - 1 - a;
                    const auto &u = c.kernel[a + b], &v = c.kernel[rev + b];
                    add_product(even, sum(in(a), in(rev)), sum(u, v));
                    add_product(odd, difference(in(a), in(rev)), difference(u, v));
                }
                if (m % 2)
                    add_product(even, sum(in(m / 2), in(m / 2)), c.kernel[m / 2 + b]);
                result(b) = half(sum(even, odd));
                if (b != n - 1 - b) result(n - 1 - b) = half(difference(even, odd));
            }
        }
        return out;
    }

  public:
    Pass(const Instance &problem, const Cut &split, Budget &work, bool estimate)
        : p(problem), cut(split), budget(work), dry(estimate) {}

    uint64_t peak_bytes() const { return peak; }

    Gaussian run(const Gaussian &scalar) {
        auto left = eliminate(cut.sides[0]), right = eliminate(cut.sides[1]);
        std::vector<unsigned> axes(p.cliques.size());
        std::iota(axes.begin(), axes.end(), 0u);
        // Shrink before expanding to limit the intermediate volume.
        auto change = [&](unsigned j) { return int(right.degree[j]) - int(left.degree[j]); };
        std::stable_sort(axes.begin(), axes.end(), [&](auto i, auto j) { return change(i) < change(j); });
        for (auto j : axes) left = transform(std::move(left), j, right.degree[j]);
        require(left.degree == right.degree);
        const auto size = right.size();
        uint64_t length = left.length + right.length + 1 + std::bit_width(size - 1);
        charge(4ull * size, 4 * words(left.length) * words(right.length) + 2 * words(length) + 4);
        std::vector<Table> remaining;
        for (const auto *f : p.local) {
            if (!std::includes(cut.separator.begin(), cut.separator.end(), f->vars.begin(), f->vars.end()))
                continue;
            remaining.push_back(seed(*f));
            const auto bits = remaining.back().length;
            charge(4, 1 + 4 * words(bits) * words(length));
            length += bits + 1;
        }
        charge(1, 1 + 4 * words(length + 2) * words(scalar.length()));
        if (dry) return {};
        Gaussian total{};
        for (unsigned r = 0; r < 4; ++r) {
            auto a = left.offset(r, cut.separator), b = right.offset(r, cut.separator);
            Gaussian term{};
            for (unsigned i = 0; i < size; ++i)
                add_product(term, left.data[a + i], right.data[b + i]);
            for (const auto &t : remaining)
                term.multiply(t.data[t.offset(r, cut.separator)]);
            total.add(term);
        }
        total.multiply(scalar);
        return total;
    }
};
} // namespace

Gaussian sum_cliques(unsigned n, const std::vector<Factor> &factors, Budget &structure,
                     Budget &arithmetic, std::string &detail) {
    auto p = recognize(n, factors, structure);
    detail += " cliques=" + std::to_string(p.cliques.size());
    auto cut = split(p, structure);
    for (auto &side : cut.sides)
        side = order_side(p.graph, side, cut.separator, structure);
    // Every local factor belongs to exactly one side, or solely to
    // the separator. Keep this explicit even if the split policy changes.
    std::vector<unsigned> side(n + 1);
    for (unsigned i = 0; i < 2; ++i)
        for (int v : cut.sides[i]) side[v] = 1u << i;
    for (const auto *f : p.local) {
        structure.charge(1 + f->vars.size());
        unsigned mask = 0;
        for (int x : f->vars) mask |= side[x];
        require(mask != 3);
    }
    const auto scalar = kernels(p, arithmetic);
    Pass plan(p, cut, arithmetic, true);
    plan.run(scalar);
    detail += " clique peak bytes=" + std::to_string(plan.peak_bytes());
    return Pass(p, cut, arithmetic, false).run(scalar);
}

} // namespace GanakInt::priced::integer
