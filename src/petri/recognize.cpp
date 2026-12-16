#include "recognize.hpp"
#include "../structural/disjoint_sets.hpp"

#include <algorithm>
#include <array>
#include <bitset>
#include <cstdlib>
#include <new>
#include <numeric>
#include <utility>
#include <vector>

namespace Petri {
namespace {
using namespace GanakInt::setcover;
using Matrix = std::vector<std::vector<int>>;
constexpr int max_rows = 512;
constexpr int max_labels = 64;
constexpr int max_vars = max_rows * max_labels;

int var(int lit) { return std::abs(lit) - 1; } // checked at entry

// In a valid orientation each clause consists either of positive row
// literals or of two negative conflict literals. Link their signs, including
// the opposite signs, without assuming the input variables' polarity.
class Signs {
    Structural::DisjointSets classes;
public:
    explicit Signs(int nv) : classes(2*nv+2) {}
    int find(int x) { return classes.root(x); }
    void equal(int a,int b) {
        classes.join(a,b);
        classes.join(a^1,b^1);
    }
};

std::vector<int> polarities(int nv, const Matrix& clauses,
                            std::vector<std::pair<int,int>>& isolated, Deadline end) {
    Signs signs(nv);
    size_t steps=0;
    std::vector<std::array<unsigned,2>> use(nv);
    auto slot = [](int x) { return 2*std::abs(x) + int(x < 0); };
    // 0 and 1 designate positive (row) and negative (conflict).
    for (const auto& c : clauses) {
        if (!(++steps&2047)) check_time(end);
        int first = slot(c.front());
        if (c.size() != 2) signs.equal(first, 0);
        for (int x : c) {
            signs.equal(first, slot(x));
            // A variable may appear in at most one row clause.
            if (++use[var(x)][x<0] == 2) signs.equal(slot(x), 1);
        }
    }
    check(signs.find(0) != signs.find(1));
    // Components without a forced orientation are alternating paths, cycles,
    // or isolated variables. Prefer conflict endpoints on binary paths.
    for (int i = 0; i < nv; ++i) {
        if (use[i][0] + use[i][1] != 1) continue;
        int s = 2*(i+1) + int(use[i][1] != 0);
        if (signs.find(s) != signs.find(0) && signs.find(s) != signs.find(1))
            signs.equal(s, 1);
    }
    std::vector<int> flip(nv);
    for (int i = 0; i < nv; ++i) {
        int s = 2*(i+1);
        check(signs.find(s) != signs.find(s+1));
        if (signs.find(s) != signs.find(0) && signs.find(s) != signs.find(1))
            signs.equal(s, 0);
        flip[i] = signs.find(s) == signs.find(1);
    }
    // A binary clause whose two variables occur nowhere else can encode
    // either a row on an isolated place or an unpinned conflict copy.
    // The path rule above made these negative. Keep track of alternatives.
    auto single = [&](int v) { return use[v][0]+use[v][1] == 1; };
    for (const auto& c : clauses) if (c.size() == 2) {
        if (!(++steps&2047)) check_time(end);
        int x = var(c[0]), y = var(c[1]);
        if (single(x) && single(y)) isolated.emplace_back(x,y);
    }
    return flip;
}

struct Layers {
    const Deadline end;
    int n = 0, q = 0;
    Matrix adj;
    std::vector<int> owner; // row OR index, or -1 outside that row's eligibility
    Layers(const Matrix& clauses, const std::vector<int>& flip, Deadline stop)
        : end(stop), adj(flip.size()), owner(flip.size(), -1) {
        size_t steps=0;
        auto neg = [&](int x) { return (x < 0) != bool(flip[var(x)]); };
        for (const auto& c : clauses) {
            if (!(++steps&2047)) check_time(end);
            if (neg(c.front())) {
                check(c.size() == 2 && neg(c[1]));
                int a = var(c[0]), b = var(c[1]);
                check(a != b);
                adj[a].push_back(b);
                adj[b].push_back(a);
            } else {
                check(n < max_rows);
                for (int x : c) {
                    check(!neg(x) && owner[var(x)] < 0);
                    owner[var(x)] = n;
                }
                ++n;
            }
        }
        check(n && flip.size() % n == 0);
        q = int(flip.size()) / n;
        check(q <= max_labels);
        for (auto& neighbors : adj) {
            if (!(++steps&255)) check_time(end);
            std::sort(neighbors.begin(), neighbors.end());
            // Repeated binary clauses impose the same constraint.
            neighbors.erase(std::unique(neighbors.begin(), neighbors.end()), neighbors.end());
            check(int(neighbors.size()) < n);
        }
    }

    // Sole acceptance path. Reconstruct the model from the original clauses
    // under the proposed slot-to-variable bijection, not from heuristic labels.
    Encoding verify(const std::vector<int>& slots, const std::vector<int>& flip,
                    const char* layout) const {
        int nv = n*q;
        check(int(slots.size()) == nv);
        Problem p{n,q,Matrix(n),std::vector<Mask>(n)};
        std::vector<int> inverse(nv, -1), literals(nv), row_owner(n, -1);
        for (int k = 0; k < nv; ++k) {
            int v = slots[k];
            check(0 <= v && v < nv && inverse[v] == -1);
            inverse[v] = k;
            literals[k] = flip[v] ? -(v+1) : v+1;
            if (owner[v] >= 0) {
                int& r = row_owner[k/q];
                if (r < 0) r = owner[v];
                check(r == owner[v]);
                p.eligible[k/q] |= bit(k%q);
            }
        }
        // Every OR is nonempty, and exactly n ORs must occupy n distinct rows.
        std::sort(row_owner.begin(), row_owner.end());
        for (int r = 0; r < n; ++r) check(row_owner[r] == r);

        std::vector<Mask> edges(n*n);
        size_t arcs=0;
        for (int x = 0; x < nv; ++x) for (int y : adj[x]) if (x < y) {
            if (!(++arcs&4095)) check_time(end);
            int a = inverse[x], b = inverse[y];
            if (a > b) std::swap(a, b);
            check(a/q != b/q && a%q == b%q);
            edges[(a/q)*n + b/q] |= bit(a%q);
        }
        for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j) {
            if (!edges[i*n+j]) continue;
            check(edges[i*n+j] == mask(q));
            p.adj[i].push_back(j);
            p.adj[j].push_back(i);
        }
        check_time(end);
        return {std::move(p), std::move(literals), layout};
    }

    struct Component {
        std::vector<int> nodes;
        int pins = 0;
    };
    std::vector<Component> components() const {
        std::vector<Component> out;
        std::vector<bool> visited(n*q);
        for (int v = 0; v < n*q; ++v) if (!visited[v]) {
            if (!(out.size()&255)) check_time(end);
            Component c{{v}};
            visited[v] = true;
            for (size_t i = 0; i < c.nodes.size(); ++i) {
                int x = c.nodes[i];
                c.pins += owner[x] >= 0;
                for (int y : adj[x]) if (!visited[y]) {
                    visited[y] = true;
                    c.nodes.push_back(y);
                    check(int(c.nodes.size()) <= n);
                }
            }
            out.push_back(std::move(c));
        }
        // Pinned copies first, then copies with no owners. Descending pin
        // counts align nested eligibility masks across disconnected blocks.
        std::stable_sort(out.begin(), out.end(), [](const auto& a, const auto& b) {
            return a.pins > b.pins;
        });
        return out;
    }

    // Every conflict component is one connected copy in an unknown block
    // of rows. An OR names a vertex in all copies in which it participates.
    // Components sharing any name must be in the same block, transitively.
    // The converse need not hold, even when every copy has at least one pin.
    struct Group {
        std::vector<const Component*> copies;
        int rows = 0;
    };
    using Set = std::bitset<max_rows>;
    struct Block {
        std::vector<const Component*> copies;
        int rows = 0, filled = 0;
        std::vector<int> names;
        std::vector<Set> edges;
        const Component& ref() const { return *copies.front(); }
        int size() const { return int(ref().nodes.size()); }
    };

    // Isomorphism invariants prune candidates only. Even a hash collision
    // cannot validate a missing edge or an inconsistent owner assignment.
    std::vector<uint64_t> colors() const {
        std::vector<uint64_t> color(n*q), next(n*q);
        for (int v = 0; v < n*q; ++v) color[v] = adj[v].size();
        for (int round = 0; round < 2; ++round) {
            for (int v = 0; v < n*q; ++v) {
                if (!(v&255)) check_time(end);
                uint64_t sum = color[v] + 1;
                for (int u : adj[v]) {
                    uint64_t x = color[u] * 0x9e3779b97f4a7c15ULL;
                    sum += (x ^ (x >> 31)) * 0xbf58476d1ce4e5b9ULL;
                }
                next[v] = sum;
            }
            color.swap(next);
        }
        return color;
    }

    std::vector<int> infer(Budget& work) const {
        const auto parts = components();
        check(parts.size() % q == 0);
        const auto color = colors();
        std::vector<int> parent(n), sample(n, -1), last(n, -1);
        std::iota(parent.begin(), parent.end(), 0);
        auto root = [&](int v) {
            while (parent[v] != v) v = parent[v] = parent[parent[v]];
            return v;
        };
        // For each pair of names that ever appear together, record whether
        // those vertices conflict. A single template must respect all pairs.
        std::vector<Set> seen(n), conflict(n);
        for (const auto& c : parts) {
            check_time(end);
            int first = -1;
            Set here;
            for (int v : c.nodes) if (owner[v] >= 0) {
                int a = owner[v];
                check(!here[a]);
                here.set(a);
                if (first < 0) first = a;
                else parent[root(a)] = root(first);
                if (sample[a] >= 0) check(color[v] == color[sample[a]]);
                sample[a] = v;
            }
            for (int v : c.nodes) if (owner[v] >= 0) {
                int a = owner[v];
                Set neighbors;
                for (int u : adj[v]) if (owner[u] >= 0) neighbors.set(owner[u]);
                check(((neighbors ^ conflict[a]) & here & seen[a]).none());
                seen[a] |= here;
                conflict[a] |= neighbors;
            }
        }
        std::vector<Group> groups;
        for (int a = 0; a < n; ++a) {
            int& id = last[root(a)];
            if (id < 0) {
                id = int(groups.size());
                groups.emplace_back();
            }
            ++groups[id].rows;
        }
        for (const auto& c : parts) if (c.pins) {
            int v = *std::find_if(c.nodes.begin(), c.nodes.end(), [&](int x){return owner[x] >= 0;});
            auto& g = groups[last[root(owner[v])]];
            if (!g.copies.empty()) check(g.copies.front()->nodes.size() == c.nodes.size());
            check(g.rows <= int(c.nodes.size()) && int(g.copies.size()) < q);
            g.copies.push_back(&c);
        }
        std::stable_sort(groups.begin(), groups.end(), [](const Group& a, const Group& b) {
            if (a.rows != b.rows) return a.rows > b.rows;
            return a.copies.size() > b.copies.size();
        });

        std::vector<int> slots(n*q, -1), pos(n, -1), image(n*q, -1);
        // Given fixed names, anonymous positions have no cross-copy
        // obligations. Any isomorphism extending the names is sufficient.
        auto extend = [&](const Component& c, const Block& b, int column) {
            const int m = b.size();
            work.pay(m);
            if (int(c.nodes.size()) != m) return false;
            Set used;
            std::vector<int> open;
            for (int v : c.nodes) {
                int a = owner[v];
                if (a < 0) open.push_back(v);
                else used.set(pos[a]);
                image[v] = a < 0 ? -1 : pos[a];
            }
            // Seed domains by the known pins. Pick the tightest remaining
            // domain and propagate both edges and nonedges to later choices.
            std::vector<Set> domain(open.size());
            for (size_t i = 0; i < open.size(); ++i) {
                int v = open[i];
                work.pay(m + adj[v].size());
                Set required;
                for (int u : adj[v]) if (image[u] >= 0) required.set(image[u]);
                for (int r = 0; r < m; ++r) {
                    if (used[r] || color[v] != color[b.ref().nodes[r]]) continue;
                    if ((b.edges[r] & used) == required) domain[i].set(r);
                }
            }
            auto assign = [&](auto&& self, const std::vector<Set>& options) -> bool {
                size_t best = open.size(), width = m+1;
                for (size_t i = 0; i < open.size(); ++i) if (image[open[i]] < 0) {
                    size_t k = options[i].count();
                    if (!k) return false;
                    if (k < width) { best = i; width = k; }
                }
                if (best == open.size()) return true;
                int v = open[best];
                const auto& nb = adj[v];
                work.pay(m);
                for (int r = 0; r < m; ++r) if (options[best][r]) {
                    image[v] = r;
                    work.pay(1+open.size());
                    auto next = options;
                    for (size_t i = 0; i < open.size(); ++i) if (image[open[i]] < 0) {
                        bool edge = std::binary_search(nb.begin(), nb.end(), open[i]);
                        next[i] &= edge ? b.edges[r] : ~b.edges[r];
                        next[i].reset(r);
                    }
                    if (self(self, next)) return true;
                    image[v] = -1;
                }
                return false;
            };
            if (!assign(assign, domain)) return false;
            for (int v : c.nodes) slots[b.names[image[v]]*q + column] = v;
            return true;
        };

        // Choose positions for *names* jointly before extending the copies.
        // This permits backtracking across overlapping partial observations,
        // without enumerating every permutation of anonymous vertices.
        auto align = [&](Block& b) {
            const int m = b.size();
            const auto& ref = b.ref();
            std::vector<int> order;
            Set added;
            for (auto c : b.copies) for (int v : c->nodes) if (owner[v] >= 0) {
                int a = owner[v];
                if (!added[a]) order.push_back(a);
                added.set(a);
            }
            work.pay(m*m + m*b.copies.size());
            b.edges.assign(m, Set{});
            b.names.assign(m, -1);
            for (int i = 0; i < m; ++i) image[ref.nodes[i]] = i;
            for (int i = 0; i < m; ++i) {
                int v = ref.nodes[i];
                for (int u : adj[v]) b.edges[i].set(image[u]);
                if (owner[v] >= 0) {
                    b.names[i] = owner[v];
                    pos[owner[v]] = i;
                }
            }
            auto place = [&](auto&& self, int i) -> bool {
                if (i == m) {
                    for (int j = 0; j < int(b.copies.size()); ++j)
                        if (!extend(*b.copies[j], b, j)) return false;
                    b.filled = int(b.copies.size());
                    return true;
                }
                int a = order[i];
                work.pay(m);
                Set known, required;
                for (int j = 0; j < i; ++j) {
                    int d = order[j];
                    if (seen[a][d]) known.set(pos[d]);
                    if (conflict[a][d]) required.set(pos[d]);
                }
                for (int r = 0; r < m; ++r) {
                    if (b.names[r] >= 0 || color[sample[a]] != color[ref.nodes[r]]) continue;
                    if ((b.edges[r] & known) != required) continue;
                    b.names[r] = a;
                    pos[a] = r;
                    if (self(self, i+1)) return true;
                    b.names[r] = -1;
                }
                return false;
            };
            return place(place, ref.pins);
        };

        std::vector<Block> blocks;
        blocks.reserve(n);
        // A group cannot be split. Blocks use exactly m names and q copies,
        // including possible copies without a single named vertex. Try all
        // compatible packings within the work bound. Unpinned components are
        // interchangeable exactly when they are isomorphic.
        auto pack = [&](auto&& self, size_t i, int room) -> bool {
            if (i == groups.size()) {
                for (auto& b : blocks) b.filled = int(b.copies.size());
                for (const auto& c : parts) if (!c.pins) {
                    bool found = false;
                    for (auto& b : blocks) {
                        work.pay();
                        if (b.filled == q || !extend(c, b, b.filled)) continue;
                        ++b.filled;
                        found = true;
                        break;
                    }
                    if (!found) return false;
                }
                return true;
            }
            const auto& g = groups[i];
            int m = int(g.copies.front()->nodes.size());
            size_t count = blocks.size();
            for (size_t j = 0; j <= count; ++j) {
                work.pay();
                bool fresh = j == count;
                if (fresh) {
                    if (room < m) break;
                    blocks.emplace_back();
                }
                auto& b = blocks[j];
                if (!fresh && (b.size() != m || b.rows+g.rows > m ||
                        b.copies.size()+g.copies.size() > size_t(q))) continue;
                b.copies.insert(b.copies.end(), g.copies.begin(), g.copies.end());
                b.rows += g.rows;
                if ((b.rows < m || align(b)) && self(self, i+1, room - (fresh ? m : 0)))
                    return true;
                b.rows -= g.rows;
                b.copies.resize(b.copies.size()-g.copies.size());
                if (fresh) blocks.pop_back();
            }
            return false;
        };
        check(pack(pack, 0, n));
        return slots;
    }
};

} // namespace

std::optional<Encoding> recognize(uint32_t nv, const Matrix& clauses, Deadline end) {
    if (!nv || nv > max_vars || clauses.empty() || clauses.size() > 1000000) return {};
    try {
        check_time(end);
        size_t count=0,steps=0;
        for (const auto& c : clauses) {
            if (!(++steps&2047)) check_time(end);
            if (c.empty() || c.size() > max_labels || (count += c.size()) > 2100000) return {};
            for (int x : c) if (!x || x < -int(nv) || x > int(nv)) return {};
        }
        Budget work{.left=20000000,.end=end};
        auto attempt = [&](const std::vector<int>& flip) -> std::optional<Encoding> {
            try {
                Layers layers(clauses,flip,end);
                return layers.verify(layers.infer(work),flip,"aligned");
            } catch (const Decline&) { return {}; }
        };
        std::vector<std::pair<int,int>> isolated;
        auto flip = polarities(int(nv), clauses, isolated,end);
        int n = 0;
        for (const auto& c:clauses) {
            if (!(++steps&2047)) check_time(end);
            n+=(c.front()<0)==bool(flip[var(c.front())]);
        }
        // Isolated binary clauses are interchangeable up to a change of
        // variable names, with their weights transported by the bijection.
        // Try only the numbers of positive pairs giving integral dimensions.
        int next = 0;
        for (int q = max_labels; q > 0; --q) {
            if (nv % q) continue;
            int rows = int(nv)/q;
            if (rows < n || rows > n+int(isolated.size()) || rows > max_rows) continue;
            while (n+next < rows) {
                auto [x,y] = isolated[next++];
                flip[x] ^= 1;
                flip[y] ^= 1;
            }
            check_time(end);
            work.pay(count);
            if (auto e = attempt(flip)) return e;
        }
    } catch (const Decline&) { return {}; }
    catch (const std::bad_alloc&) { return {}; }

    return {};
}

} // namespace Petri
