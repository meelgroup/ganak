#include "recognize.hpp"

#include <algorithm>
#include <array>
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
    std::vector<int> parent, size;
public:
    explicit Signs(int nv) : parent(2*nv+2), size(parent.size(), 1) {
        std::iota(parent.begin(), parent.end(), 0);
    }
    int find(int x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    }
    void equal(int a, int b) {
        for (int s : {0, 1}) {
            int x = find(a ^ s), y = find(b ^ s);
            if (x == y) continue;
            if (size[x] < size[y]) std::swap(x, y);
            parent[y] = x;
            size[x] += size[y];
        }
    }
};

std::vector<int> polarities(int nv, const Matrix& clauses,
                            std::vector<std::pair<int,int>>& isolated) {
    Signs signs(nv);
    std::vector<std::array<unsigned,2>> use(nv);
    auto slot = [](int x) { return 2*std::abs(x) + int(x < 0); };
    // 0 and 1 designate positive (row) and negative (conflict).
    for (const auto& c : clauses) {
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
        int x = var(c[0]), y = var(c[1]);
        if (single(x) && single(y)) isolated.emplace_back(x,y);
    }
    return flip;
}

struct Layers {
    int n = 0, q = 0;
    Matrix adj;
    std::vector<int> owner; // row OR index, or -1 outside that row's eligibility
    explicit Layers(const Matrix& clauses, const std::vector<int>& flip)
        : adj(flip.size()), owner(flip.size(), -1) {
        auto neg = [&](int x) { return (x < 0) != bool(flip[var(x)]); };
        for (const auto& c : clauses) {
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
        for (int x = 0; x < nv; ++x) for (int y : adj[x]) if (x < y) {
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

    // Match one connected component to the corresponding reference
    // copy. Owners name vertices even after arbitrary variable renumbering.
    // Unpinned vertices can use any compatible isomorphism: literal weights
    // will travel with their original variables, not with guessed positions.
    bool align(const Component& c, const Component& ref, int col,
               std::vector<int>& slots, Budget& work,
               std::vector<int>* learned = nullptr) const {
        if (c.nodes.size() != ref.nodes.size()) return false;
        int m = int(c.nodes.size());
        work.pay(m*m + 1);
        std::vector<int> mapped(m, -1), assigned;
        std::vector<bool> used(m);
        std::vector<unsigned char> original(m*m), target(m*m);
        auto edge = [&](int x, int y) {
            return std::binary_search(adj[x].begin(), adj[x].end(), y);
        };
        for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) {
            original[i*m+j] = edge(c.nodes[i], c.nodes[j]);
            target[i*m+j] = edge(ref.nodes[i], ref.nodes[j]);
        }
        auto name = [&](int r) { return learned ? (*learned)[r] : owner[ref.nodes[r]]; };
        auto valid = [&](int i, int r) {
            int id = owner[c.nodes[i]];
            if (id >= 0 && name(r) >= 0 && name(r) != id) return false;
            if (adj[c.nodes[i]].size() != adj[ref.nodes[r]].size()) return false;
            for (int j : assigned) {
                work.pay();
                if (original[i*m+j] != target[r*m+mapped[j]]) return false;
            }
            return true;
        };
        for (int i = 0; i < m; ++i) {
            int id = owner[c.nodes[i]];
            if (id < 0) continue;
            int r = 0;
            while (r < m && name(r) != id) ++r;
            if (r == m && learned) continue; // bind a new owner during search
            if (r == m || used[r] || !valid(i,r)) return false;
            mapped[i] = r;
            used[r] = true;
            assigned.push_back(i);
        }
        auto finish = [&](auto&& self) -> bool {
            if (int(assigned.size()) == m) return true;
            int best = -1;
            std::vector<int> candidates;
            for (int i = 0; i < m; ++i) if (mapped[i] < 0) {
                work.pay(m);
                std::vector<int> choices;
                for (int r = 0; r < m; ++r) if (!used[r] && valid(i,r)) choices.push_back(r);
                if (choices.empty()) return false;
                if (best < 0 || choices.size() < candidates.size()) {
                    candidates.swap(choices);
                    best = i;
                    if (candidates.size() == 1) break;
                }
            }
            assigned.push_back(best);
            for (int r : candidates) {
                mapped[best] = r;
                used[r] = true;
                if (self(self)) return true;
                used[r] = false;
                mapped[best] = -1;
            }
            assigned.pop_back();
            return false;
        };
        if (!finish(finish)) return false;
        for (int i = 0; i < m; ++i) {
            int r = learned ? mapped[i] : name(mapped[i]);
            if (learned && owner[c.nodes[i]] >= 0) (*learned)[r] = owner[c.nodes[i]];
            slots[r*q + col] = c.nodes[i];
        }
        return true;
    }

    std::vector<int> infer(Budget& work) const {
        auto parts = components();
        std::vector<int> slots(n*q, -1);
        // A connected graph has q copies of size n. When no label covers
        // all rows, use positions in the most observed copy as row numbers.
        // Successive copies may pin previously anonymous vertices. Commit
        // one isomorphism per copy; if a later copy disagrees, decline.
        if (int(parts.size()) == q && parts.front().pins < n) {
            const auto& ref = parts.front();
            check(int(ref.nodes.size()) == n);
            std::vector<int> learned(n);
            for (int r = 0; r < n; ++r) {
                slots[r*q] = ref.nodes[r];
                learned[r] = owner[ref.nodes[r]];
            }
            for (int j = 1; j < q; ++j)
                check(align(parts[j], ref, j, slots, work, &learned));
            return slots;
        }
        struct Block { const Component* ref; int next = 0; };
        std::vector<Block> blocks;
        std::vector<int> which(n, -1);
        // In the usual prefix case label 1 is eligible for every row. Each
        // connected block then has an entirely pinned reference copy.
        for (auto& c : parts) if (int(c.nodes.size()) == c.pins) {
            int id = owner[c.nodes.front()];
            if (which[id] >= 0) continue;
            for (int v : c.nodes) {
                check(which[owner[v]] == -1);
                which[owner[v]] = int(blocks.size());
            }
            blocks.push_back({&c});
        }
        for (int x : which) check(x >= 0);
        check(parts.size() == blocks.size()*q);
        for (auto& c : parts) {
            int fixed = -1;
            for (int v : c.nodes) if (owner[v] >= 0) {
                int id = which[owner[v]];
                check(fixed < 0 || fixed == id);
                fixed = id;
            }
            // Disconnected blocks can permute their columns independently.
            // If no row is pinned in this copy, any matching block with a
            // free column suffices; all pinned copies are already committed.
            bool found = false;
            for (int k = 0; k < int(blocks.size()); ++k) {
                work.pay();
                if (fixed >= 0 && k != fixed) continue;
                auto& b = blocks[k];
                if (b.next == q || !align(c, *b.ref, b.next, slots, work)) continue;
                ++b.next;
                found = true;
                break;
            }
            check(found);
        }
        return slots;
    }
};

} // namespace

std::optional<Encoding> recognize(uint32_t nv, const Matrix& clauses) {
    if (!nv || nv > max_vars || clauses.empty() || clauses.size() > 1000000) return {};
    try {
        size_t count = 0;
        for (const auto& c : clauses) {
            if (c.empty() || c.size() > max_labels || (count += c.size()) > 2100000) return {};
            for (int x : c) if (!x || x < -int(nv) || x > int(nv)) return {};
        }
        Budget work;
        work.left = 20000000;
        auto attempt = [&](const std::vector<int>& flip) -> std::optional<Encoding> {
            try {
                Layers layers(clauses, flip);
                std::vector<int> slots(nv);
                std::iota(slots.begin(), slots.end(), 0);
                try { return layers.verify(slots, flip, "row"); } catch (const Decline&) {}
                for (int i = 0; i < layers.n; ++i) for (int j = 0; j < layers.q; ++j)
                    slots[i*layers.q+j] = j*layers.n+i;
                try { return layers.verify(slots, flip, "column"); } catch (const Decline&) {}
                return layers.verify(layers.infer(work), flip, "aligned");
            } catch (const Decline&) { return {}; }
        };
        if (auto e = attempt(std::vector<int>(nv))) return e;
        std::vector<std::pair<int,int>> isolated;
        auto flip = polarities(int(nv), clauses, isolated);
        int n = 0;
        for (const auto& c : clauses) n += (c.front() < 0) == bool(flip[var(c.front())]);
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
            if (std::none_of(flip.begin(),flip.end(),[](int f){ return f != 0; })) continue;
            work.pay(count);
            if (auto e = attempt(flip)) return e;
        }
    } catch (const Decline&) { return {}; }
    catch (const std::bad_alloc&) { return {}; }

    return {};
}

} // namespace Petri
