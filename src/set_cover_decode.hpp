// Recognition of whole set-valued labelling CNFs, robust to renaming,
// literal signs, and clause or literal order. Clauses are signed DIMACS ints.
// Every accepted decoding passes verify(), which rebuilds the model from the
// original clauses under an explicit variable bijection. Anything else
// declines (nullopt), never a partial answer.
#pragma once
#include "set_cover_count.hpp"
#include <cstdlib>
#include <string>
#include <utility>

namespace GanakInt::setcover {
using Matrix = std::vector<std::vector<int>>;
struct Decoded {
    Problem p;
    std::string layout;
    size_t folded = 0; // OR gates eliminated before decoding
};

namespace detail {
constexpr int max_rows = 512;
constexpr int max_labels = 64;
constexpr int max_vars = max_rows * max_labels;
inline int var(int lit) { return std::abs(lit) - 1; }

// In a valid orientation each clause is either positive row literals or two
// negative conflict literals. Link signs without assuming input polarities.
class Signs {
    std::vector<int> parent, size;

  public:
    explicit Signs(int nv) : parent(2 * nv + 2), size(parent.size(), 1) {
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
            if (x == y)
                continue;
            if (size[x] < size[y])
                std::swap(x, y);
            parent[y] = x;
            size[x] += size[y];
        }
    }
};

// Slots 0 and 1 stand for positive (row) and negative (conflict).
inline std::vector<int> polarities(int nv, const Matrix &clauses, std::vector<std::pair<int, int>> &isolated) {
    Signs signs(nv);
    std::vector<std::array<unsigned, 2>> use(nv);
    auto slot = [](int x) { return 2 * std::abs(x) + int(x < 0); };
    for (const auto &c : clauses) {
        int first = slot(c.front());
        if (c.size() != 2)
            signs.equal(first, 0);
        for (int x : c) {
            signs.equal(first, slot(x));
            // A variable occurs in at most one row clause.
            if (++use[var(x)][x < 0] == 2)
                signs.equal(slot(x), 1);
        }
    }
    check(signs.find(0) != signs.find(1));
    // Unforced components are alternating paths, cycles, or isolated
    // variables. Prefer conflict endpoints on binary paths.
    for (int i = 0; i < nv; ++i) {
        if (use[i][0] + use[i][1] != 1)
            continue;
        int s = 2 * (i + 1) + int(use[i][1] != 0);
        if (signs.find(s) != signs.find(0) && signs.find(s) != signs.find(1))
            signs.equal(s, 1);
    }
    std::vector<int> flip(nv);
    for (int i = 0; i < nv; ++i) {
        int s = 2 * (i + 1);
        check(signs.find(s) != signs.find(s + 1));
        if (signs.find(s) != signs.find(0) && signs.find(s) != signs.find(1))
            signs.equal(s, 0);
        flip[i] = signs.find(s) == signs.find(1);
    }
    // A binary clause on two otherwise unused variables is either the row of
    // an isolated place or an unpinned conflict; remember the alternatives.
    auto single = [&](int v) { return use[v][0] + use[v][1] == 1; };
    for (const auto &c : clauses)
        if (c.size() == 2) {
            int x = var(c[0]), y = var(c[1]);
            if (single(x) && single(y))
                isolated.emplace_back(x, y);
        }
    return flip;
}

struct Layers {
    int n = 0, q = 0;
    Matrix adj;
    std::vector<int> owner; // row OR index, or -1 outside every OR
    Layers(const Matrix &clauses, const std::vector<int> &flip) : adj(flip.size()), owner(flip.size(), -1) {
        auto neg = [&](int x) { return (x < 0) != bool(flip[var(x)]); };
        for (const auto &c : clauses) {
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
        for (auto &nb : adj) {
            std::sort(nb.begin(), nb.end());
            nb.erase(std::unique(nb.begin(), nb.end()), nb.end()); // repeated clauses
            check(int(nb.size()) < n);
        }
    }

    // Sole acceptance path. slots[row * q + label] is a 0-based variable.
    // Checks: (1) slots is a bijection onto all variables; (2) the n ORs sit
    // on n distinct rows and list exactly that row's eligible cells; (3) every
    // conflict is a same-label pair of different rows, present in all labels.
    Decoded verify(const std::vector<int> &slots, const char *layout) const {
        int nv = n * q;
        check(int(slots.size()) == nv);
        Problem p{n, q, Matrix(n), std::vector<Mask>(n)};
        std::vector<int> inverse(nv, -1), row_owner(n, -1);
        for (int k = 0; k < nv; ++k) {
            int v = slots[k];
            check(0 <= v && v < nv && inverse[v] == -1);
            inverse[v] = k;
            if (owner[v] >= 0) {
                int &r = row_owner[k / q];
                if (r < 0)
                    r = owner[v];
                check(r == owner[v]);
                p.eligible[k / q] |= bit(k % q);
            }
        }
        std::sort(row_owner.begin(), row_owner.end());
        for (int r = 0; r < n; ++r)
            check(row_owner[r] == r);
        std::vector<Mask> edges(size_t(n) * n);
        for (int x = 0; x < nv; ++x)
            for (int y : adj[x])
                if (x < y) {
                    int a = inverse[x], b = inverse[y];
                    if (a > b)
                        std::swap(a, b);
                    check(a / q != b / q && a % q == b % q);
                    edges[size_t(a / q) * n + b / q] |= bit(a % q);
                }
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j) {
                Mask e = edges[size_t(i) * n + j];
                if (!e)
                    continue;
                check(e == mask(q));
                p.adj[i].push_back(j);
                p.adj[j].push_back(i);
            }
        return {std::move(p), layout};
    }

    struct Component {
        std::vector<int> nodes;
        int pins = 0;
    };
    std::vector<Component> components() const {
        std::vector<Component> out;
        std::vector<bool> visited(size_t(n) * q);
        for (int v = 0; v < n * q; ++v)
            if (!visited[v]) {
                Component c{{v}};
                visited[v] = true;
                for (size_t i = 0; i < c.nodes.size(); ++i) {
                    int x = c.nodes[i];
                    c.pins += owner[x] >= 0;
                    for (int y : adj[x])
                        if (!visited[y]) {
                            visited[y] = true;
                            c.nodes.push_back(y);
                            check(int(c.nodes.size()) <= n);
                        }
                }
                out.push_back(std::move(c));
            }
        // Pinned copies first; descending pin counts align nested masks.
        std::stable_sort(out.begin(), out.end(), [](const auto &a, const auto &b) { return a.pins > b.pins; });
        return out;
    }

    // Map one conflict component onto a reference copy. OR owners name rows
    // under any renumbering; unpinned vertices take any consistent
    // isomorphism (one witness suffices, verify() checks it).
    bool align(const Component &c, const Component &ref, int col, std::vector<int> &slots, Budget &work,
               std::vector<int> *learned = nullptr) const {
        if (c.nodes.size() != ref.nodes.size())
            return false;
        int m = int(c.nodes.size());
        work.pay(uint64_t(m) * m + 1);
        std::vector<int> mapped(m, -1), assigned;
        std::vector<bool> used(m);
        std::vector<unsigned char> original(size_t(m) * m), target(size_t(m) * m);
        auto edge = [&](int x, int y) { return std::binary_search(adj[x].begin(), adj[x].end(), y); };
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < m; ++j) {
                original[i * m + j] = edge(c.nodes[i], c.nodes[j]);
                target[i * m + j] = edge(ref.nodes[i], ref.nodes[j]);
            }
        auto name = [&](int r) { return learned ? (*learned)[r] : owner[ref.nodes[r]]; };
        auto valid = [&](int i, int r) {
            int id = owner[c.nodes[i]];
            if (id >= 0 && name(r) >= 0 && name(r) != id)
                return false;
            if (adj[c.nodes[i]].size() != adj[ref.nodes[r]].size())
                return false;
            for (int j : assigned) {
                work.pay();
                if (original[i * m + j] != target[r * m + mapped[j]])
                    return false;
            }
            return true;
        };
        for (int i = 0; i < m; ++i) {
            int id = owner[c.nodes[i]];
            if (id < 0)
                continue;
            int r = 0;
            while (r < m && name(r) != id)
                ++r;
            if (r == m && learned)
                continue; // bind a new owner during the search
            if (r == m || used[r] || !valid(i, r))
                return false;
            mapped[i] = r;
            used[r] = true;
            assigned.push_back(i);
        }
        auto finish = [&](auto &&self) -> bool {
            if (int(assigned.size()) == m)
                return true;
            int best = -1;
            std::vector<int> candidates;
            for (int i = 0; i < m; ++i)
                if (mapped[i] < 0) {
                    work.pay(m);
                    std::vector<int> choices;
                    for (int r = 0; r < m; ++r)
                        if (!used[r] && valid(i, r))
                            choices.push_back(r);
                    if (choices.empty())
                        return false;
                    if (best < 0 || choices.size() < candidates.size()) {
                        candidates.swap(choices);
                        best = i;
                        if (candidates.size() == 1)
                            break;
                    }
                }
            assigned.push_back(best);
            for (int r : candidates) {
                mapped[best] = r;
                used[r] = true;
                if (self(self))
                    return true;
                used[r] = false;
                mapped[best] = -1;
            }
            assigned.pop_back();
            return false;
        };
        if (!finish(finish))
            return false;
        for (int i = 0; i < m; ++i) {
            int r = learned ? mapped[i] : name(mapped[i]);
            if (learned && owner[c.nodes[i]] >= 0)
                (*learned)[r] = owner[c.nodes[i]];
            slots[r * q + col] = c.nodes[i];
        }
        return true;
    }

    std::vector<int> infer(Budget &work) const {
        auto parts = components();
        std::vector<int> slots(size_t(n) * q, -1);
        // Connected graph, no label covering every row: number rows by the
        // most observed copy and learn the remaining owners while aligning.
        if (int(parts.size()) == q && parts.front().pins < n) {
            const auto &ref = parts.front();
            check(int(ref.nodes.size()) == n);
            std::vector<int> learned(n);
            for (int r = 0; r < n; ++r) {
                slots[r * q] = ref.nodes[r];
                learned[r] = owner[ref.nodes[r]];
            }
            for (int j = 1; j < q; ++j)
                check(align(parts[j], ref, j, slots, work, &learned));
            return slots;
        }
        // Otherwise every connected block needs a fully pinned copy; blocks
        // permute their labels independently.
        struct Block {
            const Component *ref;
            int next = 0;
        };
        std::vector<Block> blocks;
        std::vector<int> which(n, -1);
        for (auto &c : parts)
            if (int(c.nodes.size()) == c.pins) {
                int id = owner[c.nodes.front()];
                if (which[id] >= 0)
                    continue;
                for (int v : c.nodes) {
                    check(which[owner[v]] == -1);
                    which[owner[v]] = int(blocks.size());
                }
                blocks.push_back({&c});
            }
        for (int x : which)
            check(x >= 0);
        check(parts.size() == blocks.size() * q);
        for (auto &c : parts) {
            int fixed = -1;
            for (int v : c.nodes)
                if (owner[v] >= 0) {
                    int id = which[owner[v]];
                    check(fixed < 0 || fixed == id);
                    fixed = id;
                }
            bool found = false;
            for (int k = 0; k < int(blocks.size()); ++k) {
                work.pay();
                if (fixed >= 0 && k != fixed)
                    continue;
                auto &b = blocks[k];
                if (b.next == q || !align(c, *b.ref, b.next, slots, work))
                    continue;
                ++b.next;
                found = true;
                break;
            }
            check(found);
        }
        return slots;
    }
};

// In (-z | a | b ...) & (z | -a) & (z | -b) ... & (z | R), z = OR(a, b, ...)
// is unique for every assignment of the rest, so eliminating it leaves
// (a | b ... | R) with the same number of models. Signed z and inputs alike.
inline int occ_index(int lit) { return 2 * std::abs(lit) + int(lit < 0); }
inline bool fold(int out, Matrix &clauses, const Matrix &occ, std::vector<bool> &touched) {
    const auto &negative = occ[occ_index(-out)];
    const auto &positive = occ[occ_index(out)];
    if (negative.size() != 1 || positive.size() < 3 || positive.size() > 65)
        return false;
    const auto &def = clauses[negative.front()];
    if (def.size() != positive.size() || touched[negative.front()])
        return false;
    for (int c : positive)
        if (touched[c])
            return false;
    int use = -1;
    std::vector<int> required;
    for (int x : def)
        if (x != -out)
            required.push_back(-x);
    for (int c : positive) {
        const auto &cl = clauses[c];
        if (cl.size() == 2) {
            int other = cl[0] == out ? cl[1] : cl[0];
            auto hit = std::find(required.begin(), required.end(), other);
            if (hit != required.end()) {
                required.erase(hit);
                continue;
            }
        }
        if (use != -1)
            return false;
        use = c;
    }
    if (!required.empty() || use < 0 || clauses[use].size() + def.size() > 66)
        return false;
    std::vector<int> merged;
    for (int x : clauses[use])
        if (x != out)
            merged.push_back(x);
    for (int x : def)
        if (x != -out)
            merged.push_back(x);
    std::sort(merged.begin(), merged.end(), [](int a, int b) { return std::abs(a) < std::abs(b); });
    for (size_t j = 1; j < merged.size(); ++j)
        if (std::abs(merged[j - 1]) == std::abs(merged[j]))
            return false;
    touched[negative.front()] = true;
    clauses[negative.front()].clear();
    for (int c : positive) {
        touched[c] = true;
        clauses[c].clear();
    }
    clauses[use] = std::move(merged);
    return true;
}
} // namespace detail

// Direct decoding: identity row-major, label-major, then aligned layouts,
// first with the input polarities, then with inferred ones.
inline std::optional<Decoded> recognize(uint32_t nv, const Matrix &clauses) {
    using namespace detail;
    if (!nv || nv > uint32_t(max_vars) || clauses.empty() || clauses.size() > 1000000)
        return {};
    try {
        size_t count = 0;
        for (const auto &c : clauses) {
            if (c.empty() || c.size() > size_t(max_labels) || (count += c.size()) > 2100000)
                return {};
            for (int x : c)
                if (!x || x < -int(nv) || x > int(nv))
                    return {};
        }
        Budget work;
        work.left = 20000000;
        auto attempt = [&](const std::vector<int> &flip) -> std::optional<Decoded> {
            try {
                Layers layers(clauses, flip);
                std::vector<int> slots(nv);
                std::iota(slots.begin(), slots.end(), 0);
                try {
                    return layers.verify(slots, "row");
                } catch (const Decline &) {
                }
                for (int i = 0; i < layers.n; ++i)
                    for (int j = 0; j < layers.q; ++j)
                        slots[i * layers.q + j] = j * layers.n + i;
                try {
                    return layers.verify(slots, "column");
                } catch (const Decline &) {
                }
                return layers.verify(layers.infer(work), "aligned");
            } catch (const Decline &) {
                return {};
            }
        };
        if (auto e = attempt(std::vector<int>(nv)))
            return e;
        std::vector<std::pair<int, int>> isolated;
        auto flip = polarities(int(nv), clauses, isolated);
        int n = 0;
        for (const auto &c : clauses)
            n += (c.front() < 0) == bool(flip[var(c.front())]);
        // Isolated binary clauses may be rows of isolated places instead of
        // conflicts. Try only the counts giving integral dimensions.
        size_t next = 0;
        for (int q = max_labels; q > 0; --q) {
            if (nv % q)
                continue;
            int rows = int(nv) / q;
            if (rows < n || rows > n + int(isolated.size()) || rows > max_rows)
                continue;
            while (n + int(next) < rows) {
                auto [x, y] = isolated[next++];
                flip[x] ^= 1;
                flip[y] ^= 1;
            }
            if (std::none_of(flip.begin(), flip.end(), [](int f) { return f != 0; }))
                continue;
            work.pay(count);
            if (auto e = attempt(flip))
                return e;
        }
    } catch (const Decline &) {
    } catch (const std::bad_alloc &) {
    }
    return {};
}

// Decode directly, or after eliminating functionally defined OR gates that
// have one external use. Only for unweighted counting: an eliminated gate
// contributes exactly one extension per model.
inline std::optional<Decoded> recognize_with_gates(uint32_t nv, Matrix clauses) {
    using namespace detail;
    if (auto e = recognize(nv, clauses))
        return e;
    if (!nv || nv > 65536 || clauses.size() > 1000000)
        return {};
    bool possible = false;
    for (const auto &c : clauses) {
        if (c.empty() || c.size() > 65)
            return {};
        possible |= c.size() > 2;
        for (int x : c)
            if (!x || x < -int(nv) || x > int(nv))
                return {};
    }
    if (!possible)
        return {};
    std::vector<bool> eliminated(nv + 1);
    size_t removed = 0, work = 0;
    for (int pass = 0; pass < 64; ++pass) {
        Matrix occ(2 * (size_t(nv) + 1));
        work += nv;
        for (size_t i = 0; i < clauses.size(); ++i) {
            if ((work += clauses[i].size()) > 16000000)
                return {};
            for (int x : clauses[i])
                occ[occ_index(x)].push_back(int(i));
        }
        std::vector<bool> touched(clauses.size());
        size_t before = removed;
        for (int v = 1; v <= int(nv); ++v) {
            if (eliminated[v])
                continue;
            if (fold(v, clauses, occ, touched) || fold(-v, clauses, occ, touched)) {
                eliminated[v] = true;
                ++removed;
            }
        }
        if (removed == before)
            break;
        std::erase_if(clauses, [](const auto &c) { return c.empty(); });
    }
    if (!removed)
        return {};
    // Renumber every remaining variable, unused ones included: no variable
    // disappears without its factor.
    std::vector<int> compact(nv + 1);
    int left = 0;
    for (int v = 1; v <= int(nv); ++v)
        if (!eliminated[v])
            compact[v] = ++left;
    for (auto &cl : clauses)
        for (int &x : cl)
            x = (x < 0 ? -1 : 1) * compact[std::abs(x)];
    auto e = recognize(uint32_t(left), clauses);
    if (e)
        e->folded = removed;
    return e;
}
} // namespace GanakInt::setcover
