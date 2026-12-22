// SPDX-License-Identifier: MIT

// Counts a labeled exact cover (placement_count.hpp) by branching, and writes the count proof, with one lemma for each
// residual problem that recurs. Declines what placement::decode() declines, and proofs of more than about 1 GB.

#include "placement_proof.hpp"

#include "../count_proof/problem.hpp"
#include "placement_count.hpp"

#include <algorithm>
#include <bit>
#include <cassert>
#include <map>
#include <numeric>
#include <unordered_map>

namespace GanakInt::placement {

namespace {

using circuit::Budget;
using circuit::Clause;
using circuit::CountProof;
using circuit::var_of;
using count_proof::literal_form;
using count_proof::Problem;
using count_proof::word;

constexpr uint64_t max_text = 1'000'000'000;
constexpr size_t max_nodes = 4'000'000;
constexpr uint64_t max_key_words = 1'500'000'000; // 2 bytes each

struct Declined {
    std::string why;
};

struct FileLit {
    int l;
    uint32_t var() const { return var_of(l) - 1; }
    bool sign() const { return l < 0; }
};

uint64_t mix(uint64_t x) {
    x ^= x >> 32;
    x *= 0xd6e8feb86659fd93ULL;
    x ^= x >> 32;
    x *= 0xd6e8feb86659fd93ULL;
    return x ^ (x >> 32);
}

using Word = uint16_t;
using Row = std::vector<Word>;

// Positive clauses and at-most-one pairs over 0..n-1.
struct Small {
    size_t n = 0;
    std::vector<Row> pos;
    std::vector<std::pair<Word, Word>> pairs;

    Row key() const {
        Row k{Word(n), Word(pos.size())};
        for (const Row &g : pos) {
            k.push_back(Word(g.size()));
            k.insert(k.end(), g.begin(), g.end());
        }
        for (auto [a, b] : pairs) {
            k.push_back(a);
            k.push_back(b);
        }
        return k;
    }
    static Small from(const Row &k) {
        Small s;
        s.n = k[0];
        size_t at = 2;
        for (size_t i = 0; i < k[1]; ++i) {
            s.pos.emplace_back(k.begin() + at + 1, k.begin() + at + 1 + k[at]);
            at += 1 + k[at];
        }
        for (; at < k.size(); at += 2)
            s.pairs.emplace_back(k[at], k[at + 1]);
        return s;
    }
    void sort() {
        for (Row &g : pos)
            std::sort(g.begin(), g.end());
        std::sort(pos.begin(), pos.end());
        pos.erase(std::unique(pos.begin(), pos.end()), pos.end());
        for (auto &[a, b] : pairs)
            if (a > b) std::swap(a, b);
        std::sort(pairs.begin(), pairs.end());
        pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());
    }
};

struct RowHash {
    size_t operator()(const Row &k) const {
        uint64_t h = k.size();
        for (Word w : k)
            h = (h ^ w) * 0x9e3779b97f4a7c15ULL, h ^= h >> 29;
        return h;
    }
};

struct Part {
    uint32_t node;
    Row images; // variable i of the part is this variable of the parent
};

struct Branch {
    bool conflict = false;
    unsigned free = 0;
    uint32_t units = 0; // variables that get a value
    std::vector<Part> parts;
};

struct Node {
    const Row *key = nullptr;
    mpz_class count;
    Word var = 0;
    Branch sides[2]; // var true, var false
};

// An order that is the same for isomorphic problems, except where no
// refinement tells apart variables that no symmetry exchanges: then two lemmas
// are written instead of one.
Row canonical_order(const Small &s, Budget &budget) {
    std::vector<uint64_t> color(s.n, 1), next(s.n), sorted;
    std::vector<uint64_t> clause(s.pos.size());
    size_t classes = 0;
    uint64_t rounds = 0;
    size_t work = s.n + s.pairs.size();
    for (const Row &g : s.pos)
        work += g.size();
    for (;;) {
        for (;;) {
            budget.charge(work);
            ++rounds;
            for (size_t v = 0; v < s.n; ++v)
                next[v] = mix(color[v] + rounds);
            for (auto [a, b] : s.pairs) {
                next[a] += mix(color[b] ^ 0x5555);
                next[b] += mix(color[a] ^ 0x5555);
            }
            for (const Row &g : s.pos) {
                uint64_t sum = g.size();
                for (Word v : g)
                    sum += mix(color[v] ^ 0x3333);
                sum = mix(sum);
                for (Word v : g)
                    next[v] += sum;
            }
            color = next;
            sorted = color;
            std::sort(sorted.begin(), sorted.end());
            const size_t now = std::unique(sorted.begin(), sorted.end()) - sorted.begin();
            const bool stable = now <= classes;
            classes = std::max(classes, now);
            if (stable || now == s.n) break;
        }
        if (classes == s.n) break;
        sorted = color;
        std::sort(sorted.begin(), sorted.end());
        uint64_t best = 0;
        size_t best_size = s.n + 1;
        for (size_t i = 0, j; i < s.n; i = j) {
            for (j = i; j < s.n && sorted[j] == sorted[i]; ++j) {}
            if (j - i > 1 && j - i < best_size) {
                best_size = j - i;
                best = sorted[i];
            }
        }
        if (best_size > s.n) break;
        for (size_t v = 0; v < s.n; ++v)
            if (color[v] == best) {
                color[v] = mix(best + 0x7777);
                break;
            }
    }
    Row order(s.n);
    std::iota(order.begin(), order.end(), Word(0));
    std::stable_sort(order.begin(), order.end(), [&](Word a, Word b) { return color[a] < color[b]; });
    return order;
}

class Counter {
public:
    explicit Counter(Budget &b) : budget(b) {}

    std::vector<Node> nodes;

    // The parts that are left after `trues` and `falses` and all units.
    Branch assign(const Small &s, const std::vector<int> &names, const std::vector<Word> &trues, const std::vector<Word> &falses) {
        budget.charge(s.n + 2 * s.pairs.size());
        std::vector<uint32_t> start(s.n + 1), at;
        for (auto [a, b] : s.pairs)
            ++start[a], ++start[b];
        uint32_t total = 0;
        for (auto &x : start)
            total += x, x = total - x;
        at = start;
        Row adjacent(total);
        for (auto [a, b] : s.pairs)
            adjacent[at[a]++] = b, adjacent[at[b]++] = a;
        std::vector<std::vector<uint32_t>> in(s.n);
        std::vector<size_t> open(s.pos.size());
        std::vector<char> sat(s.pos.size());
        for (size_t g = 0; g < s.pos.size(); ++g) {
            open[g] = s.pos[g].size();
            for (Word v : s.pos[g])
                in[v].push_back(g);
        }
        std::vector<signed char> value(s.n, -1);
        std::vector<Word> queue;
        Branch r;
        auto set = [&](Word v, int x) {
            if (value[v] == -1) {
                value[v] = x;
                queue.push_back(v);
            } else if (value[v] != x)
                r.conflict = true;
        };
        for (Word v : trues)
            set(v, 1);
        for (Word v : falses)
            set(v, 0);
        while (!r.conflict && !queue.empty()) {
            const Word v = queue.back();
            queue.pop_back();
            ++r.units;
            if (value[v]) {
                for (uint32_t g : in[v])
                    sat[g] = 1;
                for (uint32_t i = start[v]; i < start[v + 1]; ++i)
                    set(adjacent[i], 0);
                continue;
            }
            for (uint32_t g : in[v]) {
                if (--open[g] > 1 || sat[g]) continue;
                if (!open[g]) r.conflict = true;
                for (Word x : s.pos[g])
                    if (value[x] == -1) set(x, 1);
            }
        }
        if (r.conflict) return r;

        circuit::DisjointSets sets(s.n);
        std::vector<char> bound(s.n);
        std::vector<uint32_t> left;
        for (uint32_t g = 0; g < s.pos.size(); ++g) {
            if (sat[g]) continue;
            left.push_back(g);
            int first = -1;
            for (Word v : s.pos[g])
                if (value[v] == -1) {
                    bound[v] = 1;
                    if (first < 0) first = v;
                    sets.join(first, v);
                }
        }
        for (auto [a, b] : s.pairs)
            if (value[a] == -1 && value[b] == -1) {
                bound[a] = bound[b] = 1;
                sets.join(a, b);
            }
        std::vector<int> part_of(s.n, -1);
        std::vector<Word> local(s.n);
        std::vector<Small> parts;
        std::vector<Row> vars;
        for (size_t v = 0; v < s.n; ++v) {
            if (value[v] != -1) continue;
            if (!bound[v]) {
                ++r.free;
                continue;
            }
            int &p = part_of[sets.find(v)];
            if (p < 0) {
                p = parts.size();
                parts.emplace_back();
                vars.emplace_back();
            }
            local[v] = parts[p].n++;
            vars[p].push_back(v);
        }
        for (uint32_t g : left) {
            Row row;
            int p = -1;
            for (Word v : s.pos[g])
                if (value[v] == -1) {
                    p = part_of[sets.find(v)];
                    row.push_back(local[v]);
                }
            parts[p].pos.push_back(std::move(row));
        }
        for (auto [a, b] : s.pairs)
            if (value[a] == -1 && value[b] == -1)
                parts[part_of[sets.find(a)]].pairs.emplace_back(local[a], local[b]);
        for (size_t p = 0; p < parts.size(); ++p) {
            Small &q = parts[p];
            const Row order = canonical_order(q, budget);
            Row to(q.n), images(q.n);
            for (size_t i = 0; i < q.n; ++i) {
                to[order[i]] = i;
                images[i] = vars[p][order[i]];
            }
            for (Row &g : q.pos)
                for (Word &v : g)
                    v = to[v];
            for (auto &[a, b] : q.pairs)
                a = to[a], b = to[b];
            q.sort();
            std::vector<int> inner;
            for (Word v : images)
                inner.push_back(names[v]);
            r.parts.push_back({count(q, inner), std::move(images)});
        }
        return r;
    }

    mpz_class product(const Branch &b) const {
        if (b.conflict) return 0;
        mpz_class r = mpz_class(1) << b.free;
        for (const Part &p : b.parts)
            r *= nodes[p.node].count;
        return r;
    }

private:
    Budget &budget;
    std::unordered_map<Row, uint32_t, RowHash> known;
    uint64_t key_words = 0;

    // `names`: the variables of the file, for a branching order that keeps neighbors together.
    uint32_t count(const Small &s, const std::vector<int> &names) {
        Row key = s.key();
        if (auto it = known.find(key); it != known.end()) return it->second;
        key_words += key.size();
        if (nodes.size() >= max_nodes || key_words > max_key_words) throw Declined{"too many residual problems"};
        Node node;
        node.var = pick(s, names);
        node.sides[0] = assign(s, names, {node.var}, {});
        node.sides[1] = assign(s, names, {}, {node.var});
        node.count = product(node.sides[0]) + product(node.sides[1]);
        const uint32_t id = nodes.size();
        node.key = &known.emplace(std::move(key), id).first->first;
        nodes.push_back(std::move(node));
        return id;
    }

    static Word pick(const Small &s, const std::vector<int> &names) {
        if (s.pos.empty()) return s.pairs.front().first;
        std::pair<size_t, int> best{SIZE_MAX, 0};
        Word at = 0;
        for (const Row &g : s.pos) {
            Word first = g[0];
            for (Word v : g)
                if (names[v] < names[first]) first = v;
            if (const std::pair<size_t, int> now{g.size(), names[first]}; now < best) {
                best = now;
                at = first;
            }
        }
        return at;
    }
};

class Writer {
public:
    Writer(const std::vector<Node> &n, const Branch &r, Budget &b) : nodes(n), root(r), budget(b) { plan(); }

    std::string lemmas() {
        std::string out;
        size_t index = 0;
        for (size_t i = 0; i < nodes.size(); ++i) {
            if (lemma[i] < 0) continue;
            lemma[i] = index++;
            const Small s = Small::from(*nodes[i].key);
            Problem p;
            p.vars.resize(s.n);
            std::iota(p.vars.begin(), p.vars.end(), 1);
            for (const Row &g : s.pos) {
                Clause c;
                for (Word v : g)
                    c.push_back(v + 1);
                p.rows.push_back(std::move(c));
            }
            for (auto [a, b] : s.pairs)
                p.rows.push_back({-(a + 1), -(b + 1)});
            out += "l ";
            word(out, p.vars.size());
            word(out, p.rows.size());
            for (const Clause &c : p.rows) {
                word(out, c.size());
                for (int l : c)
                    literal_form(out, l);
            }
            out.back() = '\n';
            const std::vector<int> images = p.vars;
            node(i, p, images, out);
            check_size(out);
        }
        return out;
    }

    void branch(const Branch &b, Problem p, const std::vector<int> &images, std::string &out) {
        const bool ok = count_proof::propagate(p, out, budget);
        if (ok == b.conflict) throw Declined{"internal: propagation differs"};
        if (!ok) {
            out += "f\n";
            return;
        }
        for (const Part &part : b.parts) {
            std::vector<int> vars;
            for (Word v : part.images)
                vars.push_back(images[v]);
            const bool whole = vars.size() == p.vars.size();
            Problem q;
            if (whole)
                q = std::move(p);
            else {
                q.vars = vars;
                std::sort(q.vars.begin(), q.vars.end());
                std::vector<Clause> rest;
                for (Clause &c : p.rows)
                    (std::binary_search(q.vars.begin(), q.vars.end(), var_of(c[0])) ? q.rows : rest)
                        .push_back(std::move(c));
                p.rows = std::move(rest);
                count_proof::part(q, out);
            }
            if (lemma[part.node] >= 0) {
                out += "c ";
                word(out, lemma[part.node]);
                for (int v : vars)
                    word(out, v);
                out += "0\n";
            } else
                node(part.node, q, vars, out);
            if (whole) return;
        }
        out += "t\n";
    }

private:
    const std::vector<Node> &nodes;
    const Branch &root;
    Budget &budget;
    std::vector<int64_t> lemma;

    static void check_size(const std::string &out) {
        if (out.size() > max_text) throw Declined{"the proof is too big"};
    }

    void node(uint32_t i, const Problem &p, const std::vector<int> &images, std::string &out) {
        const auto [yes, no] = count_proof::split(p, images[nodes[i].var], out);
        branch(nodes[i].sides[0], yes, images, out);
        branch(nodes[i].sides[1], no, images, out);
    }

    // Lemmas are only for what is cheaper to state once than to prove again, by the constraints
    // that the checker goes through. The top ones are always lemmas: these have no repeated constraints.
    void plan() {
        std::vector<double> inlined(nodes.size()), times(nodes.size());
        auto rows = [&](uint32_t i) { return double(nodes[i].key->size()); };
        auto bytes = [&](const Branch &b, double t) {
            double r = 4;
            for (const Part &p : b.parts)
                r += (b.parts.size() + b.free > 1 ? 4.0 * p.images.size() + 4 : 0) +
                     (lemma[p.node] < 0 ? 0 : 4.0 * p.images.size() + 8);
            return r * t;
        };
        for (size_t i = 0; i < nodes.size(); ++i) {
            inlined[i] = 4 * rows(i);
            for (const Branch &b : nodes[i].sides)
                for (const Part &p : b.parts)
                    inlined[i] += std::min(inlined[p.node], 2 * rows(p.node));
        }
        lemma.assign(nodes.size(), -1);
        for (const Part &p : root.parts) {
            times[p.node] = 1;
            lemma[p.node] = 0;
        }
        double total = 0;
        for (size_t i = nodes.size(); i-- > 0;) {
            if (lemma[i] < 0 && times[i] * (inlined[i] - 2 * rows(i)) > 3 * rows(i) + inlined[i]) lemma[i] = 0;
            if (lemma[i] == 0) {
                total += 7 * rows(i);
                times[i] = 1;
            }
            for (const Branch &b : nodes[i].sides)
                for (const Part &p : b.parts)
                    times[p.node] += times[i];
        }
        for (size_t i = 0; i < nodes.size(); ++i)
            total += bytes(nodes[i].sides[0], times[i]) + bytes(nodes[i].sides[1], times[i]) + 10 * times[i];
        if (total > max_text) throw Declined{"the proof is too big"};
    }
};

// As many disjoint clauses as cells: line `x` adds that each has at most one true variable, and
// that each cell has one. Before any unit goes: later fewer pairs would follow by propagation.
void add_by_counting(Problem &p, std::string &out, Budget &budget) {
    circuit::DisjointSets blocks(p.vars.size() + 1);
    std::unordered_map<uint64_t, size_t> pairs;
    auto pair_key = [](int a, int b) { return (uint64_t(std::min(a, b)) << 32) | uint64_t(std::max(a, b)); };
    for (size_t i = 0; i < p.rows.size(); ++i) {
        const Clause &c = p.rows[i];
        if (c.size() != 2 || c[0] > 0) continue;
        blocks.join(-c[0], -c[1]);
        pairs.emplace(pair_key(-c[0], -c[1]), i);
    }
    auto cells_of = [&](const Clause &c) {
        std::vector<int> cells;
        for (int v : c)
            cells.push_back(blocks.find(v));
        std::sort(cells.begin(), cells.end());
        return cells;
    };
    std::map<std::vector<int>, std::vector<size_t>> groups; // cells -> rows
    std::map<Clause, size_t> seen;
    std::vector<char> filled(p.vars.size() + 1);
    std::vector<size_t> block_size(p.vars.size() + 1);
    for (int v : p.vars)
        ++block_size[blocks.find(v)];
    for (size_t i = 0; i < p.rows.size(); ++i) {
        Clause c = p.rows[i];
        if (c.size() < 2 || c[0] < 0) continue;
        std::sort(c.begin(), c.end());
        if (!seen.emplace(c, i).second) continue;
        std::vector<int> cells = cells_of(c);
        assert(!cells.empty());
        if (cells.front() == cells.back() && c.size() == block_size[cells[0]]) filled[cells[0]] = 1;
        if (std::adjacent_find(cells.begin(), cells.end()) == cells.end()) groups[std::move(cells)].push_back(i);
    }
    std::erase_if(groups, [](const auto &g) { return g.first.size() != g.second.size(); });
    if (groups.empty()) return;

    out += "x ";
    word(out, groups.size());
    std::vector<Clause> all;
    for (const auto &[cells, rows] : groups) {
        const size_t k = cells.size();
        bool full = false;
        for (int c : cells)
            if (!filled[c]) filled[c] = full = true;
        word(out, k);
        word(out, k);
        out += full ? "1 " : "0 ";
        word(out, k);
        std::vector<std::vector<int>> grid; // row, column -> variable
        std::string excluded;
        for (size_t row : rows) {
            word(out, row);
            grid.emplace_back(k);
            for (int v : p.rows[row]) {
                const size_t col = std::lower_bound(cells.begin(), cells.end(), int(blocks.find(v))) - cells.begin();
                word(out, col + 1);
                grid.back()[col] = v;
                for (size_t before = grid.size() - 1; before-- > 0;)
                    word(excluded, pairs.at(pair_key(v, grid[before][col])));
            }
            out += "0 ";
        }
        budget.charge(k * k * k);
        word(out, k * k * (k - 1) / 2);
        out += excluded;
        std::vector<Clause> added;
        for (size_t i = k; i-- > 0;) {
            const Clause &c = p.rows[rows[i]];
            for (size_t a = 0; a < k; ++a)
                for (size_t b = a + 1; b < k; ++b)
                    added.push_back({-c[a], -c[b]});
        }
        for (size_t col = full ? k : 0; col-- > 0;) {
            Clause c;
            for (size_t i = k; i-- > 0;)
                c.push_back(grid[i][col]);
            added.push_back(std::move(c));
        }
        all.insert(all.begin(), added.begin(), added.end());
    }
    out.back() = '\n';
    p.rows.insert(p.rows.begin(), all.begin(), all.end());
}

std::optional<CountProof> prove(const circuit::Formula &f, Budget &budget, std::string &detail) {
    std::vector<std::vector<FileLit>> clauses;
    for (const Clause &c : f.clauses) {
        clauses.emplace_back();
        for (int l : c)
            clauses.back().push_back({l});
    }
    const auto structure = decode(f.n, clauses);
    if (!structure) {
        detail = "not a labeled exact cover";
        return {};
    }
    CountProof proof;
    Problem p;
    p.rows = f.clauses;
    p.vars.resize(f.n);
    std::iota(p.vars.begin(), p.vars.end(), 1);
    std::string tree;
    if (std::string(structure->certificate) == "capacity") add_by_counting(p, tree, budget);
    if (!count_proof::propagate(p, tree, budget)) {
        proof.count = 0;
        proof.text = count_proof::keep_all(f.clauses.size()) + tree + "f\n";
        return proof;
    }

    Small s;
    std::vector<int> images = p.vars;
    s.n = p.vars.size();
    std::vector<Word> to(f.n + 1);
    for (size_t i = 0; i < images.size(); ++i)
        to[images[i]] = i;
    for (const Clause &c : p.rows)
        if (c[0] > 0) {
            Row g;
            for (int v : c)
                g.push_back(to[v]);
            s.pos.push_back(std::move(g));
        } else
            s.pairs.emplace_back(to[-c.at(0)], to[-c.at(1)]);
    s.sort();
    Counter counter(budget);
    const Branch root = counter.assign(s, images, {}, {});
    proof.count = counter.product(root);
    Writer writer(counter.nodes, root, budget);
    proof.text = count_proof::keep_all(f.clauses.size()) + writer.lemmas();
    writer.branch(root, std::move(p), images, tree);
    proof.text += tree;
    if (proof.text.size() > max_text) throw Declined{"the proof is too big"};
    detail = std::to_string(counter.nodes.size()) + " residual problems";
    return proof;
}

} // namespace

std::optional<CountProof> prove_placement(const circuit::Formula &formula, Budget &budget, std::string &detail) {
    detail.clear();
    try {
        return prove(formula, budget, detail);
    } catch (const circuit::OutOfBudget &) {
        detail = "work limit";
    } catch (const Declined &d) {
        detail = d.why;
    } catch (const std::bad_alloc &) {
        detail = "memory";
    }
    return {};
}

} // namespace GanakInt::placement
