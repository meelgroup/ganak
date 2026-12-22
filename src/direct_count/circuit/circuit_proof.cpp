// SPDX-License-Identifier: MIT
// Writes count proofs for circuits: removes unused gates, eliminates equations, splits into parts, and sweeps over them
// (rule `y`). Proof lines name constraints by their position, so every change of `rows` has to keep the order
// that the rules in lean/Certify give.

#include "../control/count.hpp"
#include "../count_proof/problem.hpp"
#include "circuit_proof.hpp"
#include "gate_proof.hpp"
#include "gates.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <iterator>
#include <map>
#include <numeric>
#include <span>

namespace GanakInt::circuit {
namespace {

using count_proof::word;

struct Limit {};
constexpr size_t max_text = size_t(1) << 28;

void write(std::string &out, const Form &f) {
    out += f.constant ? "1 " : "0 ";
    for (int v : f.vars) word(out, uint64_t(v));
    out += "0 ";
}

// The clauses without duplicates and tautologies, and complete parity families as one equation.
std::vector<Disjunction> rewrite(const Formula &formula, Budget &budget, std::string &out, size_t &equations) {
    constexpr unsigned max_width = 8;
    const auto &clauses = formula.clauses;
    const size_t num = clauses.size();
    std::vector<int> marks(formula.n + 1);
    std::vector<Clause> normal(num);
    std::vector<size_t> stands(num + 1); // 0 if always true
    std::vector<Disjunction> added;
    std::vector<uint8_t> gone(num + 1);
    std::map<Clause, size_t> seen;
    std::map<std::pair<std::vector<int>, bool>, std::vector<size_t>> families;
    for (size_t id = 1; id <= num; ++id) {
        Clause cl = clauses[id - 1];
        budget.charge(1 + 8 * cl.size());
        gone[id] = true;
        if (!normalize_clause(cl, marks)) continue;
        const auto [at, fresh] = seen.try_emplace(cl, id);
        stands[id] = at->second;
        if (!fresh) continue;
        gone[id] = false;
        if (cl.size() >= 2 && cl.size() <= max_width) {
            std::vector<int> scope;
            bool odd = false;
            for (int l : cl) {
                scope.push_back(var_of(l));
                odd ^= l < 0;
            }
            families[{std::move(scope), odd}].push_back(id);
        }
        normal[id - 1] = std::move(cl);
    }
    for (const auto &[key, ids] : families) {
        const auto &[scope, odd] = key;
        const unsigned width = unsigned(scope.size());
        if (ids.size() != size_t(1) << (width - 1)) continue;
        budget.charge(uint64_t(width) << width);
        // A clause is false at the point that has its negated variables true. All of these
        // have parity `odd`, so the other parity is what holds.
        const Form f{scope, odd};
        std::vector<size_t> who(size_t(1) << width);
        for (size_t id : ids) {
            unsigned x = 0;
            for (unsigned j = 0; j < width; ++j)
                x |= unsigned(normal[id - 1][j] < 0) << (width - 1 - j);
            who[x] = id;
        }
        out += "a 1 ";
        write(out, f);
        for (int v : scope) word(out, uint64_t(v));
        out += "0 ";
        for (unsigned x = 1u << width; x-- > 0;)
            if (who[x]) word(out, who[x]);
        out += "0\n";
        added.push_back({f});
        for (size_t id : ids) {
            stands[id] = num + added.size();
            gone[id] = true;
        }
    }
    equations = added.size();
    std::vector<Disjunction> rows = added;
    out += "k ";
    for (size_t i = 1; i <= added.size(); ++i) word(out, num + i);
    for (size_t id = 1; id <= num; ++id) {
        if (gone[id]) continue;
        word(out, id);
        Disjunction d;
        for (int l : clauses[id - 1]) d.push_back({{var_of(l)}, l < 0});
        rows.push_back(std::move(d));
    }
    out += "0\n";
    for (size_t id = 1; id <= num; ++id)
        if (gone[id]) {
            size_t m = stands[id];
            if (m && m <= num && gone[m]) m = stands[m];
            out += "d ";
            word(out, id);
            word(out, m);
            out.back() = '\n';
        }
    return rows;
}

// Finds an order for line `y` while it counts with the checker's states: which open constraints
// are satisfied, and the parities so far of the forms of the others.
class Sweep {
public:
    struct Limits {
        size_t peak;
        uint64_t work;
    };

private:
    using Word = uint64_t;
    static constexpr size_t max_words = size_t(1) << 25;
    struct Part {
        std::vector<int> vars;
        bool constant;
        unsigned left;
        int bit = -1;
    };
    struct Row {
        std::vector<Part> forms;
        unsigned left = 0;
        int sat = -1;
    };
    struct FormTouch {
        int bit;
        bool last, constant;
    };
    struct Touch {
        int sat;
        bool closes, literal[2]{};
        std::vector<FormTouch> forms;
        std::vector<int> parities;
    };

    Budget &budget;
    const Limits limits;
    const unsigned heuristic;
    const bool gates_first;
    const std::vector<int> *fixed;
    std::vector<int> names;
    std::vector<Row> rows;
    std::vector<std::vector<unsigned>> uses;
    std::vector<uint8_t> set;
    std::vector<unsigned> open_rows; // per variable, among those that have it
    std::vector<int> unused;
    unsigned bits = 0, words = 1;
    const unsigned limbs;

    std::vector<Word> keys, counts;
    std::vector<uint32_t> slots;

    size_t states() const { return counts.size() / limbs; }
    static bool test(const Word *k, int b) { return k[b / 64] >> (b % 64) & 1; }
    static void clear(Word *k, int b) { k[b / 64] &= ~(Word(1) << (b % 64)); }
    static void put(Word *k, int b) { k[b / 64] |= Word(1) << (b % 64); }

    size_t find(const std::vector<Word> &ks, const Word *k) const {
        Word h = 0;
        for (unsigned i = 0; i < words; ++i) {
            h = (h ^ k[i]) * 0x9e3779b97f4a7c15ULL;
            h ^= h >> 32;
        }
        size_t s = h & (slots.size() - 1);
        while (slots[s] && !std::equal(k, k + words, &ks[size_t(slots[s] - 1) * words])) s = (s + 1) & (slots.size() - 1);
        return s;
    }

    void insert(std::vector<Word> &ks, std::vector<Word> &cs, const Word *k, const Word *c) {
        size_t s = find(ks, k);
        if (!slots[s]) {
            const size_t n = cs.size() / limbs;
            if (n * 2 >= slots.size()) {
                slots.assign(slots.size() * 2, 0);
                for (size_t i = 0; i < n; ++i) slots[find(ks, &ks[i * words])] = uint32_t(i + 1);
                s = find(ks, k);
            }
            ks.insert(ks.end(), k, k + words);
            cs.insert(cs.end(), c, c + limbs);
            slots[s] = uint32_t(n + 1);
            return;
        }
        Word *to = &cs[size_t(slots[s] - 1) * limbs];
        bool carry = false;
        for (unsigned i = 0; i < limbs; ++i) {
            Word sum;
            const bool c1 = __builtin_add_overflow(to[i], c[i], &sum);
            const bool c2 = __builtin_add_overflow(sum, Word(carry), &to[i]);
            carry = c1 || c2;
        }
    }

    int new_bit() {
        if (unused.empty()) {
            unused.push_back(int(bits++));
            if (bits > words * 64) {
                const unsigned wider = words * 2;
                std::vector<Word> k(states() * wider);
                for (size_t i = 0; i < states(); ++i)
                    std::copy_n(&keys[i * words], words, &k[i * wider]);
                keys = std::move(k);
                words = wider;
            }
        }
        const int b = unused.back();
        unused.pop_back();
        return b;
    }

    // Whether a state survives v = b, looking only at the rows that v closes.
    bool alive(const Word *k, int v, bool b) const {
        for (unsigned r : uses[v]) {
            const Row &row = rows[r];
            if (row.left != 1) continue;
            if (row.sat >= 0 && test(k, row.sat)) continue;
            bool ok = false;
            for (const Part &f : row.forms)
                if (f.left && (b ^ f.constant ^ (f.bit >= 0 && test(k, f.bit)))) {
                    ok = true;
                    break;
                }
            if (!ok) return false;
        }
        return true;
    }

    // The children of a sample of the states if v is next, but it stops above `enough`.
    size_t children(int v, size_t enough) const {
        const size_t step = std::max<size_t>(1, states() / 64);
        size_t r = 0;
        for (size_t s = 0; s < states() && r <= enough; s += step)
            r += alive(&keys[s * words], v, false) + alive(&keys[s * words], v, true);
        return r;
    }

    int pick() {
        const size_t step = std::max<size_t>(1, states() / 64);
        const size_t sample = (states() + step - 1) / step;
        int best = -1;
        std::array<long, 4> best_score{};
        for (int v : frontier) {
            long opens = 0, closes = 0, frees = 0;
            bool stays = false;
            budget.charge(1 + uses[v].size() / 4);
            for (unsigned r : uses[v]) {
                const Row &row = rows[r];
                const bool wide = row.sat >= 0 || row.left > 1;
                opens += row.sat < 0 && row.left > 1;
                if (row.left == 1) {
                    closes += wide;
                    for (const Part &f : row.forms)
                        for (int w : f.vars) frees += set[w] && open_rows[w] == 1;
                } else
                    stays = true;
            }
            long forced = 1;
            if (gates_first && closes) {
                budget.charge(sample);
                if (children(v, sample) <= sample) forced = 0;
            }
            const long border = long(stays) - frees;
            std::array<long, 4> score{};
            if (heuristic == 0) score = {forced, 2 * (opens - closes) - closes, border, v};
            if (heuristic == 1) score = {forced, border, opens - closes, v};
            if (heuristic == 2) score = {forced, opens - 2 * closes, border, v};
            if (best < 0 || score < best_score) {
                best = v;
                best_score = score;
            }
        }
        return best;
    }

    std::vector<int> frontier; // unset, in an open row
    std::vector<uint8_t> in_frontier;

    void reach(int v) {
        if (set[v] || in_frontier[v]) return;
        in_frontier[v] = true;
        frontier.push_back(v);
    }

    bool step(int v) {
        std::vector<Touch> touched;
        for (unsigned r : uses[v]) {
            Row &row = rows[r];
            if (row.sat < 0) {
                row.sat = new_bit();
                for (Part &f : row.forms) {
                    if (f.vars.size() > 1) f.bit = new_bit();
                    for (int w : f.vars) reach(w);
                }
            }
            Touch t;
            t.sat = row.sat;
            t.closes = row.left == 1;
            for (Part &f : row.forms) {
                if (f.bit >= 0) t.parities.push_back(f.bit);
                if (!std::binary_search(f.vars.begin(), f.vars.end(), v)) continue;
                --f.left;
                if (f.vars.size() == 1)
                    t.literal[!f.constant] = true;
                else
                    t.forms.push_back({f.bit, !f.left, f.constant});
            }
            touched.push_back(std::move(t));
        }
        std::vector<Word> old_keys, old_counts;
        old_keys.swap(keys);
        old_counts.swap(counts);
        const size_t n = old_counts.size() / limbs;
        budget.charge(n * (2 * words + limbs + touched.size()));
        std::fill(slots.begin(), slots.end(), 0);
        std::vector<Word> k(words);
        for (size_t s = 0; s < n; ++s)
            for (bool b : {true, false}) {
                std::copy_n(&old_keys[s * words], words, k.begin());
                bool ok = true;
                for (const Touch &t : touched) {
                    bool sat = test(k.data(), t.sat);
                    if (!sat) {
                        sat = t.literal[b];
                        for (const FormTouch &f : t.forms) {
                            const bool p = test(k.data(), f.bit) ^ b;
                            if (f.last) {
                                sat |= p ^ f.constant;
                                clear(k.data(), f.bit);
                            } else if (p)
                                put(k.data(), f.bit);
                            else
                                clear(k.data(), f.bit);
                        }
                        if (sat) {
                            put(k.data(), t.sat);
                            for (int p : t.parities) clear(k.data(), p);
                        }
                    }
                    if (t.closes) {
                        if (!sat) {
                            ok = false;
                            break;
                        }
                        clear(k.data(), t.sat);
                    }
                }
                if (ok) insert(keys, counts, k.data(), &old_counts[s * limbs]);
            }
        set[v] = true;
        order.push_back(names[v]);
        for (unsigned r : uses[v]) {
            Row &row = rows[r];
            if (--row.left) {
                ++open_rows[v];
                continue;
            }
            unused.push_back(row.sat);
            for (const Part &f : row.forms) {
                if (f.bit >= 0) unused.push_back(f.bit);
                for (int w : f.vars)
                    if (w != v) --open_rows[w];
            }
        }
        std::erase(frontier, v);
        work += states();
        peak = std::max(peak, states());
        return peak <= limits.peak && work <= limits.work && keys.size() <= max_words;
    }

    int index(int v) const { return int(std::lower_bound(names.begin(), names.end(), v) - names.begin()); }

public:
    std::vector<int> order;
    uint64_t work = 0;
    size_t peak = 0;

    Sweep(const Problem &p, Budget &b, Limits l, unsigned h, bool first, const std::vector<int> *given = nullptr)
        : budget(b), limits(l), heuristic(h), gates_first(first), fixed(given), names(p.vars), uses(p.vars.size()),
          set(p.vars.size()), open_rows(p.vars.size()), limbs(unsigned(p.vars.size() / 64 + 1)), slots(64),
          in_frontier(p.vars.size()) {
        for (const Disjunction &d : p.rows) {
            Row row;
            for (const Form &f : d) {
                Part part{{}, f.constant, unsigned(f.vars.size())};
                for (int v : f.vars) {
                    const int i = index(v);
                    part.vars.push_back(i);
                    if (uses[i].empty() || uses[i].back() != rows.size()) {
                        uses[i].push_back(unsigned(rows.size()));
                        ++row.left;
                    }
                }
                budget.charge(2 + 4 * f.vars.size());
                row.forms.push_back(std::move(part));
            }
            rows.push_back(std::move(row));
        }
        keys.assign(1, 0);
        counts.assign(limbs, 0);
        counts[0] = 1;
    }

    std::optional<mpz_class> run() {
        size_t free = 0;
        for (const auto &u : uses) free += u.empty();
        const size_t todo = uses.size() - free;
        while (order.size() < todo) {
            if (fixed) {
                if (!step(index((*fixed)[order.size()]))) return {};
                continue;
            }
            if (frontier.empty())
                for (int v = 0; v < int(uses.size()); ++v)
                    if (!set[v] && !uses[v].empty()) reach(v);
            const int v = pick();
            // The very first choice was among all variables
            if (order.empty()) {
                frontier.clear();
                std::fill(in_frontier.begin(), in_frontier.end(), 0);
                in_frontier[v] = true;
            }
            if (!step(v)) return {};
        }
        if (!states()) return mpz_class(0);
        mpz_class r;
        mpz_import(r.get_mpz_t(), limbs, -1, sizeof(Word), 0, 0, counts.data());
        return r << free;
    }
};

// Orders of a part that set the leaves of its circuit from the constraints down, as
// in circuit.cpp, and each gate output right after the last of its inputs.
std::vector<std::vector<int>> circuit_orders(const Problem &p, Budget &budget) {
    constexpr size_t max_equation = 6;
    const unsigned n = unsigned(p.vars.size());
    const auto index = [&](int v) {
        return int(std::lower_bound(p.vars.begin(), p.vars.end(), v) - p.vars.begin()) + 1;
    };
    Formula f{n, {}};
    std::vector<int> roots;
    for (const auto &d : p.rows) {
        budget.charge(4 * d.size());
        if (std::all_of(d.begin(), d.end(), [](const Form &g) { return g.vars.size() == 1; })) {
            Clause cl;
            for (const Form &g : d) cl.push_back(g.constant ? -index(g.vars[0]) : index(g.vars[0]));
            std::sort(cl.begin(), cl.end(), [](int a, int b) { return var_of(a) < var_of(b); });
            f.clauses.push_back(std::move(cl));
        } else if (d.size() == 1 && d[0].vars.size() <= max_equation) {
            const auto &vars = d[0].vars;
            for (unsigned x = 0; x < 1u << vars.size(); ++x) {
                if ((std::popcount(x) & 1) != int(d[0].constant)) continue;
                Clause cl;
                for (unsigned j = 0; j < vars.size(); ++j) cl.push_back(x >> j & 1 ? -index(vars[j]) : index(vars[j]));
                f.clauses.push_back(std::move(cl));
            }
        } else
            for (const Form &g : d)
                for (int v : g.vars) roots.push_back(index(v));
    }
    Circuit c = recover_gates(f, budget);
    if (c.gates.empty()) return {};
    reorient_parities(c, budget);
    std::vector<int> narrow;
    for (uint32_t k : c.constraints) {
        auto &to = f.clauses[k].size() <= 64 ? narrow : roots;
        for (int l : f.clauses[k]) to.push_back(var_of(l));
    }
    narrow.insert(narrow.end(), roots.begin(), roots.end());
    roots = std::move(narrow);

    const size_t words = c.leaves.size() / 64 + 1;
    budget.charge(words * (n + 1));
    if (words * (n + 1) > size_t(1) << 24) return {};
    std::vector<uint64_t> support(words * (n + 1));
    for (size_t i = 0; i < c.leaves.size(); ++i) support[c.leaves[i] * words + i / 64] |= uint64_t(1) << (i % 64);
    for (const Gate &g : c.gates)
        for (int x : g.inputs) {
            budget.charge(words);
            for (size_t w = 0; w < words; ++w) support[g.output * words + w] |= support[x * words + w];
        }
    std::vector<unsigned> width(n + 1);
    for (unsigned v = 1; v <= n; ++v)
        for (size_t w = 0; w < words; ++w) width[v] += unsigned(std::popcount(support[v * words + w]));

    std::vector<uint8_t> seen(n + 1);
    std::vector<int> dfs, bfs;
    std::vector<int64_t> depth(n + 1, -1);
    std::stable_sort(roots.begin(), roots.end(), [&](int a, int b) { return width[a] < width[b]; });
    for (int r : roots) {
        std::vector<int> stack{r};
        while (!stack.empty()) {
            const int v = stack.back();
            stack.pop_back();
            if (seen[v]) continue;
            seen[v] = true;
            if (c.gate_of[v] < 0) {
                dfs.push_back(v);
                continue;
            }
            auto in = c.gates[c.gate_of[v]].inputs;
            std::stable_sort(in.begin(), in.end(), [&](int a, int b) { return width[a] > width[b]; });
            stack.insert(stack.end(), in.begin(), in.end());
        }
        if (depth[r] < 0) {
            depth[r] = 0;
            bfs.push_back(r);
        }
    }
    for (size_t i = 0; i < bfs.size(); ++i)
        if (c.gate_of[bfs[i]] >= 0)
            for (int x : c.gates[c.gate_of[bfs[i]]].inputs)
                if (depth[x] < 0) {
                    depth[x] = depth[bfs[i]] + 1;
                    bfs.push_back(x);
                }
    for (int v : c.leaves)
        if (!seen[v]) dfs.push_back(v);
    auto down = dfs, up = dfs;
    std::stable_sort(down.begin(), down.end(), [&](int a, int b) { return depth[a] < depth[b]; });
    std::stable_sort(up.begin(), up.end(), [&](int a, int b) { return depth[a] > depth[b]; });

    std::vector<std::vector<unsigned>> users(n + 1);
    for (unsigned g = 0; g < c.gates.size(); ++g)
        for (int x : c.gates[g].inputs) users[x].push_back(g);
    std::vector<std::vector<int>> orders;
    for (const auto &leaves : {dfs, down, up}) {
        std::vector<size_t> missing;
        for (const Gate &g : c.gates) missing.push_back(g.inputs.size());
        std::vector<int> order;
        for (int leaf : leaves) {
            size_t i = order.size();
            order.push_back(leaf);
            for (; i < order.size(); ++i)
                for (unsigned g : users[order[i]])
                    if (!--missing[g]) order.push_back(c.gates[g].output);
        }
        for (int &v : order) v = p.vars[v - 1];
        if (order.size() == n && std::find(orders.begin(), orders.end(), order) == orders.end())
            orders.push_back(std::move(order));
    }
    return orders;
}

class Prover {
    Budget &budget;
    std::string &out;
    std::vector<int> parent;
    std::vector<unsigned> occurrences;
    static constexpr unsigned max_depth = 200;
    std::vector<unsigned> guards; // by variable, or empty

    // Parts counted before, by their rows with the variables numbered from 1 in the same order.
    // The first pass only finds out which ones recur. The second writes those as lemmas.
    struct Known {
        mpz_class count;
        bool again = false;
        int lemma = -1;
    };
    static constexpr size_t max_known = size_t(1) << 30;
    std::map<std::vector<int>, Known> known;
    size_t known_bytes = 0;
    int lemma_count = 0;
    bool second = false;
    const unsigned max_nodes;
    static constexpr size_t max_row_visits = 200000000;
    size_t row_visits = 0;

    void check() const {
        if (out.size() + lemmas.size() > max_text) throw Limit{};
    }

    // Line `E` with these definitions; the rows are normalized. No variables: just normalizes.
    void substitute(Problem &p, const std::vector<std::pair<int, size_t>> &defs) {
        out += "E ";
        std::map<int, Form> value;
        std::vector<uint8_t> used(p.rows.size());
        for (auto [x, i] : defs) {
            word(out, uint64_t(x));
            word(out, i);
            used[i] = true;
            value.emplace(x, p.rows[i].front());
        }
        out += "0\n";
        std::erase_if(p.vars, [&](int v) { return value.contains(v); });
        std::vector<uint8_t> defined(occurrences.size());
        for (const auto &d : defs) defined[d.first] = true;
        std::vector<Disjunction> rows;
        rows.reserve(p.rows.size());
        for (size_t i = 0; i < p.rows.size(); ++i) {
            if (used[i]) continue;
            Disjunction d;
            bool always = false;
            for (Form &f : p.rows[i]) {
                budget.charge(1 + f.vars.size());
                Form h = f;
                for (int v : f.vars) {
                    if (!defined[v]) continue;
                    const Form &g = value.at(v);
                    Form sum;
                    std::set_symmetric_difference(h.vars.begin(), h.vars.end(), g.vars.begin(), g.vars.end(),
                                                  std::back_inserter(sum.vars));
                    sum.constant = h.constant == g.constant;
                    budget.charge(h.vars.size() + g.vars.size());
                    h = std::move(sum);
                }
                if (h.vars.empty()) {
                    if (!h.constant) continue;
                    always = true;
                    break;
                }
                const auto same = std::find_if(d.begin(), d.end(), [&](const Form &q) { return q.vars == h.vars; });
                if (same == d.end())
                    d.push_back(std::move(h));
                else if (same->constant != h.constant) {
                    always = true;
                    break;
                }
            }
            if (!always) rows.push_back(std::move(d));
        }
        p.rows = std::move(rows);
    }

    // Equations of one or two variables, else those with a variable that is in at most one other row.
    bool eliminate(Problem &p, bool longer) {
        for (const auto &d : p.rows)
            for (const Form &f : d)
                for (int v : f.vars) occurrences[v] = 0;
        for (const auto &d : p.rows)
            for (const Form &f : d) {
                budget.charge(1 + f.vars.size());
                for (int v : f.vars) ++occurrences[v];
            }
        const bool linear = std::all_of(p.rows.begin(), p.rows.end(), [](const auto &d) { return d.size() == 1; });
        std::vector<std::pair<int, size_t>> defs;
        std::map<int, bool> chosen; // variables of the chosen equations: is it defined?
        for (size_t i = 0; i < p.rows.size(); ++i) {
            if (p.rows[i].size() != 1) continue;
            const auto &vars = p.rows[i].front().vars;
            int best = 0;
            bool ok = true;
            for (int v : vars) {
                const auto at = chosen.find(v);
                if (at != chosen.end()) {
                    ok &= !at->second;
                    continue;
                }
                if (!best || std::pair(guard(v), occurrences[v]) < std::pair(guard(best), occurrences[best])) best = v;
            }
            if (!ok || !best || (vars.size() > 2 && !(longer && (linear || occurrences[best] <= 2)))) continue;
            for (int v : vars) chosen.emplace(v, false);
            chosen[best] = true;
            defs.emplace_back(best, i);
        }
        if (defs.empty()) return false;
        substitute(p, defs);
        return true;
    }

    // Complete parity families of clauses over forms, by lines `w`.
    bool families(Problem &p) {
        if (p.rows.empty()) return false;
        std::map<std::pair<std::vector<std::vector<int>>, bool>, std::vector<size_t>> groups;
        for (size_t i = 0; i < p.rows.size(); ++i) {
            const auto &d = p.rows[i];
            if (d.size() < 2 || d.size() > 4) continue;
            std::vector<std::vector<int>> scope;
            bool odd = false;
            for (const Form &f : d) {
                scope.push_back(f.vars);
                odd ^= f.constant;
                budget.charge(4 * f.vars.size());
            }
            std::sort(scope.begin(), scope.end());
            groups[{std::move(scope), odd}].push_back(i);
        }
        std::vector<std::pair<std::vector<size_t>, Form>> found;
        for (auto &[key, ids] : groups) {
            const auto &[scope, odd] = key;
            // The rows of a group can be the same
            std::map<Disjunction, size_t> different;
            for (size_t i : ids) {
                Disjunction d = p.rows[i];
                std::sort(d.begin(), d.end());
                different.emplace(std::move(d), i);
            }
            if (different.size() != size_t(1) << (scope.size() - 1)) continue;
            std::vector<int> all;
            Form sum{{}, odd};
            for (const auto &vars : scope) {
                std::vector<int> t;
                std::set_symmetric_difference(sum.vars.begin(), sum.vars.end(), vars.begin(), vars.end(),
                                              std::back_inserter(t));
                sum.vars = std::move(t);
                all.insert(all.end(), vars.begin(), vars.end());
            }
            std::sort(all.begin(), all.end());
            all.erase(std::unique(all.begin(), all.end()), all.end());
            if (all.size() > 12 || sum.vars.empty()) continue;
            found.emplace_back(ids, std::move(sum));
        }
        // The checker goes through all rows for each line
        found.resize(std::min(found.size(), (max_row_visits - row_visits) / p.rows.size()));
        if (found.empty()) return false;
        row_visits += found.size() * p.rows.size();
        std::vector<size_t> place(p.rows.size()); // now, behind the new equations
        std::iota(place.begin(), place.end(), 0);
        std::vector<uint8_t> gone(p.rows.size());
        std::vector<Disjunction> front;
        for (auto &[ids, sum] : found) {
            budget.charge(p.rows.size());
            out += "w ";
            word(out, ids.size());
            size_t at = 0, now = front.size();
            for (size_t i : ids) {
                for (; at < i; ++at) now += !gone[at];
                word(out, now);
            }
            out += "0 1 1 ";
            write(out, sum);
            out.back() = '\n';
            for (size_t i : ids) gone[i] = true;
            front.push_back({std::move(sum)});
        }
        std::reverse(front.begin(), front.end());
        for (size_t i = 0; i < p.rows.size(); ++i)
            if (!gone[i]) front.push_back(std::move(p.rows[i]));
        p.rows = std::move(front);
        return true;
    }

    unsigned guard(int v) const { return guards.empty() ? 0 : guards[v]; }

    static bool contradiction(const Problem &p) {
        return std::any_of(p.rows.begin(), p.rows.end(), [](const auto &d) { return d.empty(); });
    }

    int root(int v) {
        while (parent[v] != v) v = parent[v] = parent[parent[v]];
        return v;
    }

    std::vector<Problem> components(const Problem &p) {
        for (int v : p.vars) parent[v] = v;
        for (const auto &d : p.rows)
            for (const Form &f : d)
                for (int v : f.vars) {
                    budget.charge();
                    parent[root(v)] = root(d.front().vars.front());
                }
        std::map<int, size_t> number;
        std::vector<Problem> parts;
        for (const auto &d : p.rows) {
            const auto [at, fresh] = number.try_emplace(root(d.front().vars.front()), parts.size());
            if (fresh) parts.emplace_back();
            parts[at->second].rows.push_back(d);
        }
        for (int v : p.vars) {
            const auto at = number.find(root(v));
            if (at != number.end()) parts[at->second].vars.push_back(v);
        }
        return parts;
    }

    mpz_class product(std::span<Problem> parts, size_t free, unsigned depth) {
        if (parts.size() == 1) {
            // Lemmas further down must not find the free variables here: they are the other part.
            const bool apart = second && free;
            if (apart) {
                out += "p ";
                for (int v : parts[0].vars) word(out, uint64_t(v));
                out += "0\n";
            }
            mpz_class r = part(std::move(parts[0]), depth);
            if (apart) out += "t\n";
            return r << free;
        }
        const auto first = parts.first(parts.size() / 2);
        out += "p ";
        for (const auto &p : first)
            for (int v : p.vars) word(out, uint64_t(v));
        out += "0\n";
        mpz_class r = product(first, 0, depth);
        return r * product(parts.subspan(first.size()), free, depth);
    }

    Problem renamed(const Problem &p) {
        std::map<int, int> to;
        for (int v : p.vars) to.emplace(v, int(to.size()) + 1);
        Problem q;
        for (const auto &[_, i] : to) q.vars.push_back(i);
        for (Disjunction d : p.rows) {
            for (Form &f : d) {
                budget.charge(1 + f.vars.size());
                for (int &v : f.vars) v = to.at(v);
            }
            std::sort(d.begin(), d.end());
            q.rows.push_back(std::move(d));
        }
        std::sort(q.rows.begin(), q.rows.end());
        q.rows.erase(std::unique(q.rows.begin(), q.rows.end()), q.rows.end());
        return q;
    }

    // One connected part. Variables in no row are not in p.vars.
    mpz_class part(Problem p, unsigned depth) {
        if (!depth) return count_part(std::move(p), depth);
        Problem q = renamed(p);
        std::vector<int> key{int(q.vars.size())};
        for (const auto &d : q.rows) {
            for (const Form &f : d) {
                key.push_back(f.constant ? -int(f.vars.size()) : int(f.vars.size()));
                key.insert(key.end(), f.vars.begin(), f.vars.end());
            }
            key.push_back(0);
        }
        auto at = known.find(key);
        if (!second) {
            if (at != known.end()) {
                at->second.again = true;
                ++hits;
                return at->second.count;
            }
            mpz_class r = count_part(std::move(p), depth);
            known_bytes += 200 + key.size() * sizeof(int);
            if (known_bytes < max_known) known.emplace(std::move(key), Known{r});
            return r;
        }
        if (at == known.end() || !at->second.again) return count_part(std::move(p), depth);
        Known &k = at->second;
        if (k.lemma < 0) {
            std::vector<unsigned> own;
            if (!guards.empty()) {
                own.push_back(0);
                for (int v : p.vars) own.push_back(guards[v]);
            }
            std::string tree = "l ";
            word(tree, q.vars.size());
            word(tree, q.rows.size());
            for (const auto &d : q.rows) {
                word(tree, d.size());
                for (const Form &f : d) write(tree, f);
            }
            tree.back() = '\n';
            std::swap(out, tree);
            std::swap(guards, own);
            k.count = count_part(std::move(q), depth);
            std::swap(guards, own);
            std::swap(out, tree);
            lemmas += tree;
            k.lemma = lemma_count++;
        }
        out += "c ";
        word(out, uint64_t(k.lemma));
        for (int v : p.vars) word(out, uint64_t(v));
        out += "0\n";
        return k.count;
    }

    mpz_class count_part(Problem p, unsigned depth) {
        std::vector<size_t> wide;
        for (size_t i = 0; i < p.rows.size(); ++i)
            if (p.rows[i].size() > 1) wide.push_back(i);
        if (wide.empty()) return visit(std::move(p), depth + 1);
        if (!guards.empty()) {
            std::map<int, uint64_t> score;
            for (size_t i : wide)
                for (const Form &f : p.rows[i])
                    if (f.vars.size() == 1 && guard(f.vars[0])) score[f.vars[0]] += 1 + 256 / p.rows[i].size();
            int best = 0;
            uint64_t most = 0;
            for (auto [v, s] : score)
                if (s + guard(v) > most) {
                    most = s + guard(v);
                    best = v;
                }
            if (best) return split(p, {{best}, false}, depth);
        }
        constexpr size_t inclusion_exclusion = 3;
        if (wide.size() <= inclusion_exclusion) {
            out += "m ";
            word(out, wide.back());
            out.back() = '\n';
            const Disjunction last = std::move(p.rows[wide.back()]);
            p.rows.erase(p.rows.begin() + ptrdiff_t(wide.back()));
            mpz_class r = visit(p, depth + 1);
            Problem fails;
            fails.vars = std::move(p.vars);
            for (const Form &f : last) fails.rows.push_back({{f.vars, !f.constant}});
            std::move(p.rows.begin(), p.rows.end(), std::back_inserter(fails.rows));
            return r - visit(std::move(fails), depth + 1);
        }
        const auto orders = circuit_orders(p, budget);
        struct Plan {
            unsigned heuristic;
            bool gates_first;
            const std::vector<int> *order;
            size_t done;
        };
        std::vector<Plan> plans;
        for (const auto &o : orders) plans.push_back({0, false, &o, 0});
        for (bool first : {true, false})
            for (unsigned h = 0; h < 3; ++h)
                if (!depth || (first && !h)) plans.push_back({h, first, nullptr, 0});
        for (unsigned bits : {10, 14, 17}) {
            if (depth && bits > 10) break;
            const uint64_t peak = uint64_t(1) << bits;
            const uint64_t work = std::min<uint64_t>(64 * peak + p.vars.size() * (peak >> 2), 1u << 26);
            for (Plan &plan : plans) {
                Sweep sweep(p, budget, {peak, work}, plan.heuristic, plan.gates_first, plan.order);
                const auto count = sweep.run();
                if (count) {
                    out += "y ";
                    for (int v : sweep.order) word(out, uint64_t(v));
                    out += "0\n";
                    ++sweeps;
                    widest = std::max(widest, sweep.peak);
                    states += sweep.work;
                    return *count;
                }
                plan.done = sweep.order.size();
            }
            std::stable_sort(plans.begin(), plans.end(), [](const Plan &a, const Plan &b) { return a.done > b.done; });
            if (bits == 14 && plans.size() > 2) plans.resize(2);
        }
        std::map<std::vector<int>, uint64_t> score;
        const std::vector<int> *best = nullptr;
        for (size_t i : wide)
            for (const Form &f : p.rows[i]) {
                const auto &d = p.rows[i];
                auto &s = score[f.vars];
                s += 1 + 32 / d.size();
                if (!best || s > score[*best]) best = &f.vars;
            }
        return split(p, {*best, false}, depth);
    }

    mpz_class split(const Problem &p, const Form &f, unsigned depth) {
        out += "s ";
        write(out, f);
        out.back() = '\n';
        mpz_class r = 0;
        for (bool flip : {false, true}) {
            Problem q = p;
            q.rows.insert(q.rows.begin(), Disjunction{{f.vars, flip}});
            r += visit(std::move(q), depth + 1);
        }
        return r;
    }

public:
    unsigned sweeps = 0;
    size_t widest = 0, unused = 0, nodes = 0, hits = 0;
    std::string lemmas;
    uint64_t states = 0;

    Prover(unsigned n, Budget &b, std::string &o, std::vector<unsigned> g)
        : budget(b), out(o), parent(n + 1), occurrences(n + 1), guards(std::move(g)),
          max_nodes(guards.empty() ? 2000 : 50000) {}

    mpz_class run(const Problem &p) {
        mpz_class r = visit(p, 0);
        if (!hits) return r;
        second = true;
        out.clear();
        nodes = row_visits = sweeps = states = unused = 0;
        return visit(p, 0);
    }

    mpz_class visit(Problem p, unsigned depth) {
        if (++nodes > max_nodes || depth > max_depth) throw Limit{};
        if (!depth && !contradiction(p)) substitute(p, {});
        while (!contradiction(p)) {
            check();
            if (eliminate(p, false)) continue;
            if (const size_t n = remove_unused(p, budget, out)) {
                unused += n;
                continue;
            }
            if (!families(p) && !eliminate(p, true)) break;
        }
        if (contradiction(p)) {
            out += "f\n";
            return 0;
        }
        if (p.rows.empty()) {
            out += "t\n";
            return mpz_class(1) << p.vars.size();
        }
        auto parts = components(p);
        size_t free = p.vars.size();
        for (const auto &q : parts) free -= q.vars.size();
        if (!depth) {
            size_t vars = 0;
            for (const auto &q : parts) vars = std::max(vars, q.vars.size());
            shape = "left " + std::to_string(p.vars.size() - free) + " variables " + std::to_string(p.rows.size()) +
                    " rows, " + std::to_string(parts.size()) + " parts, largest " + std::to_string(vars);
        }
        return product(parts, free, depth);
    }
    std::string shape;
};

std::optional<CountProof> prove(const Formula &formula, Budget &budget, std::string &detail, std::vector<unsigned> guards) {
    detail.clear();
    CountProof proof;
    proof.text = "count 1\n";
    size_t equations = 0;
    constexpr uint64_t max_work = 2000000000;
    const uint64_t work = guards.empty() ? max_work : 5 * max_work;
    std::string tree;
    Prover prover(formula.n, budget, tree, std::move(guards));
    std::string end;
    try {
        budget.charge(formula.n + 1);
        Problem p;
        p.rows = rewrite(formula, budget, proof.text, equations);
        p.vars.resize(formula.n);
        std::iota(p.vars.begin(), p.vars.end(), 1);
        proof.count = budget.limited(work, [&](Budget &) { return prover.run(p); });
        proof.text += prover.lemmas + tree;
    } catch (const Limit &) {
        end = ", too large";
    } catch (const OutOfBudget &) {
        end = ", work limit";
    }
    detail = "equations " + std::to_string(equations) + " unused " + std::to_string(prover.unused) + " " + prover.shape +
             ", nodes " + std::to_string(prover.nodes) + " hits " + std::to_string(prover.hits) + " sweeps " + std::to_string(prover.sweeps) + " widest " +
             std::to_string(prover.widest) + " states " + std::to_string(prover.states) + end;
    if (!end.empty()) return {};
    return proof;
}

} // namespace

std::optional<CountProof> prove_circuit(const Formula &formula, Budget &budget, std::string &detail) {
    return prove(formula, budget, detail, {});
}

std::optional<CountProof> prove_control(const Formula &formula, Budget &budget, std::string &detail) {
    detail = "no wide gates";
    auto guards = control::guards(formula.n, formula.clauses, budget);
    if (guards.empty()) return {};
    return prove(formula, budget, detail, std::move(guards));
}

} // namespace GanakInt::circuit
