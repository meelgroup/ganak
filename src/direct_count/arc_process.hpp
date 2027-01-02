// SPDX-License-Identifier: MIT
#pragma once
#include "circuit/simplify.hpp"
#include <array>
#include <map>
#include <numeric>
#include <set>

// Count a sequence of directed exclusion matrices. Each layer has a
// Boolean occupancy and a persistent mark on every vertex. An occupied
// vertex emits along all its selected arcs, leaving its old position if
// any emit. Every arrival sets a mark. A private button can also set a
// mark at an occupied vertex. All layers share a guard on each loop.
namespace GanakInt::arc_process {
using circuit::Budget;
using circuit::Clause;
using circuit::Clauses;
using circuit::var_of;
using Rows = std::set<Clause>;
using Z = mpz_class;
struct Unsupported {};
inline void require(bool test) {
    if (!test) throw Unsupported{};
}
inline Clause ordered(Clause c) {
    std::sort(c.begin(), c.end());
    return c;
}
// Optional signed wiring for assigning nonuniform prices after the
// very same structural checks used by the unweighted orbit counter.
struct Wiring {
    struct Layer {
        Clause occupied, marks, buttons, arcs;
        int summary;
    };
    Clause controls;
    std::vector<Layer> layer;
    std::map<Clause, Clause> products;
};

struct Process {
    unsigned vertices, steps, goals, unused;
};

// Contract exact signed aliases first, so static controls can be carried
// through the layers by equality chains. Auxiliary ANDs may be separate
// copies or shared. All other clauses must match the reconstructed
// transition relation, including both directions of every state update.
class Decoder {
    struct Frame {
        Clause state;
        Rows terms;
        bool used = false;
    };
    Budget &work;
    unsigned n, m = 0;
    Wiring *wires;
    Rows input, plain;
    std::vector<Frame> frames;
    std::map<Clause, std::vector<unsigned>> by_term;
    std::map<int, std::vector<unsigned>> by_state;
    std::vector<unsigned> incident;
    std::vector<bool> used;

    void claim(int x) {
        require(!used[var_of(x)]);
        used[var_of(x)] = true;
    }
    void take(Clause c) {
        work.charge(c.size() + 1);
        require(plain.erase(ordered(std::move(c))) == 1);
    }
    void effect(const Clause &body, int out) {
        Clause c{out};
        for (int x : body) c.push_back(-x);
        take(std::move(c));
    }
    void decode_ands() {
        std::vector<Clause> others(2 * n + 1);
        std::vector<bool> bad(2 * n + 1);
        for (auto &row : input)
            for (int x : row) {
                unsigned v = int(n) - x;
                if (row.size() != 2) bad[v] = true;
                else others[v].push_back(row[0] + row[1] - x);
            }
        std::map<int, Clause> gates;
        for (int x = -int(n); x <= int(n); ++x) {
            unsigned k = int(n) + x;
            auto &args = others[k];
            if (bad[k] || args.size() < 2 || args.size() > 3) continue;
            Clause reverse{x};
            for (int y : args) reverse.push_back(-y);
            if (!input.count(ordered(reverse))) continue;
            claim(x);
            gates.emplace(x, ordered(args));
        }
        for (auto &[x, body] : gates) {
            if (wires) wires->products[body].push_back(x);
            Clause reverse{x};
            for (int y : body) {
                require(!used[var_of(y)]);
                require(input.erase(ordered({-x, y})) == 1);
                reverse.push_back(-y);
            }
            require(input.erase(ordered(reverse)) == 1);
        }
        for (auto &c : input) {
            Frame frame;
            for (int x : c) {
                if (!used[var_of(x)]) frame.state.push_back(x);
                else {
                    auto it = gates.find(x);
                    require(it != gates.end());
                    frame.terms.insert(it->second);
                }
            }
            if (frame.terms.empty()) {
                plain.insert(c);
                if (c.size() == 2)
                    for (int x : c) ++incident[var_of(x)];
            } else {
                require(frame.state.size() == 2);
                for (auto &t : frame.terms) by_term[t].push_back(unsigned(frames.size()));
                for (int x : frame.state) by_state[x].push_back(unsigned(frames.size()));
                frames.push_back(std::move(frame));
            }
        }
        require(!frames.empty());
    }

    Clause initial() {
        Clause start;
        for (const auto &row : plain) {
            if (row.size() < 3) continue;
            bool clique = true;
            for (unsigned i = 0; clique && i < row.size(); ++i)
                for (unsigned j = 0; j < i; ++j) {
                    work.charge();
                    if (!plain.count(ordered({-row[i], -row[j]}))) {
                        clique = false;
                        break;
                    }
                }
            if (clique) {
                require(start.empty());
                start = row;
            }
        }
        m = unsigned(start.size());
        require(m >= 3 && m <= 30);
        take(start);
        for (unsigned i = 0; i < m; ++i) {
            claim(start[i]);
            for (unsigned j = 0; j < i; ++j) take({-start[i], -start[j]});
        }
        return start;
    }

    Frame &find(const std::vector<unsigned> &ids) {
        Frame *found = nullptr;
        work.charge(ids.size());
        for (auto id : ids)
            if (!frames[id].used) {
                require(!found);
                found = &frames[id];
            }
        require(found);
        found->used = true;
        return *found;
    }

    // The pair of state literals is {old, !next}. A monotone frame
    // also requires old => next, and every event implies next.
    int advance(Frame &f, int &current) {
        int x = f.state[0], y = f.state[1];
        take({-x, -y});
        require(!f.terms.empty());
        auto &body = *f.terms.begin();
        Clause test{-y};
        for (int v : body) test.push_back(-v);
        if (!plain.count(ordered(test))) std::swap(x, y);
        if (current) require(x == current);
        else claim(x);
        claim(y);
        current = -y;
        for (auto &term : f.terms) effect(term, current);
        return x;
    }

  public:
    Decoder(unsigned vars, const Clauses &rows, Budget &b, Wiring *trace = nullptr)
        : work(b), n(vars), wires(trace), incident(n + 1), used(n + 1) {
        std::vector<int> marks(n + 1);
        for (auto c : rows) {
            work.charge(1 + 3 * c.size());
            for (int x : c) require(x && x >= -int(n) && x <= int(n));
            if (circuit::normalize_clause(c, marks, false)) input.insert(ordered(std::move(c)));
        }
    }

    Process read() {
        decode_ands();
        auto occupied = initial();
        Clause marks(m), guard(m * m);
        int any = 0;
        // Two occupancy frames and one mark frame per vertex, plus
        // a running summary of all button events.
        require(frames.size() % (3 * m + 1) == 0);
        unsigned steps = unsigned(frames.size() / (3 * m + 1));
        require(steps >= 2);
        for (unsigned step = 0; step < steps; ++step) {
            work.charge(uint64_t(m) * m * m);
            Clause next(m), arc(m * m);
            std::vector<const Rows *> out, in;
            for (unsigned i = 0; i < m; ++i) {
                auto &leave = find(by_state[-occupied[i]]);
                next[i] = leave.state[0] + leave.state[1] + occupied[i];
                claim(next[i]);
                auto &enter = find(by_state[occupied[i]]);
                require(enter.state == ordered({occupied[i], -next[i]}));
                require(leave.terms.size() == m && enter.terms.size() == m);
                out.push_back(&leave.terms);
                in.push_back(&enter.terms);
            }
            Rows actions;
            Clause before(m), buttons(m);
            for (unsigned j = 0; j < m; ++j) {
                auto &mark = find(by_term[*in[j]->begin()]);
                require(mark.terms.size() == m + 1);
                for (auto &t : *in[j]) require(mark.terms.count(t));
                for (auto &t : mark.terms)
                    if (!in[j]->count(t)) {
                        require(t.size() == 2 && (t[0] == occupied[j] || t[1] == occupied[j]));
                        buttons[j] = t[0] + t[1] - occupied[j];
                        claim(buttons[j]);
                        actions.insert(t);
                    }
                before[j] = advance(mark, marks[j]);
            }
            require(actions.size() == m);
            auto &summary = find(by_term[*actions.begin()]);
            require(summary.terms == actions);
            int prior = advance(summary, any);

            for (unsigned i = 0; i < m; ++i)
                for (unsigned j = 0; j < m; ++j) {
                    unsigned k = i * m + j;
                    for (auto &t : *out[i]) {
                        if (!in[j]->count(t)) continue;
                        require(!arc[k] && t.size() == 3 && std::count(t.begin(), t.end(), occupied[i]));
                        int control = 0;
                        for (int x : t)
                            if (x != occupied[i]) {
                                if (incident[var_of(x)]) arc[k] = x;
                                else control = x;
                            }
                        require(control && arc[k]);
                        claim(arc[k]);
                        if (!step) {
                            guard[k] = control;
                            claim(control);
                            if (i != j) take({control});
                        } else require(control == guard[k]);
                        effect(t, -next[i]);
                        effect(t, next[j]);
                    }
                    require(arc[k]);
                }
            for (unsigned i = 0; i < m; ++i)
                for (unsigned j = 0; j < m; ++j)
                    for (unsigned k = 0; k < m; ++k)
                        if (i != k || i < j)
                            take({-arc[i * m + j], -arc[j * m + k]});
            if (wires) wires->layer.push_back({occupied, before, buttons, arc, prior});
            occupied = std::move(next);
        }
        if (wires) {
            wires->layer.push_back({occupied, marks, {}, {}, any});
            wires->controls = guard;
        }
        for (auto &f : frames) require(f.used);
        unsigned goals = 0;
        for (int x : marks) goals += plain.erase(Clause{x});
        require(plain.empty());
        return {m, steps, goals, unsigned(std::count(used.begin() + 1, used.end(), false))};
    }
};

// Inclusion-exclusion over a set R of requested marks still false at
// the end. Such a vertex may never be entered. Hence only the original
// occupant can be active in R. The remaining vertices are exchangeable
// within each of the two loop-guard classes.
class Orbits {
    unsigned n, side;
    Budget &work;
    std::array<std::array<unsigned long, 31>, 31> choose{};
    std::vector<Z> onto, quiet, memo;
    unsigned index(unsigned a, unsigned b, unsigned c) const {
        return (a * side + b) * side + c;
    }
    void tables() {
        for (unsigned i = 0; i <= n; ++i) {
            choose[i][0] = choose[i][i] = 1;
            for (unsigned j = 1; j < i; ++j)
                choose[i][j] = choose[i - 1][j - 1] + choose[i - 1][j];
        }
        // a departing active vertices choose nonempty neighborhoods.
        // All b new arrivals must be hit. c retained targets are optional.
        for (unsigned a = 0; a <= n; ++a) {
            std::vector<Z> powers(side);
            for (unsigned i = 0; i <= n; ++i)
                mpz_ui_pow_ui(powers[i].get_mpz_t(), (1ul << i) - 1, a);
            for (unsigned b = 0; a + b <= n; ++b)
                for (unsigned c = 0; a + b + c <= n; ++c) {
                    auto &v = onto[index(a, b, c)];
                    for (unsigned i = 0; i <= b; ++i)
                        if ((b - i) & 1) v -= powers[i + c] * choose[b][i];
                        else v += powers[i + c] * choose[b][i];
                }
        }
        // u inactive vertices remain free. Of these, t have empty
        // rows. Each other row may choose a loop or any nonempty
        // subset of the t+d empty rows, i.e. 2^(t+d) possibilities.
        for (unsigned u = 0; u <= n; ++u)
            for (unsigned d = 0; d + u <= n; ++d)
                for (unsigned t = 0; t <= u; ++t)
                    quiet[u * side + d] += Z(choose[u][t]) << ((u - t) * (d + t));
    }

    // A selected loop at an active vertex with true guard would
    // force both polarities of the next occupancy. With a false guard
    // the loop is inert but excludes other incident arcs. anchor=1
    // is a retained vertex in R with false guard, 2 with true guard.
    const Z &coefficient(unsigned active, unsigned r0, unsigned r1, unsigned anchor, unsigned b) {
        auto &v = memo[(index(active, r0, r1) * 3 + anchor) * side + b];
        if (v >= 0) return v;
        v = 0;
        unsigned retained = r0 + r1 + (anchor != 0);
        unsigned free = n - active - b;
        work.charge(2 * (r0 + 1));
        for (unsigned loops = 0; loops <= r0; ++loops) {
            const auto &hit = onto[index(active - retained, b, r0 + r1 - loops)];
            for (unsigned extra = 0; extra <= unsigned(anchor == 1); ++extra) {
                unsigned sinks = retained - loops - extra + b;
                v += hit * quiet[free * side + sinks] * choose[r0][loops];
            }
        }
        return v;
    }
    unsigned state(unsigned x, unsigned y, unsigned a) const {
        return (x * side + y) * 3 + a;
    }
    Z run(unsigned restricted, unsigned m0, unsigned m1, unsigned steps) {
        std::vector<Z> current(3 * side * side), next(current.size());
        // Count initial choices of one occupant and the free loop
        // guards inside R. Other guard assignments are counted outside.
        current[state(1, 0, 0)] = Z(m0) << restricted;
        current[state(0, 1, 0)] = Z(m1) << restricted;
        if (restricted)
            current[state(0, 0, 1)] = current[state(0, 0, 2)] = Z(restricted) << (restricted - 1);
        for (unsigned t = 0; t < steps; ++t) {
            work.charge(current.size());
            std::fill(next.begin(), next.end(), 0);
            for (unsigned x = 0; x <= m0; ++x)
                for (unsigned y = 0; y <= m1; ++y)
                    for (unsigned a = 0; a <= 2; ++a) {
                        auto &v = current[state(x, y, a)];
                        if (v == 0) continue;
                        const unsigned active = x + y + (a != 0);
                        // Only the active vertex in R has its private
                        // button forced false. Every other bit is free.
                        v <<= n - (a != 0);
                        work.charge(uint64_t(x + 1) * (y + 1) * (1 + (a != 0)) *
                                    (m0 - x + 1) * (m1 - y + 1));
                        for (unsigned r0 = 0; r0 <= x; ++r0)
                            for (unsigned r1 = 0; r1 <= y; ++r1)
                                for (unsigned keep = 0; keep <= unsigned(a != 0); ++keep)
                                    for (unsigned b0 = 0; b0 <= m0 - x; ++b0)
                                        for (unsigned b1 = 0; b1 <= m1 - y; ++b1) {
                                            const auto &w = coefficient(active, r0, r1, keep * a, b0 + b1);
                                            if (w == 0) continue;
                                            auto ways = choose[x][r0] * choose[y][r1] *
                                                        choose[m0 - x][b0] * choose[m1 - y][b1];
                                            next[state(r0 + b0, r1 + b1, keep * a)] += v * w * ways;
                                        }
                    }
            current.swap(next);
        }
        return std::accumulate(current.begin(), current.end(), Z(0));
    }

  public:
    Orbits(unsigned count, Budget &b) : n(count), side(count + 1), work(b) {}
    Z solve(const Process &p) {
        require(n >= 3 && n <= 30 && p.goals <= n);
        unsigned volume = side * side * side;
        work.charge(uint64_t(volume) * side * 5);
        // Three anchor states, four population indices. Each entry
        // covers one layer with at most n^2 binary arc decisions.
        memo.assign(3 * volume * side, -1);
        quiet.resize(side * side);
        onto.resize(volume);
        tables();
        Z answer = 0;
        for (unsigned r = 0; r <= p.goals; ++r) {
            Z subtotal = 0;
            for (unsigned g = 0; g <= n - r; ++g)
                subtotal += run(r, g, n - r - g, p.steps) * choose[n - r][g];
            // Marks outside R may start at either value. The running
            // summary has two initial values and no terminal constraint.
            subtotal *= choose[p.goals][r];
            subtotal <<= n - r + 1;
            if (r & 1) answer -= subtotal;
            else answer += subtotal;
        }
        answer <<= p.unused;
        return answer;
    }
};

inline std::optional<Z> count(unsigned n, const Clauses &rows, Budget &budget) try {
    if (!circuit::within_limits(n, rows)) return {};
    unsigned wide = 0, binary = 0, ternary = 0, four = 0, longest = 0;
    std::array<unsigned, 34> widths{};
    for (auto &row : rows) {
        budget.charge();
        if (row.size() >= widths.size()) return {};
        ++widths[row.size()];
        longest = std::max(longest, unsigned(row.size()));
        wide += row.size() >= 5;
        binary += row.size() == 2;
        ternary += row.size() == 3;
        four += row.size() == 4;
    }
    // A single layer has at least 3*3+1 state frames, nine guarded
    // arc products and three two-input button products.
    if (wide < 10 || four < 9 || ternary < 3 || binary < 21) return {};
    // With m vertices, the two occupancy frame clauses and the
    // summary have m+2 literals. The mark frames have m+3.
    if (longest < 6 || widths[longest] < 2 * (longest - 3) ||
        widths[longest - 1] < 2 * (2 * (longest - 3) + 1)) return {};
    auto view = circuit::coalesce_aliases(n, rows, budget);
    auto p = view ? Decoder(view->n, view->clauses, budget).read()
                  : Decoder(n, rows, budget).read();
    return Orbits(p.vertices, budget).solve(p);
} catch (const Unsupported &) {
    return {};
} catch (const circuit::OutOfBudget &) {
    return {};
}
} // namespace GanakInt::arc_process
