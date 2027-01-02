// SPDX-License-Identifier: MIT
#pragma once
#include "arc_process.hpp"
#include "arc_conflicts.hpp"
#include <bit>

// Nonuniform prices destroy symmetry among vertices. For small labelled
// layers we can sum the arc choices before transferring state weights.
namespace GanakInt::arc_prices {
using namespace arc_process;
using arc_conflicts::Price;
using Pair = std::array<Z, 2>;
using Mask = unsigned;
struct Cell {
    Z off, silent, active;
};
struct Layer {
    std::vector<Pair> occupied, marked;
    Pair summary;
    std::vector<Cell> arcs, buttons;
};
struct Network {
    unsigned n = 0, all = 0, steps = 0;
    Z scalar = 1, denominator = 1;
    std::vector<Pair> loops;
    std::vector<Layer> layers;
    Budget &work;

    // Signed equality classes need both prices, including the prices
    // of duplicate wires. Joining opposite literals reverses a pair.
    explicit Network(Budget &b) : work(b) {}
    void read(unsigned vars, const Clauses &rows, const std::vector<Price> &prices) {
        require(prices.size() == vars + 1);
        circuit::DisjointSets sets(2 * vars + 1);
        auto id = [&](int x) { return x + int(vars); };
        Rows binary;
        for (const auto &c : rows) {
            work.charge(c.size() + 1);
            for (int x : c) require(x && x >= -int(vars) && x <= int(vars));
            if (c.size() == 2) {
                int x = c[0], y = c[1];
                if (binary.count(ordered({-x, -y}))) {
                    sets.join(id(x), id(-y));
                    sets.join(id(-x), id(y));
                }
                binary.insert(ordered(c));
            }
        }
        Clause new_id(2 * vars + 1);
        std::vector<Pair> w(1);
        for (int i = 1; i <= int(vars); ++i) {
            auto a = sets.find(id(i)), b = sets.find(id(-i));
            require(a != b);
            if (!new_id[a]) {
                new_id[a] = int(w.size());
                new_id[b] = -new_id[a];
                w.push_back({1, 1});
            }
            const auto &p = prices[i];
            for (auto &q : p)
                require(q > 0 && mpz_sizeinbase(q.get_den_mpz_t(), 2) <= 64 &&
                        mpz_sizeinbase(q.get_num_mpz_t(), 2) <= 64);
            Z d;
            mpz_lcm(d.get_mpz_t(), p[0].get_den_mpz_t(), p[1].get_den_mpz_t());
            for (unsigned j = 0; j < 2; ++j)
                w[var_of(new_id[a])][j ^ (new_id[a] < 0)] *= d / p[j].get_den() * p[j].get_num();
            denominator *= d;
        }
        Clauses reduced = rows;
        for (auto &c : reduced)
            for (int &x : c) x = new_id[sets.find(id(x))];
        Wiring net;
        auto p = Decoder(unsigned(w.size() - 1), reduced, work, &net).read();
        n = p.vertices;
        steps = p.steps;
        require(!p.goals && n <= 10);
        all = (1u << n) - 1;
        std::vector<bool> used(w.size());
        auto read_price = [&](int x) {
            require(!used[var_of(x)]);
            used[var_of(x)] = true;
            auto pair = w[var_of(x)];
            if (x < 0) std::swap(pair[0], pair[1]);
            return pair;
        };
        auto event = [&](int choice, Clause inputs) {
            auto pair = read_price(choice);
            Cell v{pair[0], pair[1], pair[1]};
            auto it = net.products.find(ordered(std::move(inputs)));
            require(it != net.products.end());
            for (int wire : it->second) {
                auto aux = read_price(wire);
                v.off *= aux[0];
                v.silent *= aux[0];
                v.active *= aux[1];
            }
            return v;
        };
        for (unsigned i = 0; i < n * n; ++i) {
            auto pair = read_price(net.controls[i]);
            if (i % n == i / n) loops.push_back(pair);
            else scalar *= pair[1];
        }
        for (auto &z : net.layer) {
            auto &layer = layers.emplace_back();
            for (int x : z.occupied) layer.occupied.push_back(read_price(x));
            for (int x : z.marks) layer.marked.push_back(read_price(x));
            layer.summary = read_price(z.summary);
            for (unsigned i = 0; i < z.buttons.size(); ++i)
                layer.buttons.push_back(event(z.buttons[i], {z.occupied[i], z.buttons[i]}));
            for (unsigned j = 0; j < z.arcs.size(); ++j)
                layer.arcs.push_back(event(z.arcs[j], {z.occupied[j / n], z.arcs[j], net.controls[j]}));
        }
        // Unused gate definitions would have a price determined by
        // their body. Never treat those variables as free.
        for (auto &[args, wires] : net.products)
            for (int x : wires) require(used[var_of(x)]);
        size_t bits = 0;
        for (unsigned x = 1; x < w.size(); ++x) {
            if (!used[x]) scalar *= w[x][0] + w[x][1];
            bits += 1 + std::max(mpz_sizeinbase(w[x][0].get_mpz_t(), 2),
                                 mpz_sizeinbase(w[x][1].get_mpz_t(), 2));
        }
        // Bound storage for a dense transfer or for disjoint-subset
        // tables, including GMP limbs. Higher precision declines.
        require(bits <= 8192);
    }
};

inline Z product(const std::vector<Pair> &p, Mask m) {
    Z v = 1;
    for (unsigned i = 0; i < p.size(); ++i) v *= p[i][(m >> i) & 1];
    return v;
}

template<class F> void subsets(Mask s, F f) {
    Mask m = s;
    for (;;) {
        f(m);
        if (!m) break;
        m = (m - 1) & s;
    }
}

// For occupied vertices, split their arcs into emitting rows D,
// silent loops P and empty rows R. Newly entered vertices B and R
// are available sinks. Rows D must cover B but need not cover R.
class Matrix {
    unsigned n, all, size;
    Budget &work;
    std::vector<Z> empty, loop, inactive, mandatory;
    std::vector<bool> ready;

    // Index three disjoint sets with two bits per vertex. Subtract
    // assignments missing one mandatory destination at a time.
    const Z &cover(Mask d, Mask b, Mask r) {
        unsigned idx = (d | b) * size + (b | r);
        auto &v = mandatory[idx];
        if (!ready[idx]) {
            work.charge();
            ready[idx] = true;
            Mask bit = b & -b;
            require(bit);
            v = cover(d, b ^ bit, r | bit) - cover(d, b ^ bit, r);
        }
        return v;
    }
  public:
    Matrix(Network &g, unsigned t)
        : n(g.n), all(g.all), size(all + 1), work(g.work), empty(size), loop(size),
          inactive(size * size), mandatory(size * size), ready(size * size) {
        work.charge(uint64_t(size) * (size * 4 + n * n));
        const auto &price = g.layers[t].arcs;
        std::vector<Z> emit(n * size), idle(n * size);
        empty[0] = loop[0] = 1;
        for (unsigned i = 0; i < n; ++i) {
            Z q = 1, l = 1;
            for (unsigned j = 0; j < n; ++j) {
                auto &e = price[i * n + j];
                q *= e.off;
                l *= i == j ? e.silent : e.off;
            }
            unsigned bit = 1u << i;
            for (Mask s = 0; s < bit; ++s) {
                empty[s | bit] = empty[s] * q;
                loop[s | bit] = loop[s] * l;
            }
            subsets(all ^ bit, [&](Mask s) {
                Z a = 1, b = 1;
                for (unsigned j = 0; j < n; ++j) {
                    auto &e = price[i * n + j];
                    if (s >> j & 1) {
                        a *= e.off + e.active;
                        b *= e.off + e.silent;
                    } else {
                        a *= e.off;
                        b *= e.off;
                    }
                }
                emit[i * size + s] = a - q;
                idle[i * size + s] = b - q + l;
            });
        }
        for (Mask d = 0; d < size; ++d)
            subsets(all ^ d, [&](Mask r) {
                unsigned k = d * size + r;
                ready[k] = true;
                mandatory[k] = 1;
                for (Mask z = d; z; z &= z - 1)
                    mandatory[k] *= emit[std::countr_zero(z) * size + r];
                // Remaining inactive vertices jointly choose which
                // of their rows are empty. The others have an inert
                // loop or a nonempty set of arcs to available sinks.
                subsets(d, [&](Mask blank) {
                    Mask rest = d ^ blank;
                    work.charge(1 + std::popcount(rest));
                    Z w = empty[blank];
                    for (Mask z = rest; z; z &= z - 1)
                        w *= idle[std::countr_zero(z) * size + (r | blank)];
                    inactive[k] += w;
                });
            });
    }

    template<class F> void visit(Mask o, F add) {
        subsets(o, [&](Mask d) {
            subsets(o ^ d, [&](Mask p) {
                Mask r = o ^ d ^ p;
                subsets(all ^ o, [&](Mask b) {
                    work.charge();
                    if (!d && b) return;
                    auto &hit = cover(d, b, r);
                    if (hit == 0) return;
                    Mask sinks = r | b, other = all ^ (o | b);
                    Z common = loop[p] * empty[sinks] * inactive[other * size + sinks];
                    add(p, r, b, d, common, hit);
                });
            });
        });
    }
    const Z &miss(Mask d, Mask b, Mask r) { return cover(d, b, r); }
};

struct Buttons {
    Z none = 1, any = 1, marked = 0;
    Buttons(const Layer &layer, Mask o, Mask anchor = 0) {
        Z miss = 1;
        for (unsigned i = 0; i < layer.buttons.size(); ++i) {
            auto &x = layer.buttons[i];
            if (o >> i & 1) {
                none *= x.off;
                any *= x.off + x.active;
                if (anchor >> i & 1) miss *= x.off;
                else miss *= x.off + x.active;
            } else {
                none *= x.off + x.silent;
                any *= x.off + x.silent;
                miss *= x.off + x.silent;
            }
        }
        marked = any - miss;
        any = miss - none;
    }
};

// A two-step path starts with one occupied vertex. At the middle
// boundary either that vertex remains alone or all occupants have
// just arrived and hence already have their marks. This allows both
// mark histories and static loop guards to be summed analytically.
inline Z two_steps(Network &g) {
    const auto &l = g.layers;
    unsigned n = g.n, size = g.all + 1;
    g.work.charge(uint64_t(size) * size * (n + 4));
    std::vector<Z> loops(size), final(size), mass(size * size), fixed(size * size);
    for (Mask p = 0; p < size; ++p) {
        final[p] = product(l[2].occupied, p);
        loops[p] = 1;
        for (unsigned i = 0; i < n; ++i) {
            Z v = g.loops[i][0];
            if (!(p >> i & 1)) v += g.loops[i][1];
            loops[p] *= v;
        }
    }
    {
        Matrix last(g, 1);
        for (Mask o = 1; o < size; ++o)
            last.visit(o, [&](Mask p, Mask r, Mask b, Mask, const Z &a, const Z &h) {
                unsigned k = o * size + b;
                Z w = a * h * final[p | r | b];
                mass[k] += w * loops[p];
                if (std::has_single_bit(o)) fixed[k] += w * loops[p | o];
            });
    }
    Z summary[2][2];
    for (unsigned a : {0, 1})
        for (unsigned b : {0, 1})
            for (unsigned v : {0, 1})
                summary[a][b] += l[0].summary[v] * l[1].summary[v | a] * l[2].summary[v | a | b];
    std::vector<Z> marks(size * size);
    subsets(g.all, [&](Mask a) {
        subsets(g.all ^ a, [&](Mask b) {
            Z &m = marks[a * size + b];
            m = 1;
            for (unsigned i = 0; i < n; ++i) {
                Z q = 0;
                for (unsigned v : {0, 1})
                    q += l[0].marked[i][v] * l[1].marked[i][v | (a >> i & 1)] *
                         l[2].marked[i][v | ((a | b) >> i & 1)];
                m *= q;
            }
        });
    });
    Matrix first(g, 0);
    Z result = 0;
    for (Mask start = 1; start < size; start <<= 1) {
        Buttons u(l[0], start);
        first.visit(start, [&](Mask p, Mask r, Mask b, Mask, const Z &a, const Z &h) {
            Mask o = p | r | b;
            Buttons v(l[1], o);
            Z prefix = a * h * product(l[0].occupied, start) * product(l[1].occupied, o);
            for (unsigned x : {0, 1})
                for (unsigned y : {0, 1}) {
                    Z w = prefix * (x ? u.any : u.none) * (y ? v.any : v.none) * summary[x][y];
                    Mask hit = b | (x ? start : 0);
                    Z sum = 0;
                    subsets(g.all ^ o, [&](Mask dest) {
                        g.work.charge();
                        auto &part = (p ? fixed : mass)[o * size + dest];
                        Mask more = (dest | (y && !b ? start : 0)) & ~hit;
                        sum += part * marks[hit * size + more];
                    });
                    result += sum * w;
                }
        });
    }
    return result;
}

struct Event {
    Mask disabled, next;
    Z total;
    std::vector<Z> enters;
};
inline Z histories(Network &g) {
    const unsigned size = g.all + 1;
    // At most (3+n)*3^(n-1) boundary states per summary value:
    // each occupied vertex except possibly the initial one must
    // have been marked upon arrival. Sum over 2^n static guards
    // and 2^n next occupancies, precharging the dense transfer.
    uint64_t bound = uint64_t(g.steps) * (g.n + 3);
    for (unsigned i = 0; i < g.n; ++i) bound *= 12;
    g.work.charge(bound);
    require(g.n <= 6 && g.steps <= 16);
    std::vector<std::vector<Event>> events(g.steps * size);
    std::vector<Z> state((g.steps + 1) * size), mark(state.size());
    for (unsigned t = 0; t <= g.steps; ++t) {
        for (Mask m = 0; m < size; ++m) {
            state[t * size + m] = product(g.layers[t].occupied, m);
            mark[t * size + m] = product(g.layers[t].marked, m);
        }
        if (t == g.steps) break;
        Matrix graph(g, t);
        for (Mask o = 1; o < size; ++o)
            graph.visit(o, [&](Mask p, Mask r, Mask b, Mask d, const Z &a, const Z &h) {
                auto &e = events[t * size + o].emplace_back();
                e.disabled = p;
                e.next = p | r | b;
                e.total = a * h;
                e.enters.resize(g.n);
                for (Mask z = r; z; z &= z - 1)
                    e.enters[std::countr_zero(z)] = a * (h - graph.miss(d, b, r ^ (z & -z)));
            });
    }
    Z answer = 0;
    for (Mask enabled = 0; enabled < size; ++enabled) {
        std::vector<Pair> dp(size * size);
        for (Mask o = 1; o < size; o <<= 1)
            for (Mask v = 0; v < size; ++v)
                for (unsigned s : {0, 1})
                    dp[o * size + v][s] = state[o] * mark[v] * g.layers.front().summary[s];
        for (unsigned t = 0; t < g.steps; ++t) {
            std::vector<Pair> next(size * size);
            for (Mask o = 1; o < size; ++o) {
                std::vector<Z> total(size), hit(size * g.n);
                for (auto &e : events[t * size + o]) {
                    if (enabled & e.disabled) continue;
                    total[e.next] += e.total;
                    for (Mask z = o & e.next; z; z &= z - 1) {
                        unsigned i = std::countr_zero(z);
                        hit[i * size + e.next] += e.enters[i];
                    }
                }
                std::vector<Pair> mid(size);
                std::vector<Buttons> button;
                button.emplace_back(g.layers[t], o);
                for (Mask a = 1; a < size; a <<= 1) button.emplace_back(g.layers[t], o, a);
                for (Mask v = 0; v < size; ++v) {
                    auto &w = dp[o * size + v];
                    if (w[0] == 0 && w[1] == 0) continue;
                    Mask anchor = o & ~v;
                    require(!anchor || std::has_single_bit(anchor));
                    auto &actions = button[std::bit_width(anchor)];
                    mid[v][0] += w[0] * actions.none;
                    Z both = w[0] + w[1];
                    mid[v][1] += w[1] * actions.none + both * actions.any;
                    mid[v | anchor][1] += both * actions.marked;
                }
                for (Mask v = 0; v < size; ++v) {
                    if (mid[v][0] == 0 && mid[v][1] == 0) continue;
                    Mask anchor = o & ~v;
                    for (Mask dst = 1; dst < size; ++dst) {
                        if (total[dst] == 0) continue;
                        Mask updated = v | (dst & ~o);
                        auto &out = next[dst * size + updated];
                        if (anchor & dst) {
                            auto &yes = hit[std::countr_zero(anchor) * size + dst];
                            auto &extra = next[dst * size + (updated | anchor)];
                            Z no = total[dst] - yes;
                            for (unsigned s : {0, 1}) {
                                out[s] += mid[v][s] * no;
                                extra[s] += mid[v][s] * yes;
                            }
                        } else {
                            for (unsigned s : {0, 1}) out[s] += mid[v][s] * total[dst];
                        }
                    }
                }
            }
            dp.swap(next);
            for (Mask o = 1; o < size; ++o)
                for (Mask v = 0; v < size; ++v)
                    for (unsigned s : {0, 1})
                        dp[o * size + v][s] *= state[(t + 1) * size + o] *
                            mark[(t + 1) * size + v] * g.layers[t + 1].summary[s];
        }
        Z sum = 0;
        for (auto &x : dp) sum += x[0] + x[1];
        answer += sum * product(g.loops, enabled);
    }
    return answer;
}

inline bool candidate(unsigned vars, const Clauses &rows) {
    if (vars > 8192 || !circuit::within_limits(vars, rows)) return false;
    std::array<unsigned, 14> widths{};
    unsigned longest = 0;
    for (auto &c : rows) {
        if (c.size() >= widths.size()) return false;
        ++widths[c.size()];
        longest = std::max(longest, unsigned(c.size()));
    }
    if (longest < 6) return false;
    unsigned n = longest - 3;
    return widths[longest] >= 2 * n && widths[longest - 1] >= 2 * (2 * n + 1) &&
           (n <= 6 || widths[longest] == 2 * n);
}

inline std::optional<mpq_class> count(unsigned n, const Clauses &rows, const std::vector<Price> &prices,
                                      Budget &budget) try {
    budget.charge(rows.size());
    if (!candidate(n, rows)) return {};
    Network g(budget);
    g.read(n, rows, prices);
    Z sum = g.steps == 2 ? two_steps(g) : histories(g);
    mpq_class answer(sum * g.scalar, g.denominator);
    answer.canonicalize();
    return answer;
} catch (const Unsupported &) {
    return {};
} catch (const circuit::OutOfBudget &) {
    return {};
}
} // namespace GanakInt::arc_prices
