// SPDX-License-Identifier: MIT
// Backend for check_arc_prices.py. No solver code or numbering
// heuristics. The Python frontend verifies the complete canonical CNF.
#include <gmpxx.h>
#include <array>
#include <bit>
#include <iostream>
#include <map>
#include <vector>

using namespace std;
using Z = mpz_class;
using Bit = array<Z, 2>;
using Choice = array<Bit, 4>;
int n, steps, size_, all;
struct Layer {
    vector<Bit> v, h, x;
    Bit flag;
    vector<Choice> button, arc;
    Z state(int o, int marks, int g) const {
        Z w = flag[g];
        for (int i = 0; i < n; ++i) {
            w *= v[i][marks >> i & 1];
            w *= x[i][o >> i & 1];
        }
        return w;
    }
};
vector<Layer> layer;
vector<Bit> control;

Bit read() {
    Bit a;
    if (!(cin >> a[0] >> a[1])) throw 1;
    return a;
}
Z event(const Choice &v, bool selected, bool effective, int outputs = 3) {
    Z w = v[0][selected];
    for (int i = 1; i <= outputs; ++i) w *= v[i][effective];
    return w;
}
template<class F> void each(int allowed, F f) {
    int t = 0;
    do {
        f(t);
        t = (t - allowed) & allowed;
    } while (t);
}

// For short histories, independently evaluate the final transition
// by conditioning on each exact set S of empty graph rows. Restrict
// external hits to Y within S, polynomially sum each row, and invert
// the subset transform on Y to obtain exact external hit sets.
struct Graph {
    vector<Z> empty, loop;
    vector<vector<Z>> dormant, emitting;
    Graph(const Layer &l) : empty(n), loop(n), dormant(n), emitting(n) {
        for (int i = 0; i < n; ++i) {
            int b = 1 << i;
            empty[i] = loop[i] = 1;
            dormant[i].resize(size_);
            emitting[i].resize(size_);
            for (int j = 0; j < n; ++j) {
                empty[i] *= event(l.arc[i*n+j], false, false);
                loop[i] *= event(l.arc[i*n+j], i == j, false);
            }
            each(all ^ b, [&](int s) {
                Z on = 1, off = 1;
                for (int j = 0; j < n; ++j) {
                    const auto &c = l.arc[i*n+j];
                    Z x = event(c, false, false), y = x;
                    if ((s >> j) & 1) {
                        x += event(c, true, true);
                        y += event(c, true, false);
                    }
                    on *= x;
                    off *= y;
                }
                dormant[i][s] = off - empty[i] + loop[i];
                emitting[i][s] = on - empty[i];
            });
        }
    }

    vector<Z> finish(int o, int forced) const {
        const auto &x = layer[2].x;
        vector<Z> sum(size_), partial(size_);
        vector<Z> guard(n);
        for (int i = 0; i < n; ++i) {
            guard[i] = control[i][0];
            if (!(forced >> i & 1)) guard[i] += control[i][1];
        }
        for (int s = 0; s < size_; ++s) {
            Z common = 1;
            for (int i = 0; i < n; ++i) {
                if (!(o >> i & 1)) {
                    common *= (s >> i & 1) ? empty[i] : dormant[i][s];
                    common *= guard[i];
                } else if (s >> i & 1) common *= empty[i] * x[i][1] * guard[i];
            }
            int available = s & ~o;
            each(available, [&](int y) {
                Z a = common;
                for (int i = 0; i < n; ++i)
                    if ((o & ~s) >> i & 1)
                        a *= loop[i] * x[i][1] * control[i][0]
                           + emitting[i][s & (o | y)] * x[i][0] * guard[i];
                partial[y] = a;
            });
            for (int i = 1; i < size_; i *= 2)
                if (available & i)
                    each(available ^ i, [&](int y) { partial[y | i] -= partial[y]; });
            each(available, [&](int y) { sum[y] += partial[y]; });
        }
        each(all ^ o, [&](int y) {
            for (int i = 0; i < n; ++i)
                if (!(o >> i & 1)) sum[y] *= x[i][y >> i & 1];
        });
        return sum;
    }

    // One labelled initial source. Enumerate its nonloop destinations
    // directly. Its loop, if present, fixes the corresponding guard.
    vector<Bit> start(int i) const {
        vector<Bit> prefix(size_);
        int o = 1 << i;
        vector<Z> choose(size_, 1);
        each(all ^ o, [&](int y) {
            for (int j = 0; j < n; ++j)
                choose[y] *= event(layer[0].arc[i*n+j], y >> j & 1, y >> j & 1);
        });
        for (int s = 0; s < size_; ++s) {
            Z weight = 1;
            for (int j = 0; j < n; ++j)
                if (i != j) weight *= (s >> j & 1) ? empty[j] : dormant[j][s];
            if (s & o) prefix[o][0] += weight * empty[i];
            else {
                prefix[o][1] += weight * loop[i];
                each(s, [&](int y) {
                    if (y) prefix[y][0] += weight * choose[y];
                });
            }
        }
        return prefix;
    }
};

// Independently sum every initial mark, flag and private action.
// A source retained in both steps is the only occupant. Otherwise
// every middle occupant already has a mark and later arrivals to
// such occupied vertices cannot change a bit.
Z non_graph(int start, int middle, int dest) {
    Z total = 0;
    for (int flags = 0; flags < 8; ++flags) {
        int f[3] = {flags & 1, flags >> 1 & 1, flags >> 2 & 1};
        if (f[0] > f[1] || f[1] > f[2]) continue;
        Z w = 1;
        for (int t = 0; t < 3; ++t) w *= layer[t].flag[f[t]];
        // Truth-table convolution of OR across vertices.
        array<Z, 4> d{w, 0, 0, 0};
        for (int i = 0; i < n; ++i) {
            array<Z, 4> a{}, b{};
            bool x = start >> i & 1, y = middle >> i & 1;
            Z fixed = layer[0].x[i][x] * layer[1].x[i][y];
            for (int u : {0, 1})
                for (int v : {0, 1}) {
                    Z z = fixed * event(layer[0].button[i], u, u && x, 2)
                                * event(layer[1].button[i], v, v && y, 2);
                    for (int m : {0, 1}) {
                        bool q = m || (u && x) || (y && !x);
                        bool r = q || (v && y) || (dest >> i & 1);
                        a[(u && x) + 2 * (v && y)] += z * layer[0].v[i][m] *
                            layer[1].v[i][q] * layer[2].v[i][r];
                    }
                }
            for (int j = 0; j < 4; ++j)
                for (int k = 0; k < 4; ++k)
                    if (a[k] != 0 && d[j] != 0) b[j | k] += d[j] * a[k];
            d.swap(b);
        }
        for (int j = 0; j < 4; ++j)
            if ((f[0] | (j & 1)) == f[1] && (f[1] | (j >> 1)) == f[2]) total += d[j];
    }
    return total;
}

Z short_case() {
    Graph first(layer[0]), last(layer[1]);
    vector<vector<Bit>> prefix;
    for (int i = 0; i < n; ++i) prefix.push_back(first.start(i));
    Z total = 0;
    for (int o = 1; o < size_; ++o) {
        auto z = last.finish(o, 0);
        auto fix = has_single_bit(unsigned(o)) ? last.finish(o, o) : vector<Z>(size_);
        each(all ^ o, [&](int y) {
            for (int i = 0; i < n; ++i) {
                Z w = prefix[i][o][0] * z[y] + prefix[i][o][1] * fix[y];
                if (w != 0) total += w * non_graph(1 << i, o, y);
            }
        });
    }
    return total;
}

// Longer histories use a different check. Enumerate individual
// graphs, and walk the entire labelled automaton backwards. The
// transfer remembers the full set of received arcs' destinations.
struct Edge {
    int loops, to, received;
    Z w;
};
struct Transition {
    vector<Edge> edges;
    vector<Z> action;
    Transition(const Layer &l, int o) : action(size_) {
        for (int a = 0; a < size_; ++a) {
            Z z = 1;
            for (int i = 0; i < n; ++i)
                z *= event(l.button[i], a >> i & 1, (a & o) >> i & 1, 2);
            action[a & o] += z;
        }
        vector<vector<Z>> row(n, vector<Z>(size_));
        for (int i = 0; i < n; ++i) {
            for (int y = 0; y < size_; ++y) {
                row[i][y] = 1;
                for (int j = 0; j < n; ++j) {
                    bool bit = y >> j & 1;
                    row[i][y] *= event(l.arc[i*n+j], bit, bit && i != j && (o >> i & 1));
                }
            }
        }
        map<array<int, 3>, Z> aggregate;
        for (int s = 0; s < size_; ++s) {
            auto visit = [&](auto &recurse, int i, int keeps, int incoming, const Z &w) -> void {
                if (i == n) {
                    aggregate[{keeps, (o & s) | keeps | incoming, incoming}] += w;
                    return;
                }
                int bit = 1 << i;
                if (s & bit) recurse(recurse, i + 1, keeps, incoming, w * row[i][0]);
                else {
                    recurse(recurse, i + 1, keeps | (o & bit), incoming, w * row[i][bit]);
                    each(s, [&](int y) {
                        if (y) recurse(recurse, i + 1, keeps, incoming | (o & bit ? y : 0), w * row[i][y]);
                    });
                }
            };
            visit(visit, 0, 0, 0, 1);
        }
        for (auto &[key, w] : aggregate) edges.push_back({key[0], key[1], key[2], w});
    }
};

Z long_case() {
    vector<vector<Transition>> moves(steps);
    for (int t = 0; t < steps; ++t)
        for (int o = 0; o < size_; ++o) moves[t].emplace_back(layer[t], o);
    Z total = 0;
    for (int guard = 0; guard < size_; ++guard) {
        vector<Bit> after(size_ * size_);
        for (int o = 1; o < size_; ++o)
            for (int v = 0; v < size_; ++v)
                for (int g : {0, 1}) after[o * size_ + v][g] = layer.back().state(o, v, g);
        for (int t = steps - 1; t >= 0; --t) {
            vector<Bit> before(size_ * size_);
            for (int o = 1; o < size_; ++o) {
                const auto &tr = moves[t][o];
                vector<Bit> inner(size_);
                for (auto &e : tr.edges) {
                    if (guard & e.loops) continue;
                    for (int v = 0; v < size_; ++v) {
                        if (popcount(unsigned(o & ~v)) > 1) continue;
                        const auto &future = after[e.to * size_ + (v | e.received)];
                        for (int g : {0, 1}) inner[v][g] += e.w * future[g];
                    }
                }
                for (int v = 0; v < size_; ++v) {
                    if (popcount(unsigned(o & ~v)) > 1) continue;
                    auto &p = before[o * size_ + v];
                    each(o, [&](int a) {
                        for (int g : {0, 1}) p[g] += tr.action[a] * inner[v | a][g || a];
                    });
                    for (int g : {0, 1}) p[g] *= layer[t].state(o, v, g);
                }
            }
            before.swap(after);
        }
        Z sum = 0;
        for (int o = 1; o < size_; o *= 2)
            for (int v = 0; v < size_; ++v)
                for (int g : {0, 1}) sum += after[o * size_ + v][g];
        for (int i = 0; i < n; ++i) sum *= control[i][guard >> i & 1];
        total += sum;
    }
    return total;
}

int main() {
    if (!(cin >> n >> steps) || n < 3 || n > (steps == 2 ? 10 : 6) || steps < 2 || steps > 16)
        return 2;
    size_ = 1 << n;
    all = size_ - 1;
    layer.resize(steps + 1);
    control.assign(n, {1, 1});
    Z fixed = 1;
    for (int t = 0; t <= steps; ++t) {
        auto &l = layer[t];
        for (int i = 0; i < n; ++i) l.v.push_back(read());
        for (int i = 0; i < n*n; ++i) {
            auto p = read();
            if (i / n == i % n) {
                for (int h : {0, 1}) control[i / n][h] *= p[h];
            } else fixed *= p[1];
        }
        for (int i = 0; i < n; ++i) l.x.push_back(read());
        l.flag = read();
        if (t == steps) break;
        for (int i = 0; i < n; ++i) {
            l.button.push_back({read(), read(), read(), {}});
            for (int j = 0; j < n; ++j) l.arc.push_back({read(), read(), read(), read()});
        }
    }
    cout << fixed * (steps == 2 ? short_case() : long_case()) << '\n';
}
