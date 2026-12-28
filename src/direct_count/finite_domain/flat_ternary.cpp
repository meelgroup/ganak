// SPDX-License-Identifier: MIT
#include "flat_ternary.hpp"

#include <algorithm>
#include <bit>
#include <bitset>
#include <cstdlib>
#include <numeric>
#include <set>
#include <sstream>
#include <utility>

namespace GanakInt::finite_domain::flat_ternary {
namespace {
using Word = uint64_t;
using Row = std::array<int, 3>;
using Vars = std::array<int, max_variables>;
using Adj = std::array<Word, 64>;
constexpr Word bit(int i) { return Word{1} << i; }

// Projection from a six-variable assignment to a subset in the same order.
constexpr auto compress = [] {
    std::array<std::array<unsigned char, 64>, 64> table{};
    for (int mask = 1; mask < 64; ++mask)
        for (int x = 0; x < 64; ++x)
            table[mask][x] = (table[mask >> 1][x >> 1] << (mask & 1)) | (x & mask & 1);
    return table;
}();

class Counter {
    circuit::Budget &work;
    bool alternate;
    static constexpr int width = 5;
    // At most six bits per bag, with one summed out in the message.
    int rank[64], order[64];
    mpz_class message[64][32], price[max_variables + 1][2], marginal[max_variables + 1];
    Word decisions = 0, conflicts = 0, tables = 0, cells = 0;

    // Greedy minimum-degree elimination. Preserve in adj[x] exactly the
    // later neighbors of x at the time x was removed. Return any core
    // exceeding the width bound for the next branching decision.
    Word eliminate(int nv, Adj &adj) {
        Word active = bit(nv) - 1;
        Word bucket[6]{};
        auto insert = [&](int v) {
            int d = std::popcount(adj[v]);
            if (d <= width) bucket[d] |= bit(v);
        };
        for (int i = 0; i < nv; ++i) insert(i);
        int next = 0;
        Word size = 0;
        for (;;) {
            int d = 0;
            while (d <= width && !bucket[d]) ++d;
            if (d > width) break;
            int x = std::countr_zero(bucket[d]);
            bucket[d] &= bucket[d] - 1;
            // A change of degree can leave a stale bucket entry.
            if (!(active & bit(x)) || std::popcount(adj[x]) != d) continue;
            active ^= bit(x);
            order[next] = x;
            rank[x] = next++;
            size += bit(d + 1);
            for (Word q = adj[x]; q; q &= q - 1) {
                int y = std::countr_zero(q);
                adj[y] = (adj[y] | adj[x]) & ~(bit(x) | bit(y));
                insert(y);
            }
        }
        work.charge(nv + next);
        if (!active) {
            work.charge(size);
            cells += size;
        }
        return active;
    }

    // One bit per local assignment. The index of a coordinate in a bag is
    // the number of smaller variable IDs present. Restrict clauses at the
    // earliest eliminated variable, whose bag contains all their variables.
    static Word truth(Word bag, int position, int literal) {
        constexpr Word positive[6] = {
            0xaaaaaaaaaaaaaaaaULL, 0xccccccccccccccccULL, 0xf0f0f0f0f0f0f0f0ULL,
            0xff00ff00ff00ff00ULL, 0xffff0000ffff0000ULL, 0xffffffff00000000ULL};
        Word mask = positive[std::popcount(bag & (bit(position) - 1))];
        return literal > 0 ? mask : ~mask;
    }

    void contract(const Vars &vars, int nv, const int *index, const Adj &adj,
                  const Row *rows, int m, mpz_class &out) {
        ++tables;
        Word allowed[64];
        std::fill_n(allowed, nv, ~Word{0});
        for (int i = 0; i < m; ++i) {
            auto [a, b, c] = rows[i];
            int u = index[std::abs(a)] - 1, v = index[std::abs(b)] - 1, z = index[std::abs(c)] - 1;
            int x = rank[u] < rank[v] ? u : v;
            if (c && rank[z] < rank[x]) x = z;
            Word bag = adj[x] | bit(x);
            allowed[x] &= truth(bag, u, a) | truth(bag, v, b) | (c ? truth(bag, z, c) : 0);
        }

        // Send each message to its earliest later neighbor. Fill edges
        // ensure that neighbor's bag contains the complete message scope.
        int head[64], link[64], scope[64];
        std::fill_n(head, nv, -1);
        mpz_class product;
        out = 1;
        for (int j = 0; j < nv; ++j) {
            int x = order[j];
            if (adj[x]) {
                int parent = std::countr_zero(adj[x]);
                for (Word q = adj[x]; q; q &= q - 1) {
                    int y = std::countr_zero(q);
                    if (rank[y] < rank[parent]) parent = y;
                }
                link[x] = head[parent];
                head[parent] = x;
                Word dest = adj[parent] | bit(parent);
                int positions = 0;
                for (Word q = adj[x]; q; q &= q - 1)
                    positions |= 1 << std::popcount(dest & ((q & -q) - 1));
                scope[x] = positions;
            }
            int var = vars[x], length = 1 << std::popcount(adj[x]);
            int pos = std::popcount(adj[x] & (bit(x) - 1));
            int omit = (2 * length - 1) ^ (1 << pos);
            Word valid = allowed[x];
            if (length < 32) valid &= bit(2 * length) - 1;
            const int child = head[x];
            if (child == -1) {
                // With no incoming messages both extensions have known
                // prices. Gather their sum directly from the truth bits.
                const mpz_class zero;
                const mpz_class *lookup[] = {&zero, &price[var][0], &price[var][1], &marginal[var]};
                int skip = 1 << pos, low = skip - 1;
                for (int i = 0; i < length; ++i) {
                    int q = (i & low) | ((i & ~low) << 1);
                    unsigned mask = ((valid >> q) & 1) | (((valid >> (q + skip)) & 1) << 1);
                    message[x][i] = *lookup[mask];
                }
            } else {
                for (int i = 0; i < length; ++i) message[x][i] = 0;
                for (; valid; valid &= valid - 1) {
                    int q = std::countr_zero(valid);
                    auto &sum = message[x][compress[omit][q]];
                    auto &factor = price[var][(q >> pos) & 1];
                    auto &first = message[child][compress[scope[child]][q]];
                    if (link[child] < 0) {
                        mpz_addmul(sum.get_mpz_t(), first.get_mpz_t(), factor.get_mpz_t());
                    } else {
                        product = factor * first;
                        for (int k = link[child]; k >= 0; k = link[k])
                            product *= message[k][compress[scope[k]][q]];
                        sum += product;
                    }
                }
            }
            if (!adj[x]) out *= message[x][0];
        }
    }

    // Bias towards literals with many occurrences and neighbors likely
    // to propagate. Count each partner's opposite occurrences one hop out.
    int choose(const Vars &vars, int nv, Word core, const Row *rows, int m) const {
        constexpr int base = max_variables;
        unsigned freq[2 * base + 1]{}, extra[2 * base + 1]{};
        const int binary = alternate ? 6 : 4;
        for (int i = 0; i < m; ++i)
            for (int a : rows[i])
                if (a) freq[base + a] += rows[i][2] ? 2 : binary;
        for (int i = 0; i < m; ++i) {
            int weight = rows[i][2] ? 2 : binary;
            for (int a : rows[i])
                if (a)
                    for (int b : rows[i])
                        if (b && b != a) extra[base + a] += weight * freq[base - b];
        }
        auto score = [&](int a) { return 16 * freq[base + a] + extra[base + a] / 4; };
        std::pair<unsigned, unsigned> high{};
        int choice = 0;
        for (int i = 0; i < nv; ++i) {
            if (nv < 64 && !(core & bit(i))) continue;
            int x = vars[i];
            auto weight = std::pair{score(x) + score(-x), std::min(score(x), score(-x))};
            if (weight > high || (weight == high && (alternate ? x > choice : x < choice))) {
                choice = x;
                high = weight;
            }
        }
        return choice;
    }

    // At entry the parent contains precisely the variables to be priced
    // here or below. Unit propagation removes the decision, forced bits
    // and possibly some newly free bits. Charge each of those once below.
    void solve(const Vars &parent, int np, const Row *rows, int m, int decision, mpz_class &out) {
        int assigned[max_variables + 1]{};
        assigned[std::abs(decision)] = decision;
        Row reduced[max_rows];
        bool changed;
        do {
            work.charge(m);
            changed = false;
            int used = 0;
            for (int i = 0; i < m; ++i) {
                auto [a, b, c] = rows[i];
                int x = assigned[std::abs(a)], y = assigned[std::abs(b)], z = c ? assigned[std::abs(c)] : -1;
                if (x == a || y == b || z == c) continue;
                int left = (!x) + (!y) + (!z);
                if (!left) {
                    ++conflicts;
                    out = 0;
                    return;
                }
                if (left == 1) {
                    int unit = !x ? a : !y ? b : c;
                    assigned[std::abs(unit)] = unit;
                    changed = true;
                } else {
                    reduced[used++] = {x ? c : a, y ? c : b, left == 3 ? c : 0};
                }
            }
            rows = reduced;
            m = used;
        } while (changed);

        int index[max_variables + 1]{}, nv = 0;
        Vars vars;
        work.charge(m + np);
        for (int i = 0; i < m; ++i)
            for (int x : rows[i]) {
                int v = std::abs(x);
                if (v && !index[v]) {
                    vars[nv] = v;
                    index[v] = ++nv;
                }
            }
        Word core = ~Word{0};
        if (nv < 64) {
            Adj adj{};
            for (int i = 0; i < m; ++i) {
                auto [a, b, c] = rows[i];
                int x = index[std::abs(a)] - 1, y = index[std::abs(b)] - 1;
                adj[x] |= bit(y);
                adj[y] |= bit(x);
                if (c) {
                    int z = index[std::abs(c)] - 1;
                    adj[x] |= bit(z);
                    adj[y] |= bit(z);
                    adj[z] |= bit(x) | bit(y);
                }
            }
            core = eliminate(nv, adj);
            if (!core) contract(vars, nv, index, adj, rows, m, out);
        }
        if (core) {
            ++decisions;
            work.charge(m);
            int x = choose(vars, nv, core, rows, m);
            solve(vars, nv, rows, m, x, out);
            mpz_class other;
            solve(vars, nv, rows, m, -x, other);
            out += other;
        }
        for (int j = 0; j < np; ++j) {
            int v = parent[j];
            if (!index[v]) out *= assigned[v] ? price[v][assigned[v] > 0] : marginal[v];
        }
    }

    // A small-width root order is a sign that ordinary counting
    // should cope. In particular, avoid branching on a large, narrow
    // strip before it fits into the single-word residual representation.
    static bool narrow(const std::set<Row> &triples, int n) {
        std::bitset<max_variables + 1> adj[max_variables + 1];
        for (const auto &row : triples)
            for (int x : row)
                for (int y : row)
                    if (x != y) adj[x].set(y);
        bool gone[max_variables + 1]{};
        for (int i = 0; i < n; ++i) {
            int v = 0;
            for (int x = 1; x <= n; ++x)
                if (!gone[x] && (!v || adj[x].count() < adj[v].count())) v = x;
            if (adj[v].count() > size_t(n / 2)) return false;
            gone[v] = true;
            for (int x = 1; x <= n; ++x)
                if (adj[v][x]) {
                    adj[x] |= adj[v];
                    adj[x].reset(v).reset(x);
                }
        }
        return true;
    }

public:
    Counter(circuit::Budget &budget, bool other) : work(budget), alternate(other) {}

    std::optional<mpq_class> run(int n, const circuit::Clauses &rows, const circuit::Projection &visible,
                                 const Prices &prices) {
        if (n < 3 || n > max_variables || rows.size() > max_rows || visible.size() != size_t(n + 1) ||
            prices.size() != visible.size() || visible[0]) return {};
        int m = int(rows.size());
        work.charge(n * n + m);
        Row input[max_rows];
        int degree[max_variables + 1]{};
        std::set<Row> triples;
        for (int i = 0; i < m; ++i) {
            if (rows[i].size() != 3) return {};
            Row triple;
            for (int j = 0; j < 3; ++j) {
                int x = rows[i][j];
                if (!x || x < -n || x > n) return {};
                input[i][j] = x;
                triple[j] = std::abs(x);
                ++degree[triple[j]];
            }
            std::sort(triple.begin(), triple.end());
            if (triple[0] == triple[1] || triple[1] == triple[2] || !triples.insert(triple).second) return {};
        }
        auto [lo, hi] = std::minmax_element(degree + 1, degree + n + 1);
        if (*lo < 5 || *hi > 12 || *hi > *lo + 1) return {};
        if (n > 32 && narrow(triples, n)) return {};
        // Avoid exploring a product of independent components that
        // ordinary counting can easily cache.
        bool reached[max_variables + 1]{};
        reached[1] = true;
        bool changed;
        do {
            changed = false;
            for (const auto &triple : triples) {
                if (!reached[triple[0]] && !reached[triple[1]] && !reached[triple[2]]) continue;
                for (int x : triple)
                    if (!reached[x]) {
                        reached[x] = true;
                        changed = true;
                    }
            }
        } while (changed);
        mpz_class denominator = 1;
        for (int x = 1; x <= n; ++x) {
            if (!reached[x] || visible[x] != 1) return {};
            const auto &w = prices[x];
            if (w[0] <= 0 || w[1] <= 0) return {};
            mpz_class d = lcm(w[0].get_den(), w[1].get_den());
            denominator *= d;
            for (int b = 0; b < 2; ++b) price[x][b] = w[b].get_num() * (d / w[b].get_den());
            marginal[x] = price[x][0] + price[x][1];
        }
        Vars vars;
        std::iota(vars.begin(), vars.begin() + n, 1);
        mpz_class numerator;
        solve(vars, n, input, m, 0, numerator);
        mpq_class total(numerator, denominator);
        total.canonicalize();
        return total;
    }

    std::string report() const {
        if (!decisions && !tables && !conflicts) return {};
        std::ostringstream s;
        s << "decisions " << decisions << " conflicts " << conflicts << " tables " << tables << " cells " << cells;
        return s.str();
    }
};
}

std::optional<mpq_class> count(int n, const circuit::Clauses &rows,
                               const circuit::Projection &visible, const Prices &prices,
                               circuit::Budget &work, bool alternate, std::string &detail) {
    Counter counter(work, alternate);
    std::optional<mpq_class> result;
    try {
        result = counter.run(n, rows, visible, prices);
    } catch (const circuit::OutOfBudget &) {}
    detail = counter.report();
    return result;
}
}
