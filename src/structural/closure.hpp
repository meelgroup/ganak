// SPDX-License-Identifier: MIT
#pragma once
#include "orient.hpp"
#include <array>
#include <algorithm>
#include <cstdlib>
#include <numeric>
// A signed Horn closure relation. Certify the action of each proposed
// permutation on the full rule set. Every assignment of the pivot subset
// enters exactly one orbit, including those with nontrivial stabilizers.
namespace Structural::closure {
using bits::Budget;
using bits::Stop;
using bits::Word;
using P = std::pair<int, Word>;
using Map = std::array<int, 64>;
inline Word bit(int v) {
    return Word(1) << v;
}
inline int take(Word& s) {
    int i = std::countr_zero(s);
    s &= s - 1;
    return i;
}
struct Problem {
    int n;
    Budget time;
    int join[64][64]{};
    Word right[64][64]{};
    std::vector<std::array<int, 3>> rules;
    std::vector<P> input[64], output[64];
    std::vector<Map> sym;
    Word all = 0, sources = 0, targets = 0, premises = 0;
    Word nodes = 0;
    Problem(int count, const Clauses& clauses, Budget t) : n(count), time(t) {
        all = n == 64 ? ~Word(0) : bit(n) - 1;
        const auto signs = bits::orient(n, clauses, 3, 1, time);
        for (const auto& c : clauses) {
            int a = -1, b = -1, z = -1;
            for (int lit : c) {
                int x = std::abs(lit) - 1;
                if ((lit > 0) != signs[x])
                    z = x;
                else if (a < 0)
                    a = x;
                else
                    b = x;
            }
            if (a < 0 || b < 0 || z < 0) throw Stop{};
            if (join[a][b]) {
                if (join[a][b] != z + 1) throw Stop{};
                continue;
            }
            join[a][b] = join[b][a] = z + 1;
            right[a][z] |= bit(b);
            right[b][z] |= bit(a);
            rules.push_back({a, b, z});
            targets |= bit(z);
            premises |= bit(a) | bit(b);
        }
        for (int a = 0; a < n; ++a)
            for (int z = 0; z < n; ++z)
                if (right[a][z]) {
                    input[a].emplace_back(z, right[a][z]);
                    output[z].emplace_back(a, right[a][z]);
                }
        sources = all & ~targets;
        for (Word v = sources; v;) {
            int i = take(v);
            if (input[i].empty()) sources &= ~bit(i);
        }
    }
    void attempt(int i, int j) {
        Map m;
        m.fill(-1);
        for (Word s = sources; s;) {
            int x = take(s);
            m[x] = x;
        }
        for (int x = 0; x < n; ++x)
            if (input[x].empty() && output[x].empty()) m[x] = x;
        std::swap(m[i], m[j]);
        bool change = true;
        while (change) {
            change = false;
            for (auto [a, b, z] : rules)
                if (m[a] >= 0 && m[b] >= 0) {
                    int v = join[m[a]][m[b]] - 1;
                    if (v < 0) return;
                    if (m[z] < 0) {
                        m[z] = v;
                        change = true;
                    } else if (m[z] != v)
                        return;
                }
        }
        Word seen = 0;
        for (int a = 0; a < n; ++a) {
            if (m[a] < 0) return;
            seen |= bit(m[a]);
        }
        if (seen == all) sym.push_back(m);
    }
    Word choose() {
        if (std::popcount(sources) > 12) return 0;
        for (Word a = sources; a;) {
            int i = take(a);
            for (Word b = a; b;) attempt(i, take(b));
            time.check();
        }
        if (sym.empty()) return 0;
        Word remaining = all, best = 0;
        while (remaining) {
            Word seen = 0, todo = bit(std::countr_zero(remaining));
            while (todo) {
                int a = take(todo);
                seen |= bit(a);
                for (const auto& m : sym) todo |= bit(m[a]) & ~seen;
            }
            remaining &= ~seen;
            if (std::popcount(seen) <= 22 && std::popcount(seen) > std::popcount(best)) best = seen;
        }
        return best;
    }
    bool propagate(Word& yes, Word& no, Word on, Word off) const {
        do {
            if (((yes | on) & (no | off))) return false;
            on &= ~yes;
            off &= ~no;
            if (!on && !off) break;
            yes |= on;
            no |= off;
            Word raised = on, lowered = off;
            on = off = 0;
            while (raised) {
                int a = take(raised);
                for (auto [z, bs] : input[a]) {
                    if (no & bit(z))
                        off |= bs;
                    else if (yes & bs)
                        on |= bit(z);
                }
            }
            while (lowered) {
                int z = take(lowered);
                for (auto [a, bs] : output[z])
                    if (yes & bit(a)) off |= bs;
            }
        } while (on || off);
        return true;
    }
    Word solve(Word yes, Word no, Word on, Word off) {
        if ((++nodes & 4095) == 0) time.check();
        if (!propagate(yes, no, on, off)) return 0;
        Word left = all & ~(yes | no);
        if (!left) return 1;
        // Once every premise is fixed, propagation has already assigned
        // all required consequents. The remaining outputs are free choices.
        if (!(targets & ~yes) || !(left & premises)) {
            if (std::popcount(left) == 64) throw Stop{};
            return bit(std::popcount(left));
        }
        int v = std::countr_zero(left & premises);
        Word a = solve(yes, no, bit(v), 0);
        bits::checked_add(a, solve(yes, no, 0, bit(v)));
        return a;
    }
    struct Action {
        unsigned table[3][256]{};
        unsigned move(unsigned x) const {
            return table[0][x & 255] | table[1][x >> 8 & 255] | table[2][x >> 16];
        }
    };
    Result run(std::string& detail) {
        Word pivots = choose();
        if (!pivots && n > 30) return {};
        int k = std::popcount(pivots), ids[64]{}, vars[64]{};
        Word bits = pivots;
        for (int i = 0; i < k; ++i) {
            int v = take(bits);
            ids[v] = i;
            vars[i] = v;
        }
        std::vector<Action> actions(sym.size());
        for (size_t g = 0; g < sym.size(); ++g) {
            for (int j = 0; j < 3; ++j)
                for (unsigned b = 1; b < 256; ++b) {
                    int i = j * 8 + std::countr_zero(b);
                    if (i < k)
                        actions[g].table[j][b] =
                            actions[g].table[j][b & (b - 1)] | (1u << ids[sym[g][vars[i]]]);
                }
        }
        unsigned count = 0;
        std::vector<unsigned char> visited(1u << k);
        std::vector<unsigned> q;
        mpz_class answer = 0;
        for (unsigned b = 0; b < visited.size(); ++b)
            if (!visited[b]) {
                ++count;
                time.check();
                q.clear();
                q.push_back(b);
                visited[b] = 1;
                for (size_t i = 0; i < q.size(); ++i) {
                    if (!(i & 4095)) time.check();
                    for (auto& action : actions) {
                        unsigned v = action.move(q[i]);
                        if (!visited[v]) {
                            q.push_back(v);
                            visited[v] = 1;
                        }
                    }
                }
                Word on = 0;
                for (Word s = b; s;) on |= bit(vars[take(s)]);
                Word c = solve(0, 0, on, pivots ^ on);
                mpz_class term = bits::as_integer(c);
                answer += term * static_cast<unsigned long>(q.size());
            }
        detail = "transpositions " + std::to_string(sym.size()) + " pivots " + std::to_string(k) +
                 " orbits " + std::to_string(count) + " nodes " + std::to_string(nodes);
        return answer;
    }
};
inline Result solve(unsigned n, const Clauses& cs, Deadline end, std::string& detail) try {
    if (n < 3 || n > 64 || cs.empty() || cs.size() > 30000 || std::chrono::steady_clock::now() >= end)
        return {};
    return bits::on_support(n, cs, {end}, [&](unsigned vars, const Clauses& clauses) -> Result {
        if (vars < 3) return {};
        return Problem(int(vars), clauses, {end}).run(detail);
    });
} catch (const Stop&) {
    return {};
} catch (const std::bad_alloc&) {
    return {};
}
} // namespace Structural::closure
