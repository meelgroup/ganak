// SPDX-License-Identifier: MIT
#include "src/direct_count/control/word_order.hpp"
#include <cstdlib>
#include <numeric>
#include <random>

using namespace GanakInt;
using namespace GanakInt::circuit;
namespace {
void require(bool ok) {
    if (!ok) std::abort();
}

// Small wiring languages with three to five address bits. The rank bits of
// drivers are deliberately stored in a different order from operands.
struct Example {
    Formula f;
    Clauses labels, words;
    Clause guards;
    bool compact;
    Example() : compact(false) {}
    int spare = 0, xor_equal = 0;
    int fresh() { return ++f.n; }
    void add(Clause r) {
        std::sort(r.begin(), r.end(), [](int a, int b) { return var_of(a) < var_of(b); });
        f.clauses.push_back(std::move(r));
    }
    void parity(int a, int b, int z) {
        add({a, b, -z});
        add({-a, -b, -z});
        add({a, -b, z});
        add({-a, b, z});
    }
    void copy(int a, int b) {
        add({a, -b});
        add({-a, b});
    }
    Clause mismatch(int i, int rank) {
        auto row = labels[i];
        for (unsigned j = 0; j < row.size(); ++j)
            if (rank >> j & 1) row[j] = -row[j];
        return row;
    }
    void forbid(int a, int b, int x, int y) {
        auto r = mismatch(a, x), s = mismatch(b, y);
        r.insert(r.end(), s.begin(), s.end());
        add(r);
    }
    void connect(int i, int j, int rank = -1) {
        Clause base;
        if (rank == 5)
            base = {-labels[i][0], -labels[i][2]};
        else if (rank >= 0)
            base = mismatch(i, rank);
        else
            for (unsigned k = 0; k < labels[i].size(); ++k) {
                int z = fresh();
                parity(labels[i][k], labels[j][k], z);
                base.push_back(z);
            }
        Clause comparisons;
        for (unsigned k = 0; k < words[i].size(); ++k) {
            if (j == 4 && words[j].empty())
                comparisons.push_back(-words[i][k]);
            else if (compact && (j == 3 || j == 10)) {
                // A zero source or a one target folds a comparison
                // directly into the signed operand bit.
                comparisons.push_back(j == 3 ? words[i][k] : -words[i][k]);
            } else {
                int z = fresh();
                parity(words[i][k], words[j][k], z);
                comparisons.push_back(z);
            }
        }
        int t = fresh();
        if (i == 6 && j == 5) xor_equal = t;
        guards.push_back(t);
        for (int x : base) add({-x, t});
        base.push_back(-t);
        add(base);
        for (int z : comparisons) add({-z, t});
    }

    // Drivers 0,1,2 compute unary NOT, XOR and OR. Driver 3 copies
    // external input. The final output must equal its complement.
    // The constants variant replaces NOT and OR by 01 and 10.
    Example(unsigned width, bool folded = false, unsigned address = 4, bool constants = false)
        : compact(folded) {
        const Clause owner{0, 1, 1, 2, 2};
        for (int i = 0; i < (compact ? 9 : 10); ++i) {
            labels.emplace_back();
            for (unsigned k = 0; k < address; ++k) labels.back().push_back(fresh());
            if (i < 4) std::swap(labels.back()[0], labels.back()[1]);
            for (int x = 0; x < (1 << address); ++x)
                if ((x == 0 && i != 9) || x > 4) add(mismatch(i, x));
        }
        words.resize(12);
        for (unsigned i = 0; i < words.size(); ++i) {
            if (compact && (i == 3 || (i == 0 && !constants) || i >= 9)) continue;
            for (unsigned b = 0; b < width; ++b) words[i].push_back(fresh());
        }
        if (constants) spare = fresh();
        if (compact && !constants)
            for (int x : words[4]) words[0].push_back(-x);
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < i; ++j)
                for (int x = 1; x <= 4; ++x) forbid(i, j, x, x);
            if (!compact)
                for (int x = 1; x <= 4; ++x) forbid(i, 9, x, x);
            if (compact && i == 3)
                add(mismatch(i, 4));
            else
                connect(i, 10, 4);
        }
        if (!compact) connect(9, 11, 0);
        for (int i = 4; i < 9; ++i) {
            for (int j = 0; j < i; ++j) {
                if (j != owner[i - 4])
                    connect(i, j);
                else
                    for (int x = 1; x <= 4; ++x)
                        for (int y = 1; y <= x; ++y) forbid(i, j, x, y);
            }
        }
        for (unsigned b = 0; b < width; ++b) {
            if (!compact) copy(words[0][b], -words[4][b]);
            parity(words[5][b], words[6][b], words[1][b]);
            if (constants) {
                add({b ? -words[0][b] : words[0][b]});
                add({b ? words[2][b] : -words[2][b]});
                continue;
            }
            int a = words[7][b], d = words[8][b], z = words[2][b];
            add({-a, z});
            add({-d, z});
            add({a, d, -z});
            if (!compact) copy(words[3][b], words[9][b]);
            if (!compact) copy(words[10][b], -words[11][b]);
        }
    }
};

void permuted(const Example &e, unsigned holes, const mpz_class &expected, std::mt19937 &rng) {
    std::string info;
    // Preserve the compiler convention of fresh, positive guard
    // IDs. Arbitrarily permute and invert every other coordinate.
    auto shuffled = e.f;
    Clause remap(shuffled.n + 1), pool;
    for (int x : e.guards) remap[x] = x;
    for (unsigned x = 1; x <= e.f.n; ++x)
        if (!remap[x]) pool.push_back(x);
    std::shuffle(pool.begin(), pool.end(), rng);
    for (unsigned x = 1; x <= e.f.n; ++x)
        if (!remap[x]) {
            remap[x] = pool.back() * (rng() & 1 ? 1 : -1);
            pool.pop_back();
        }
    // Move the indicators to the end as the expansion does.
    for (int i = 0; i < int(e.guards.size()); ++i) remap[e.guards[i]] = shuffled.n + 1 + i;
    Clause coords;
    for (int t : e.guards) coords.push_back(remap[t]);
    shuffled.n += coords.size();
    for (auto &row : shuffled.clauses) {
        for (int &l : row) l = l > 0 ? remap[l] : -remap[-l];
        std::sort(row.begin(), row.end(), [](int a, int b) { return var_of(a) < var_of(b); });
    }
    std::shuffle(shuffled.clauses.begin(), shuffled.clauses.end(), rng);
    Budget work(100000000);
    auto again = control::word_order::count(shuffled, coords, coords.size() + holes, work, info);
    require(again && *again == expected);
}

// Recover a final comparison folded to a single implication. The result
// repeats the low bit of the source. Driver 4 is the all-one word, so
// testing only the low bit suffices when it finishes. In addition the
// unary operation cannot read that source when it occupies rank four.
void recovery(unsigned width, bool blocked) {
    Example e;
    const Clause owner{0, 1, 1, 2, 2};
    for (int i = 0; i < 10; ++i) {
        e.labels.push_back({e.fresh(), e.fresh(), e.fresh()});
        // A high bit occurs only in domain and all-different clauses.
        if (i == 3) {
            e.labels.back().push_back(e.fresh());
            for (int x = 8; x < 16; ++x) e.add(e.mismatch(i, x));
        }
        for (int x : {0, 6, 7}) e.add(e.mismatch(i, x));
    }
    e.words.resize(11);
    auto &w = e.words;
    for (int i = 0; i < 11; ++i)
        if (i != 4)
            for (unsigned j = 0; j < width; ++j) w[i].push_back(e.fresh());
    for (int i = 0; i < 5; ++i) {
        for (int j = 0; j < i; ++j)
            for (int x = 1; x <= 5; ++x) e.forbid(i, j, x, x);
        if (i == 3)
            e.add(e.mismatch(i, 5));
        else if (i == 4)
            e.add({-e.labels[i][0], -e.labels[i][2], w[10][0]});
        else
            e.connect(i, 10, 5);
    }
    for (int i = 5; i < 10; ++i)
        for (int j = 0; j < i; ++j) {
            if (j != owner[i - 5])
                e.connect(i, j);
            else
                for (int x = 1; x <= 5; ++x)
                    for (int y = 1; y <= x; ++y) e.forbid(i, j, x, y);
        }
    // Rank one cannot be occupied by an operation with inputs.
    // Leave an auxiliary unconstrained only on that impossible point.
    int aux = e.fresh();
    for (int x : e.mismatch(0, 1)) e.add({-x, aux});
    if (blocked) e.forbid(4, 5, 4, 4);
    for (unsigned i = 0; i < width; ++i) {
        e.copy(w[0][i], -w[5][i]);
        e.parity(w[6][i], w[7][i], w[1][i]);
        int a = w[8][i], b = w[9][i], z = w[2][i];
        e.add({-a, z});
        e.add({-b, z});
        e.add({a, b, -z});
        e.copy(w[10][i], w[3][0]);
    }

    unsigned total = 0;
    for (int x = 0; x < (1 << width); ++x) {
        int mask = (1 << width) - 1;
        Clause v;
        auto visit = [&](auto &self, int left, int last) -> void {
            if (!left) {
                total += last != 3 && v.back() == ((x & 1) ? mask : 0);
                return;
            }
            for (int i = 0; i < 5; ++i)
                if (left >> i & 1) {
                    unsigned n = v.size();
                    for (unsigned a = 0; a < (i >= 3 ? 1 : n); ++a)
                        for (unsigned b = 0; b < (i >= 3 || !i ? 1 : n); ++b) {
                            if (blocked && !i && n == 4 && last == 4 && a == 3) continue;
                            int y = i == 4   ? mask
                                    : i == 3 ? x
                                    : i == 0 ? v[a] ^ mask
                                    : i == 1 ? v[a] ^ v[b]
                                             : v[a] | v[b];
                            v.push_back(y);
                            self(self, left ^ (1 << i), i);
                            v.pop_back();
                        }
                }
        };
        visit(visit, 31, -1);
    }
    Budget budget(100000000);
    std::string info;
    auto z = control::word_order::count(e.f, e.guards, 0, budget, info);
    require(z && *z == total);
    // The same omission on a source is reachable and must decline.
    auto bad = e;
    int extra = bad.fresh();
    for (int x : bad.mismatch(3, 1)) bad.add({-x, extra});
    require(!control::word_order::count(bad.f, bad.guards, 0, budget, info));
    std::mt19937 rng(738 + width);
    for (unsigned j = 0; j < 5; ++j) permuted(e, 0, *z, rng);
    // Without the final copy a missing target bit is no longer forced.
    e.f.clauses.pop_back();
    e.f.clauses.pop_back();
    require(!control::word_order::count(e.f, e.guards, 0, budget, info));
}

// All concrete lanes use the same local gate definitions. Check a
// two-stage program, a constant and several structurally similar near misses.
void concrete_program() {
    using control::word_order::ConcreteProgram;
    Example e;
    e.parity(1, 2, 3);
    e.copy(4, -3);
    e.add({-5});
    Budget b(10000000);
    auto compile = [&](const Clauses &rows) {
        ConcreteProgram p;
        p.compile(rows, {1, 2, 3, 4, 5}, {0, 1, 1, 0, 0, 0}, b);
        return p;
    };
    auto p = compile(e.f.clauses);
    require(p.complete && p.steps.size() == 3);
    for (unsigned a : {0, 1})
        for (unsigned d : {0, 1}) {
            std::vector<uint32_t> vals{0, a, d, UINT32_MAX, UINT32_MAX, UINT32_MAX};
            p.evaluate(vals, b);
            require(vals[3] == (a ^ d) && vals[4] != vals[3] && vals[5] == 0);
        }
    for (auto r : Clauses{{1, 2}, {5}, {-4}}) {
        auto rows = e.f.clauses;
        rows.push_back(r);
        require(!compile(rows).complete);
    }
    e.f.clauses.erase(e.f.clauses.begin());
    require(!compile(e.f.clauses).complete);
}

unsigned enumerate(unsigned width, bool compact = false) {
    unsigned total = 0;
    for (int x = 0; x < (compact ? 1 : (1 << width)); ++x) {
        int mask = (1 << width) - 1;
        Clause v;
        auto visit = [&](auto &self, int left) -> void {
            if (!left) {
                total += v.back() == (mask ^ x);
                return;
            }
            for (int i = 0; i < 4; ++i)
                if (left >> i & 1) {
                    unsigned n = v.size();
                    for (unsigned j = 0; j < (i == 3 ? 1 : n); ++j)
                        for (unsigned k = 0; k < (i == 3 || i == 0 ? 1 : n); ++k) {
                            int y = i == 3 ? x : i == 0 ? v[j] ^ mask : i == 1 ? v[j] ^ v[k] : v[j] | v[k];
                            v.push_back(y);
                            self(self, left ^ (1 << i));
                            v.pop_back();
                        }
                }
        };
        visit(visit, 15);
    }
    return total;
}
} // namespace

int main() {
    concrete_program();
    for (unsigned w : {2, 3, 4}) {
        recovery(w, false);
        recovery(w, true);
    }
    // The XOR must be last to hit target 11. Its operands must be
    // different, so the implication on their equality never fires.
    {
        Example e(2, true, 4, true);
        Budget b(50000000);
        std::string info;
        auto initial = control::word_order::count(e.f, e.guards, 1, b, info);
        // After source 00, placing the unary then binary constants
        // gives four operand choices, the reverse gives two. The XOR
        // has two orders for 01 and 10 in either case.
        require(initial && *initial == 12);
        e.add({-e.spare, e.xor_equal});
        auto result = control::word_order::count(e.f, e.guards, 0, b, info);
        require(!result || *result == 24);
    }
    // A guard cannot secretly double as a rank bit. Here that bit is
    // necessarily false and its new implication makes the CNF UNSAT.
    {
        Example e(1);
        for (auto &r : e.f.clauses)
            for (int &x : r) x += x > 0 ? 3 : -3;
        e.f.n += 3;
        for (int &t : e.guards) t += 3;
        int t = e.labels[4][3] + 3;
        e.guards.push_back(t);
        e.add({1});
        e.add({-2});
        e.parity(1, 2, 3);
        e.add({-3, t});
        std::string info;
        Budget b(50000000);
        auto z = control::word_order::count(e.f, e.guards, 0, b, info);
        require(!z || *z == 0);
    }
    for (unsigned w = 1; w <= 4; ++w) {
        // The folded instance shares the complemented unary output
        // with its input. Unused total definitions leave free inputs.
        {
            Example folded(w, true);
            int x = folded.fresh(), y = folded.fresh();
            folded.copy(x, y);
            int a = folded.fresh(), d = folded.fresh(), v = folded.fresh();
            folded.parity(a, d, v);
            Budget work(50000000);
            std::string info;
            auto got = control::word_order::count(folded.f, folded.guards, 0, work, info);
            require(got && *got == 8 * enumerate(w, true));
        }
        Example e(w, false, 3 + w % 3);
        Budget b(50000000);
        std::string info;
        auto z = control::word_order::count(e.f, e.guards, 0, b, info);
        require(z && *z == enumerate(w));
        // A clause permutation and unused numbering holes change no
        // controls. Only one of the extra bits is genuinely free.
        std::mt19937 rng(1739 + w);
        std::shuffle(e.f.clauses.begin(), e.f.clauses.end(), rng);
        e.f.n += 2;
        auto y = control::word_order::count(e.f, e.guards, 1, b, info);
        require(y && *y == 2 * enumerate(w));
        permuted(e, 1, *y, rng);

        // A missing parity proof invalidates the wire certificate.
        auto row = std::find_if(e.f.clauses.begin(), e.f.clauses.end(), [&](const Clause &r) {
            return r.size() == 3 && var_of(r.front()) == e.words[0][0] && var_of(r[1]) == e.words[10][0];
        });
        require(row != e.f.clauses.end());
        e.f.clauses.erase(row);
        require(!control::word_order::count(e.f, e.guards, 1, b, info));
    }
}
