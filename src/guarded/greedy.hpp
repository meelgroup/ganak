#pragma once
#include "generic.hpp"
// Greedy rank decomposition of a *labelled* support cover. A true cover of
// u remaining rows with d components must have a component hitting at least
// ceil(u/d) of those rows. Pick the maximum, ties by fixed component ID.
// A partial local assignment can only disable more optional selectors.
namespace GanakInt::guarded::greedy {
using namespace generic;
struct Rows {
    Mask a = 0, b = 0;
    static Rows one(unsigned j) { return j < 128 ? Rows{Mask(1) << j, 0} : Rows{0, Mask(1) << (j - 128)}; }
    unsigned size() const { return pc(a) + pc(b); }
    Rows operator&(Rows t) const { return {a & t.a, b & t.b}; }
    Rows operator|(Rows t) const { return {a | t.a, b | t.b}; }
    Rows operator~() const { return {~a, ~b}; }
    auto operator<=>(const Rows &) const = default;
};
struct Condition {
    Mask ones = 0, zeros = 0;
    int row;
    bool violated(Mask value) const { return (value & ones) == ones && !(value & zeros); }
};
struct Block {
    unsigned n;
    Rows available;
    std::vector<std::array<Rows, 2>> kills;
    std::vector<std::vector<Condition>> checks;
    explicit Block(const Part &p) {
        n = p.local.size();
        need(n <= 128, "greedy local width");
        kills.resize(n);
        checks.resize(n);
        for (auto r : p.rows)
            available = available | Rows::one(r);
        // Evaluate each clause when its last variable is assigned. Single-literal
        // guards admit a single bitset operation for all disabled rows.
        for (const auto &g : p.guards) {
            int row = g.active < 0 ? -1 : int(p.rows[g.active]);
            if (g.terms.empty()) {
                need(row >= 0, "empty local clause");
                available = available & ~Rows::one(row);
                continue;
            }
            if (row >= 0 && g.terms.size() == 1) {
                int lit = g.terms.front();
                auto &m = kills[std::abs(lit) - 1][lit < 0];
                m = m | Rows::one(row);
            } else {
                Condition c{0, 0, row};
                unsigned last = 0;
                for (int lit : g.terms) {
                    auto j = unsigned(std::abs(lit) - 1);
                    last = std::max(last, j);
                    (lit < 0 ? c.ones : c.zeros) |= Mask(1) << j;
                }
                checks[last].push_back(c);
            }
        }
    }
};
struct Pick {
    Rows missing;
    unsigned gain;
    unsigned who;
    Rows support;
};
class Counter {
    const Clock &timer;
    const bool verbose;
    std::vector<Block> blocks;
    std::vector<Pick> history;
    unsigned r;
    U nodes = 0, ticks = 0, branches = 0, covers = 0;
    U work_cap;
    using Histogram = std::map<Rows, U>;
    void charge(U cost = 1) {
        nodes += cost;
        if ((ticks += cost) > 32768) {
            ticks = 0;
            timer.check();
            need(nodes <= work_cap, "greedy work cap");
        }
    }
    void enumerate(const Block &b, unsigned j, Mask value, Rows alive, Rows missing, unsigned minimum,
                   Histogram &h) {
        charge();
        if ((alive & missing).size() < minimum)
            return;
        if (j == b.n) {
            ++h[alive];
            need(h.size() <= 100000, "greedy support cap");
            return;
        }
        for (unsigned x = 0; x <= 1; x++) {
            auto next = alive & ~b.kills[j][x];
            const Mask assign = value | (Mask(x) << j);
            if ((next & missing).size() < minimum)
                continue;
            bool ok = true;
            charge(b.checks[j].size());
            for (auto &c : b.checks[j])
                if (c.violated(assign)) {
                    if (c.row < 0) {
                        ok = false;
                        break;
                    }
                    next = next & ~Rows::one(c.row);
                }
            if (ok)
                enumerate(b, j + 1, assign, next, missing, minimum, h);
        }
    }
    mpz_class walk(Rows missing, I todo) {
        charge();
        if (!todo) {
            if (missing.size())
                return 0;
            ++covers;
            mpz_class w = 1;
            for (unsigned j = 0; j < r; ++j) {
                unsigned n = 0;
                for (auto &p : history)
                    n += (p.support & Rows::one(j)).size();
                w *= (1ul << n) - 1;
            }
            return w;
        }
        unsigned count = std::popcount(todo);
        unsigned minimum = (missing.size() + count - 1) / count;
        mpz_class sum = 0;
        for (I bits = todo; bits; bits &= bits - 1) {
            unsigned id = std::countr_zero(bits);
            Histogram h;
            auto &b = blocks[id];
            enumerate(b, 0, 0, b.available, missing, minimum, h);
            for (auto &[s, m] : h) {
                charge();
                // This block cannot outrank any previously chosen one at the time
                // of that choice. Without this test, multiple greedy orders could
                // count the same labelled tuple more than once.
                bool valid = true;
                for (auto &prior : history) {
                    unsigned gain = (s & prior.missing).size();
                    if (gain > prior.gain || (gain == prior.gain && id < prior.who)) {
                        valid = false;
                        break;
                    }
                }
                if (!valid)
                    continue;
                history.push_back({missing, (s & missing).size(), id, s});
                ++branches;
                sum += walk(missing & ~s, todo ^ (I(1) << id)) * as_mpz(m);
                history.pop_back();
            }
            if (!minimum)
                break;
        }
        return sum;
    }

  public:
    Counter(const Clock &c, bool v = false, U budget = 50000000) : timer(c), verbose(v), work_cap(budget) {}
    mpz_class run(const Layout &layout) {
        r = layout.rows;
        need(r > 0 && r <= 256 && work_cap < 1ull << 60, "greedy limits");
        mpz_class factor = 1;
        U other = 10000000;
        for (auto &[_, g] : layout.parts) {
            if (g.rows.empty()) {
                auto h = generic::enumerate(g, timer, other);
                factor *= as_mpz(h[0]);
            } else {
                need(blocks.size() < 16, "greedy block limit");
                blocks.emplace_back(g);
            }
        }
        need(!blocks.empty(), "greedy no components");
        Rows missing;
        for (unsigned j = 0; j < r; ++j)
            missing = missing | Rows::one(j);
        mpz_class result = walk(missing, (I(1) << blocks.size()) - 1) * factor;
        timer.check();
        need(nodes <= work_cap, "greedy work cap");
        if (verbose)
            std::cerr << "blocks " << blocks.size() << " rows " << r << " greedy_work " << nodes
                      << " support_branches " << branches << " covers " << covers << '\n';
        return result;
    }
};
} // namespace GanakInt::guarded::greedy
