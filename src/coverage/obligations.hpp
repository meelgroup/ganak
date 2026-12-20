// SPDX-License-Identifier: MIT
// Conditional coverage. Several crossing clauses can require exactly the
// same disjunction of suppliers, under different local conditions. Track
// that disjunction once, and reuse its bit after the last incident block.
#pragma once
#include "blocks.hpp"
#include <climits>

namespace GanakInt::coverage::obligations {
using Word = uint64_t;
using State = std::pair<Word, Word>; // supplied, requested but still missing
using Counts = std::map<State, mpz_class>;
using Options = std::map<State, unsigned long>;

struct Fragment {
    Word yes = 0, no = 0;
    bool satisfied(Word selected) const { return (yes & selected) || (no & ~selected); }
};

struct Block {
    // Each bit represents a signed literal local to the block. The search
    // picks an independent set of the exclusions and checks all other rows.
    std::vector<Word> exclude;
    std::vector<Fragment> local;
    std::vector<std::pair<unsigned, Fragment>> supplies, guards;
    std::vector<unsigned> incident;
};

struct Support {
    unsigned remaining = 0;
    Word lane = 0;
    bool mandatory = false;
};

class Counter {
    // Bound a speculative attempt independently of the caller's larger
    // shared allowance. A failed attempt still spends all its charges.
    static constexpr uint64_t work_limit = 100'000'000;
    Budget &budget;
    const uint64_t start;
    std::vector<Block> blocks;
    std::vector<Support> supports;
    unsigned free_variables = 0;

    void charge(uint64_t units = 1) {
        need(units <= work_limit - (budget.used() - start), "conditional coverage work");
        budget.charge(units);
    }

    // The dispatcher validated all literal IDs and rejected empty clauses.
    bool compile(const generic::CNF &cnf) {
        circuit::DisjointSets sets(cnf.n + 1);
        std::vector<int> polarity(cnf.n + 1), initial(cnf.n + 1);
        unsigned pairs = 0, longer = 0;
        charge(cnf.n);
        for (const auto &row : cnf.cls) {
            charge(1 + row.size());
            for (int lit : row) {
                int &hint = initial[std::abs(lit)];
                if (!hint)
                    hint = lit;
            }
            if (row.size() == 2) {
                ++pairs;
                sets.join(std::abs(row[0]), std::abs(row[1]));
                // Binary exclusions suggest a polarity. A poor suggestion
                // only affects compression. Every signed clause is checked.
                for (int lit : row)
                    polarity[std::abs(lit)] += lit < 0 ? 1 : -1;
            } else if (row.size() > 2)
                ++longer;
        }
        if (!pairs || longer < 2)
            return false;

        std::vector<unsigned> owner(cnf.n + 1), root(cnf.n + 1);
        std::vector<Word> bit(cnf.n + 1);
        for (unsigned v = 1; v <= cnf.n; ++v) {
            if (!initial[v]) {
                ++free_variables;
                continue;
            }
            // Break ties with a signed occurrence so flipping a variable
            // also flips its chosen orientation.
            if (!polarity[v])
                polarity[v] = initial[v];
            unsigned &id = root[sets.find(v)];
            if (!id) {
                if (blocks.size() >= 1024)
                    return false;
                blocks.emplace_back();
                id = unsigned(blocks.size());
            }
            owner[v] = id - 1;
            auto &block = blocks[owner[v]];
            if (block.exclude.size() == 64)
                return false;
            bit[v] = Word(1) << block.exclude.size();
            block.exclude.push_back(0);
        }
        if (blocks.size() < 2)
            return false;
        auto positive = [&](int lit) { return (polarity[std::abs(lit)] > 0) == (lit > 0); };
        auto add = [&](Fragment &c, int lit) {
            (positive(lit) ? c.yes : c.no) |= bit[std::abs(lit)];
        };

        std::map<circuit::Clause, unsigned> index;
        unsigned repeated = 0, conditional = 0;
        size_t volume = 0;
        for (const auto &row : cnf.cls) {
            charge(1 + row.size());
            const unsigned home = owner[std::abs(row.front())];
            if (std::all_of(row.begin(), row.end(), [&](int x) { return owner[std::abs(x)] == home; })) {
                auto &b = blocks[home];
                Fragment c;
                for (int lit : row)
                    add(c, lit);
                if (!c.yes && std::popcount(c.no) == 2) {
                    const int a = std::countr_zero(c.no), z = 63 - std::countl_zero(c.no);
                    b.exclude[a] |= Word(1) << z;
                    b.exclude[z] |= Word(1) << a;
                } else
                    b.local.push_back(c);
                continue;
            }

            // Decompose a crossing clause into G or S. When the literals of
            // G belong to one block, that block requests S iff G is false.
            // If that fails, the whole signed disjunction is mandatory.
            circuit::Clause supply;
            Fragment guard;
            unsigned requester = unsigned(blocks.size());
            for (int lit : row) {
                if (positive(lit))
                    supply.push_back(lit);
                else {
                    unsigned block = owner[std::abs(lit)];
                    if (guard.no && requester != block) {
                        supply.clear();
                        break;
                    }
                    requester = block;
                    add(guard, lit);
                }
            }
            if (supply.empty()) {
                supply = row;
                guard = {};
            }

            charge(supply.size() * (1 + std::bit_width(supply.size()) + std::bit_width(index.size())));
            std::sort(supply.begin(), supply.end());
            supply.erase(std::unique(supply.begin(), supply.end()), supply.end());
            auto [it, fresh] = index.try_emplace(supply, unsigned(supports.size()));
            const unsigned id = it->second;
            if (fresh) {
                volume += supply.size();
                if (volume > 500000)
                    return false;
                supports.emplace_back();
                for (int lit : supply) {
                    auto &parts = blocks[owner[std::abs(lit)]].supplies;
                    if (parts.empty() || parts.back().first != id)
                        parts.emplace_back(id, Fragment{});
                    add(parts.back().second, lit);
                }
            } else
                ++repeated;
            if (guard.no) {
                ++conditional;
                blocks[requester].guards.emplace_back(id, guard);
            } else
                supports[id].mandatory = true;
        }
        if (!conditional || !repeated)
            return false;
        for (auto &b : blocks) {
            for (auto &[id, f] : b.supplies)
                b.incident.push_back(id);
            for (auto &[id, f] : b.guards)
                b.incident.push_back(id);
            auto &ids = b.incident;
            charge(1 + ids.size() * (1 + std::bit_width(ids.size())));
            std::sort(ids.begin(), ids.end());
            ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
            if (ids.size() > 64)
                return false;
            for (unsigned id : ids)
                ++supports[id].remaining;
        }
        return true;
    }

    Options choices(const Block &b, Word required) {
        Options options;
        auto visit = [&](auto &self, Word left, Word selected) -> void {
            charge(1 + b.local.size());
            // A positive literal may still be selected from left. A
            // negative one remains possible until its variable is picked.
            // At a leaf this is the exact test of every local clause.
            for (auto c : b.local)
                if (!(c.yes & left) && !c.satisfied(selected))
                    return;
            if (left) {
                const unsigned v = std::countr_zero(left);
                left &= left - 1;
                self(self, left, selected);
                self(self, left & ~b.exclude[v], selected | (Word(1) << v));
                return;
            }
            charge(1 + b.guards.size() + b.supplies.size() + std::bit_width(options.size()));
            Word supplied = 0, wanted = required;
            for (const auto &[id, c] : b.supplies)
                if (c.satisfied(selected))
                    supplied |= supports[id].lane;
            for (const auto &[id, c] : b.guards)
                if (!c.satisfied(selected))
                    wanted |= supports[id].lane;
            // Each increment costs work, so even a 32-bit counter suffices.
            ++options[{supplied, wanted & ~supplied}];
            need(options.size() <= 8192, "conditional coverage options");
        };
        visit(visit, UINT64_MAX >> (64 - b.exclude.size()), 0);
        return options;
    }

    // Minimize the number of disjunctions shared with unprocessed blocks.
    // Secondary cost includes those which disappear at this step.
    size_t choose(const std::vector<bool> &done, Word active) {
        std::array<unsigned, 3> best{UINT_MAX, UINT_MAX, UINT_MAX};
        for (unsigned i = 0; i < blocks.size(); ++i) {
            if (done[i])
                continue;
            const auto &ids = blocks[i].incident;
            charge(1 + ids.size());
            unsigned during = std::popcount(active), retiring = 0;
            for (unsigned id : ids) {
                during += !supports[id].lane;
                retiring += supports[id].remaining == 1;
            }
            if (during <= 64)
                best = std::min(best, {during - retiring, during, i});
        }
        need(best[2] != UINT_MAX, "conditional coverage width");
        return best[2];
    }

public:
    explicit Counter(Budget &work) : budget(work), start(work.used()) {}

    std::optional<mpz_class> run(const generic::CNF &cnf, std::string &method) {
        if (!compile(cnf))
            return {};
        // Two maps can coexist. Each count is at most 2^n, plus map and
        // allocation overhead. Use a fixed integer estimate across machines.
        const size_t max_states = std::min<size_t>(65536, (32u << 20) / (128 + cnf.n / 8));
        std::vector<bool> done(blocks.size());
        Counts table{{{0, 0}, 1}};
        Word active = 0;
        unsigned width = 0, variables = 0;
        size_t peak = 1;
        for (size_t step = 0; step < blocks.size(); ++step) {
            const size_t i = choose(done, active);
            done[i] = true;
            const Block &block = blocks[i];
            variables += unsigned(block.exclude.size());
            Word required = 0, retire = 0;
            for (unsigned id : block.incident) {
                Support &s = supports[id];
                if (!s.lane) {
                    need(active != UINT64_MAX, "conditional coverage width");
                    s.lane = Word(1) << std::countr_one(active);
                    active |= s.lane;
                    if (s.mandatory)
                        required |= s.lane;
                }
                if (!--s.remaining)
                    retire |= s.lane;
            }
            width = std::max(width, unsigned(std::popcount(active)));
            const Options options = choices(block, required);
            active &= ~retire;
            Counts next;
            for (const auto &[prefix, mass] : table) {
                charge(options.size() * (3 + std::bit_width(next.size()) + (variables + 63) / 64));
                for (const auto &[effect, copies] : options) {
                    const Word supplied = prefix.first | effect.first;
                    const Word missing = (prefix.second | effect.second) & ~supplied;
                    // At its last incident block no later assignment can
                    // change the row. Reject missing requirements, then
                    // erase all retired bits before reusing their lanes.
                    if (missing & retire)
                        continue;
                    next[{supplied & active, missing}] += mass * copies;
                    need(next.size() <= max_states, "conditional coverage states");
                }
            }
            table.swap(next);
            if (table.empty())
                break;
            peak = std::max(peak, table.size());
        }
        method = "conditional coverage supports=" + std::to_string(supports.size()) +
                 " width=" + std::to_string(width) + " peak=" + std::to_string(peak);
        if (table.empty())
            return 0;
        need(!active && table.size() == 1, "unfinished conditional coverage");
        return table.begin()->second << free_variables;
    }
};
} // namespace GanakInt::coverage::obligations
