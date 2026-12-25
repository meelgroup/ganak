// SPDX-License-Identifier: MIT

// Finds variables that the others determine and that nothing else uses, removes them, and writes the
// proof line (rule `g`, checked by removeVars in lean/Certify/Define.lean).

#include "gate_proof.hpp"

#include <bit>
#include <queue>

namespace GanakInt::circuit {
namespace {

using Word = uint64_t;
constexpr unsigned max_scope = 16; // tableLimit in Define.lean

Form flipped(Form f) {
    f.constant = !f.constant;
    return f;
}

class Remover {
    Problem &problem;
    Budget &budget;
    std::string &text;
    const std::vector<Disjunction> &rows;
    std::vector<std::vector<unsigned>> uses; // rows with the variable, some already removed
    std::vector<uint8_t> dead, gone;
    std::vector<int> column;

    // The rows have one of the two values of x for each setting of the others.
    bool one_value(int x, const std::vector<unsigned> &def) {
        std::vector<int> scope;
        bool narrow = true, literals = true;
        Word rejected = 0; // of 2^63 settings, counting overlaps twice
        constexpr Word half = Word(1) << 62;
        for (unsigned r : def) {
            for (const Form &f : rows[r]) {
                literals &= f.vars.size() == 1;
                for (int v : f.vars) {
                    budget.charge();
                    if (v == x || column[v] >= 0) continue;
                    if (scope.size() == max_scope) {
                        narrow = false;
                        break;
                    }
                    column[v] = int(scope.size());
                    scope.push_back(v);
                }
                if (!narrow) break;
            }
            if (!narrow) break;
            if (rejected < half) rejected += Word(1) << (63 - std::min<size_t>(rows[r].size(), 63));
        }
        bool ok = narrow && (!literals || rejected >= half) && tabulate(x, def, unsigned(scope.size()));
        for (int v : scope) column[v] = -1;
        return ok;
    }

    bool tabulate(int x, const std::vector<unsigned> &def, unsigned width) {
        static constexpr Word low[6] = {0xaaaaaaaaaaaaaaaa, 0xcccccccccccccccc, 0xf0f0f0f0f0f0f0f0,
                                        0xff00ff00ff00ff00, 0xffff0000ffff0000, 0xffffffff00000000};
        const size_t words = size_t(1) << (std::max(width, 6u) - 6);
        std::vector<Word> holds[2] = {std::vector<Word>(words, ~Word(0)), std::vector<Word>(words, ~Word(0))};
        for (unsigned r : def)
            for (int value : {0, 1})
                for (size_t w = 0; w < words; ++w) {
                    Word row = 0;
                    for (const Form &f : rows[r]) {
                        Word sum = f.constant ? ~Word(0) : 0;
                        for (int v : f.vars) {
                            const int j = column[v];
                            if (v == x) sum ^= value ? ~Word(0) : 0;
                            else sum ^= j < 6 ? low[j] : (w >> (j - 6) & 1) ? ~Word(0) : 0;
                        }
                        budget.charge(1 + f.vars.size());
                        row |= sum;
                    }
                    holds[value][w] &= row;
                }
        for (size_t w = 0; w < words; ++w)
            if ((holds[0][w] ^ holds[1][w]) != ~Word(0)) return false;
        return true;
    }

    // Some form p with x is the OR of forms without x, however many: the rows are
    // "not p, or one of them" and, for each other form g of it, "p or not g".
    bool or_gate(int x, const std::vector<unsigned> &def) {
        if (def.size() < 2) return false;
        unsigned wide = def[0];
        for (unsigned r : def) {
            budget.charge();
            if (rows[r].size() > rows[wide].size()) wide = r;
        }
        const auto &row = rows[wide];
        if (def.size() < row.size()) return false;
        auto has_x = [&](const Form &f) {
            budget.charge(f.vars.size());
            return std::binary_search(f.vars.begin(), f.vars.end(), x);
        };
        const auto np = std::find_if(row.begin(), row.end(), has_x);
        if (np == row.end()) return false;
        const Form p = flipped(*np);
        std::vector<Form> backs;
        for (unsigned r : def)
            if (r != wide) {
                if (rows[r].size() != 2) return false;
                const bool second = rows[r][1] == p;
                if (!second && rows[r][0] != p) return false;
                backs.push_back(flipped(rows[r][!second]));
                budget.charge(1 + backs.back().vars.size());
            }
        std::sort(backs.begin(), backs.end());
        size_t used = 0;
        for (auto f = row.begin(); f != row.end(); ++f) {
            if (f == np) continue;
            if (has_x(*f)) return false;
            budget.charge(1 + std::bit_width(backs.size()) * f->vars.size());
            auto i = std::lower_bound(backs.begin(), backs.end(), *f);
            if (i == backs.end() || *i != *f) return false;
            for (; i != backs.end() && *i == *f; ++i) ++used;
        }
        return used == backs.size();
    }

public:
    Remover(Problem &p, Budget &b, std::string &t)
        : problem(p), budget(b), text(t), rows(p.rows), dead(p.rows.size()) {
        int top = 0;
        for (int v : p.vars) top = std::max(top, v);
        uses.resize(top + 1);
        gone.resize(top + 1);
        column.assign(top + 1, -1);
        for (unsigned r = 0; r < rows.size(); ++r)
            for (const Form &f : rows[r])
                for (int v : f.vars) {
                    budget.charge();
                    if (uses[v].empty() || uses[v].back() != r) uses[v].push_back(r);
                }
    }

    size_t run() {
        std::queue<int> todo;
        std::vector<uint8_t> queued(uses.size());
        for (int v : problem.vars) {
            queued[v] = true;
            todo.push(v);
        }
        size_t count = 0;
        for (; !todo.empty(); todo.pop()) {
            const int x = todo.front();
            queued[x] = false;
            auto &def = uses[x];
            budget.charge(1 + def.size());
            std::erase_if(def, [&](unsigned r) { return dead[r]; });
            if (def.empty()) continue;
            if (!or_gate(x, def) && !one_value(x, def)) continue;
            text += (count ? " " : "g ") + std::to_string(x);
            ++count;
            gone[x] = true;
            for (unsigned r : def) {
                dead[r] = true;
                for (const Form &f : rows[r])
                    for (int v : f.vars) {
                        budget.charge();
                        if (gone[v] || queued[v]) continue;
                        queued[v] = true;
                        todo.push(v);
                    }
            }
        }
        if (count) text += " 0\n";
        std::erase_if(problem.vars, [&](int v) { return gone[v]; });
        size_t kept = 0;
        for (unsigned r = 0; r < rows.size(); ++r)
            if (!dead[r]) {
                if (kept != r) problem.rows[kept] = std::move(problem.rows[r]);
                ++kept;
            }
        problem.rows.resize(kept);
        return count;
    }
};

} // namespace

size_t remove_unused(Problem &problem, Budget &budget, std::string &text) {
    return Remover(problem, budget, text).run();
}

} // namespace GanakInt::circuit
