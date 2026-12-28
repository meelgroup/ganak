// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"
#include <array>
#include <cryptominisat5/solvertypesmini.h>

namespace GanakInt::project_enum {
using CMSat::Lit;
using Rows = std::vector<std::vector<Lit>>;
struct Price {
    uint32_t var;
    const mpq_class *pos, *neg;
};
struct Result {
    mpz_class models = 0;
    mpq_class mass = 0;
};

constexpr unsigned max_show = 128;
constexpr unsigned max_models = 8192;
struct Decline {};

// Every complete assignment uses one factor from each pair. A common
// denominator per pair lets the counting loops use only integer arithmetic.
struct ScaledPrices {
    std::vector<std::array<mpz_class, 2>> values;
    std::vector<unsigned> active;
    mpz_class denominator = 1;
    size_t bits = 1;

    ScaledPrices(const std::vector<uint32_t> &show, const std::vector<Price> &prices)
        : values(show.size(), {1, 1}) {
        for (const auto &p : prices) {
            const auto at = std::find(show.begin(), show.end(), p.var);
            if (at == show.end())
                throw Decline{};
            mpz_class d;
            mpz_lcm(d.get_mpz_t(), p.neg->get_den_mpz_t(), p.pos->get_den_mpz_t());
            auto &pair = values[at - show.begin()];
            pair[0] = p.neg->get_num() * (d / p.neg->get_den());
            pair[1] = p.pos->get_num() * (d / p.pos->get_den());
            denominator *= d;
            if (pair[0] != 1 || pair[1] != 1)
                active.push_back(at - show.begin());
            bits += std::max(mpz_sizeinbase(pair[0].get_mpz_t(), 2), mpz_sizeinbase(pair[1].get_mpz_t(), 2));
            if (bits > 1U << 20)
                throw Decline{};
        }
    }

    mpz_class product(const std::vector<uint64_t> &positive, uint64_t lane) const {
        mpz_class value = 1;
        for (auto index : active)
            value *= values[index][(positive[index] & lane) != 0];
        return value;
    }

    mpq_class mass(const mpz_class &numerator) const {
        mpq_class result(numerator, denominator);
        result.canonicalize();
        return result;
    }
};

// Two watch links per clause refer into the original, immutable literal
// vectors. Never move literals or append blocking clauses to the input.
class Search {
    static constexpr uint32_t end = UINT32_MAX;
    struct Link {
        uint32_t pos, next;
    };
    const Rows &rows;
    const std::vector<uint32_t> &show;
    const std::vector<Price> &prices;
    circuit::Budget &work;
    std::vector<uint32_t> head;
    std::vector<Link> watch;
    std::vector<int8_t> value;
    std::vector<Lit> trail;
    Result result;

    int eval(Lit l) const { return l.sign() ? -value[l.var()] : value[l.var()]; }

    void push(Lit l) {
        work.charge();
        value[l.var()] = l.sign() ? -1 : 1;
        trail.push_back(l);
    }

    void undo(size_t mark) {
        work.charge(trail.size() - mark);
        while (trail.size() > mark) {
            value[trail.back().var()] = 0;
            trail.pop_back();
        }
    }

    void attach(uint32_t id, uint32_t pos) {
        auto &list = head[rows[id / 2][pos].toInt()];
        watch[id] = {pos, list};
        list = id;
    }

    bool propagate(size_t q) {
        while (q < trail.size()) {
            work.charge();
            auto *link = &head[(~trail[q++]).toInt()];
            while (*link != end) {
                work.charge();
                const uint32_t id = *link, other = watch[id ^ 1].pos;
                const auto &c = rows[id / 2];
                const int val = eval(c[other]);
                if (val <= 0) {
                    size_t j = 0;
                    while (j < c.size()) {
                        work.charge();
                        if (j != other && eval(c[j]) >= 0)
                            break;
                        ++j;
                    }
                    if (j < c.size()) {
                        *link = watch[id].next;
                        attach(id, uint32_t(j));
                        continue;
                    }
                    if (val < 0)
                        return false;
                    push(c[other]);
                }
                link = &watch[id].next;
            }
        }
        return true;
    }

    // Build a tentative extension of the projected assignment in input order.
    // Once satisfied, a clause stays satisfied as we extend the trail. Thus
    // success proves a witness, while failure only triggers exact search.
    bool greedy() {
        for (const auto &c : rows) {
            Lit next;
            bool satisfied = false, have_next = false;
            for (auto l : c) {
                work.charge();
                const int state = eval(l);
                if (state > 0) {
                    satisfied = true;
                    break;
                }
                if (!state && (!have_next || l.var() > next.var())) {
                    have_next = true;
                    next = l;
                }
            }
            if (satisfied)
                continue;
            if (!have_next)
                return false;
            const size_t mark = trail.size();
            push(next);
            if (!propagate(mark))
                return false;
        }
        return true;
    }

    // With all shown variables fixed, one extension suffices. Try a
    // uniform completion first. A failed trial alone never proves UNSAT.
    bool witness(unsigned depth) {
        if (trail.size() == value.size())
            return true;
        bool all_false = true, all_true = true;
        Lit branch;
        for (const auto &c : rows) {
            bool yes = false, no = false;
            Lit free;
            for (auto l : c) {
                work.charge();
                int state = eval(l);
                if (state > 0)
                    yes = no = true;
                if (!state) {
                    free = l;
                    if (l.sign())
                        no = true;
                    else
                        yes = true;
                }
                if (yes && no)
                    break;
            }
            if (!yes && !no)
                return false;
            if (!no) {
                all_false = false;
                branch = free;
            }
            if (!yes)
                all_true = false;
            if (!all_false && !all_true)
                break;
        }
        if (all_false || all_true)
            return true;
        if (depth == 128)
            throw Decline{};
        const size_t mark = trail.size();
        for (auto l : {branch, ~branch}) {
            push(l);
            const bool ok = propagate(mark) && witness(depth + 1);
            undo(mark);
            if (ok)
                return true;
        }
        return false;
    }

    // Exhaust both values of every unassigned projection bit, including
    // variables absent from the clauses. Hidden witnesses never branch here.
    void visit(size_t i) {
        while (i < show.size()) {
            work.charge();
            const auto v = show[i++];
            if (value[v])
                continue;
            const size_t mark = trail.size();
            for (bool sign : {false, true}) {
                push(Lit(v, sign));
                if (propagate(mark))
                    visit(i);
                undo(mark);
            }
            return;
        }
        const size_t mark = trail.size();
        const bool found = greedy();
        undo(mark);
        if (!found && !witness(0))
            return;
        if (++result.models > max_models)
            throw Decline{};
        if (!prices.empty()) {
            mpq_class mass = 1;
            for (auto p : prices) {
                work.charge();
                mass *= value[p.var] > 0 ? *p.pos : *p.neg;
            }
            result.mass += mass;
        }
    }

  public:
    Search(const Rows &r, const std::vector<uint32_t> &s, const std::vector<Price> &p, circuit::Budget &b)
        : rows(r), show(s), prices(p), work(b) {}

    // Called with Ganak's range-checked CNF and unique sampling variables.
    std::optional<Result> count(uint32_t n, const std::vector<Lit> &fixed = {}) {
        if (show.size() > max_show || rows.size() > end / 2)
            return {};
        // Primary arrays: 2 heads, one assignment and one trail entry per
        // variable, 2 links per clause. Check before allocating any of them.
        const uint64_t bytes = (2 * sizeof(uint32_t) + sizeof(int8_t) + sizeof(Lit)) * uint64_t(n) +
                               2 * sizeof(Link) * uint64_t(rows.size());
        if (bytes > 192ULL * 1024 * 1024)
            return {};
        try {
            work.charge(4ULL * n + 3ULL * rows.size());
            head.assign(2 * n, end);
            watch.resize(2 * rows.size());
            value.assign(n, 0);
            trail.reserve(n);
            for (auto l : fixed) {
                if (eval(l) < 0)
                    return Result{};
                if (!eval(l))
                    push(l);
            }
            for (uint32_t i = 0; i < rows.size(); ++i) {
                const auto &c = rows[i];
                if (c.empty())
                    return Result{};
                if (c.size() == 1) {
                    if (eval(c[0]) < 0)
                        return Result{};
                    if (!eval(c[0]))
                        push(c[0]);
                } else {
                    if (c.size() > end)
                        return {};
                    attach(2 * i, 0);
                    attach(2 * i + 1, 1);
                }
            }
            if (propagate(0))
                visit(0);
            if (prices.empty())
                result.mass = result.models;
            return result;
        } catch (const circuit::OutOfBudget &) {
            return {};
        } catch (const Decline &) {
            return {};
        }
    }
};
} // namespace GanakInt::project_enum
