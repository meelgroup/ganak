// SPDX-License-Identifier: MIT
// Differential checks of exact projected counting under changes of encoding.
#include "src/direct_count/project/project_canonical.hpp"
#include "src/direct_count/project/project_hamming.hpp"
#include "src/direct_count/project/project_threshold.hpp"

#include <bit>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <string>

namespace {
using namespace GanakInt;
using namespace GanakInt::project_enum;
using Clause = std::vector<Lit>;
using Weights = std::vector<std::array<mpq_class, 2>>;
std::mt19937 rng(17023);
unsigned trial;
enum class Encoding { Subsets, Single, Twin, Chain, SignedChain, Guarded };
Encoding variant;

void require(bool ok, const char *why) {
    if (!ok) {
        std::cerr << "trial " << trial << ", variant " << unsigned(variant) << ": " << why << '\n';
        std::exit(1);
    }
}

struct Formula {
    uint32_t vars = 0;
    std::vector<uint32_t> show;
    Rows rows;
    std::optional<size_t> alias_clause;
    uint32_t nVars() const { return vars; }
    const auto &get_sampl_vars() const { return show; }
    const auto &get_opt_sampl_vars() const { return show; }
    const auto &get_clauses() const { return rows; }

    Lit fresh() { return Lit(vars++, false); }
    Lit alias(Lit input, bool inverted, const Clause &guard = {}) {
        alias_clause = rows.size();
        const auto copy = fresh() ^ inverted;
        for (bool sign : {false, true}) {
            auto clause = guard;
            clause.push_back(input ^ sign);
            clause.push_back(~copy ^ sign);
            rows.push_back(std::move(clause));
        }
        return copy;
    }
};

// Exhaust the projected bits. Test existential extension by plain unit scans
// and binary branching on an unsatisfied clause. No Ganak search, reduction,
// threshold assumptions or weights enter this oracle.
bool extension(const Rows &rows, std::vector<int8_t> value) {
    for (;;) {
        bool changed = false;
        int branch = -1;
        for (const auto &row : rows) {
            unsigned unknown = 0;
            Lit last;
            bool satisfied = false;
            for (auto l : row) {
                if (value[l.var()] < 0) {
                    ++unknown;
                    last = l;
                } else if (value[l.var()] != l.sign()) {
                    satisfied = true;
                    break;
                }
            }
            if (satisfied)
                continue;
            if (!unknown)
                return false;
            if (unknown == 1) {
                value[last.var()] = !last.sign();
                changed = true;
            } else if (branch < 0)
                branch = int(last.var());
        }
        if (changed)
            continue;
        if (branch < 0)
            return true;
        value[branch] = 0;
        if (extension(rows, value))
            return true;
        value[branch] = 1;
    }
}

uint64_t brute(const Formula &f) {
    uint64_t models = 0;
    for (unsigned m = 0; m < (1u << f.show.size()); ++m) {
        std::vector<int8_t> value(f.vars, -1);
        for (unsigned j = 0; j < f.show.size(); ++j)
            value[f.show[j]] = (m >> j) & 1;
        if (extension(f.rows, std::move(value)))
            models |= uint64_t(1) << m;
    }
    return models;
}

// Assert "at least k -> head" by enumerating the minimal true assignments,
// or by a one-way unary prefix counter. In the latter encoding auxiliary
// witnesses need not be unique. Two opposite implications define a gate.
void imply(Formula &f, const Clause &inputs, unsigned k, Clause head, bool sequential) {
    if (!sequential) {
        for (unsigned bits = 1; bits < (1u << inputs.size()); ++bits)
            if (unsigned(std::popcount(bits)) == k) {
                auto row = head;
                for (unsigned j = 0; j < inputs.size(); ++j)
                    if ((bits >> j) & 1)
                        row.push_back(~inputs[j]);
                f.rows.push_back(std::move(row));
            }
        return;
    }
    Clause previous;
    for (Lit x : inputs) {
        Clause next;
        for (unsigned j = 0; j < k && j <= previous.size(); ++j) {
            const auto y = f.fresh();
            next.push_back(y);
            if (j < previous.size())
                f.rows.push_back({~previous[j], y});
            if (j)
                f.rows.push_back({~x, ~previous[j - 1], y});
            else
                f.rows.push_back({~x, y});
        }
        previous = std::move(next);
    }
    head.push_back(~previous.back());
    f.rows.push_back(std::move(head));
}

struct Instance {
    unsigned width, radius;
    std::array<unsigned, 3> signs, needed;
    Weights weights;

    Clause inputs(unsigned signs) const {
        Clause in;
        for (unsigned i = 0; i < width; ++i)
            in.emplace_back(i, (signs >> i) & 1);
        return in;
    }

    // The reference uses subsets. The others use unary counters and vary
    // how a distance bound refers to the same projected bits.
    Formula encode(Encoding kind) const {
        Formula f;
        for (unsigned i = 0; i < width; ++i)
            f.show.push_back(f.fresh().var());
        Clause outputs{f.fresh(), f.fresh(), f.fresh()};
        for (unsigned j = 0; j < outputs.size(); ++j) {
            imply(f, inputs(signs[j]), needed[j], {outputs[j]}, kind != Encoding::Subsets);
            imply(f, inputs(~signs[j]), width + 1 - needed[j], {~outputs[j]}, kind != Encoding::Subsets);
        }
        f.rows.push_back({outputs[0], outputs[1]});
        f.rows.push_back({~outputs[1], outputs[2]});
        if (radius < width) {
            Clause diff = inputs(signs[0]);
            Clause guard;
            if (kind == Encoding::Guarded) {
                guard.push_back(f.fresh());
                f.rows.push_back({~guard.front()});
            }
            for (auto &x : diff) {
                if (kind == Encoding::Subsets)
                    continue;
                if (kind == Encoding::Twin)
                    f.alias(x, true); // A second independent spelling of this input.
                x = f.alias(x, kind == Encoding::SignedChain, guard);
                if (kind == Encoding::Chain || kind == Encoding::SignedChain)
                    x = f.alias(x, false);
            }
            imply(f, diff, radius + 1, {}, kind == Encoding::SignedChain);
        }
        f.fresh(); // An unused witness must not multiply a projected count.
        return f;
    }
};

struct Totals {
    unsigned cases = 0, ball = 0, cut = 0, retry = 0, changed = 0;
    uint64_t classified = 0;
} stats;

uint64_t check(const Formula &input, const Weights &weights, uint64_t expected) {
    ++stats.cases;
    CanonicalFormula f(input);
    const auto &show = f.get_sampl_vars();
    std::vector<Price> prices;
    for (unsigned i = 0; i < show.size(); ++i)
        prices.push_back({show[i], &weights[i][1], &weights[i][0]});
    std::shuffle(prices.begin(), prices.end(), rng);

    mpq_class mass = 0;
    std::vector<uint64_t> ones(show.size());
    const unsigned size = 1u << show.size();
    for (unsigned m = 0; m < size; ++m) {
        mpq_class product = 1;
        for (unsigned i = 0; i < show.size(); ++i) {
            unsigned bit = (m >> i) & 1;
            product *= weights[i][bit];
            ones[i] |= uint64_t(bit) << m;
        }
        if ((expected >> m) & 1)
            mass += product;
    }
    auto correct = [&](const std::optional<Result> &r) {
        return r && r->models == std::popcount(expected) && r->mass == mass;
    };
    circuit::Budget work(100'000'000);
    const auto &rows = f.get_clauses();
    require(correct(Search(rows, show, prices, work).count(f.nVars())), "scalar count or mass");
    HammingStats ball;
    if (auto result = count_hamming(f, prices, work, ball)) {
        require(correct(result), "Hamming count or mass");
        ++stats.ball;
    }
    threshold::Stats cut;
    if (auto result = threshold::count(f, prices, work, cut)) {
        require(correct(result), "threshold count or mass");
        ++stats.cut;
    }

    // Check individual assignments even when a fast counter declines. This
    // also checks the retry on formulas below the production size cutoff.
    for (bool retry : {false, true}) {
        auto net = retry ? reduction::retry(rows, f.nVars(), show, work)
                         : reduction::reduce(rows, f.nVars(), show, work);
        if (!net)
            continue;
        stats.retry += retry;
        Packed packed(net->rows, net->n, work, net->rules);
        const uint64_t live = UINT64_MAX >> (64 - size);
        auto [yes, no] = packed.classify(net->show, ones, live);
        require(!(yes & ~expected) && !(no & expected) && !((yes | no) & ~live), "wrong packed lane");
        stats.classified += std::popcount(yes | no);
    }
    return work.used();
}

// Signed permutations change both the projected bit pattern and prices.
// Keep show positions fixed to check their alignment after compaction.
uint64_t rename(Formula &f, Weights &prices, uint64_t expected) {
    std::vector<uint32_t> order(f.vars);
    std::iota(order.begin(), order.end(), 0);
    std::shuffle(order.begin(), order.end(), rng);
    std::vector<bool> phases(f.vars);
    for (unsigned i = 0; i < f.vars; ++i)
        phases[i] = rng() & 1;
    unsigned flip = 0;
    for (unsigned i = 0; i < f.show.size(); ++i) {
        if (phases[f.show[i]]) {
            flip |= 1u << i;
            std::swap(prices[i][0], prices[i][1]);
        }
        f.show[i] = order[f.show[i]];
    }
    for (auto &row : f.rows) {
        for (auto &l : row)
            l = Lit(order[l.var()], l.sign() != phases[l.var()]);
        std::shuffle(row.begin(), row.end(), rng);
    }
    std::shuffle(f.rows.begin(), f.rows.end(), rng);
    uint64_t result = 0;
    for (unsigned m = 0; m < (1u << f.show.size()); ++m)
        if ((expected >> m) & 1)
            result |= uint64_t(1) << (m ^ flip);
    return result;
}

// The implication is one-way. Check both choices of the hidden target,
// including the case where the body is false but the target is true.
void check_restored_rules() {
    for (unsigned n = 1; n <= 8; ++n)
        for (unsigned k = 1; k <= n; ++k) {
            Lit input(0, false), target(n + 1, true), fixed(n + 2, false);
            Threshold gate{target.toInt(), k, {}};
            for (unsigned i = 1; i <= n; ++i)
                gate.inputs.push_back(Lit(i, i % 2).toInt());
            Network net{n + 3, {{~fixed}, {input, ~fixed}}, {0}, {gate}};
            circuit::Budget budget(100'000);
            threshold::restore_hidden_rules(net, budget);
            require(net.rules.empty(), "short hidden rule was not expanded");
            for (unsigned mask = 0; mask < (1u << (n + 2)); ++mask) {
                auto value = [&](Lit l) { return bool((mask >> l.var()) & 1) != l.sign(); };
                unsigned hits = 0;
                for (auto lit : gate.inputs)
                    hits += value(Lit::toLit(lit));
                const bool valid = std::all_of(net.rows.begin(), net.rows.end(), [&](const auto &row) {
                    return std::any_of(row.begin(), row.end(), value);
                });
                require(valid == (hits < k || value(target)), "changed hidden implication");
            }
        }
}

// The projected variables have higher IDs than the definitions. The two
// complementary implications force target = (a and b), and target is true.
void check_threshold_retry() {
    Lit left(0, false), right(1, false), target(2, false), a(4, false), b(5, false);
    Formula f{6, {5, 4}, {{~a, ~b, left}, {a, right}, {b, right},
                           {~left, target}, {~right, ~target}, {target}}, {}};
    circuit::Budget budget(100'000);
    threshold::Stats stats;
    auto r = threshold::count(CanonicalFormula(f), {}, budget, stats);
    require(r && r->models == 1 && stats.outputs == 1, "failed to recover a reversed threshold");
}
} // namespace

int main(int argc, char **argv) {
    check_restored_rules();
    check_threshold_retry();
    const unsigned rounds = argc == 2 ? std::stoul(argv[1]) : 48;
    for (trial = 0; trial < rounds; ++trial) {
        Instance problem{};
        problem.width = 4 + rng() % 3;
        problem.radius = trial % 4 ? 1 + rng() % 2 : problem.width;
        for (unsigned j = 0; j < 3; ++j) {
            problem.signs[j] = rng();
            problem.needed[j] = 1 + rng() % problem.width;
        }
        problem.weights.resize(problem.width);
        for (auto &pair : problem.weights)
            for (auto &q : pair) {
                q = mpq_class(int(rng() % 10) - 3, 1 + rng() % 7);
                q.canonicalize();
            }
        const uint64_t reference = brute(problem.encode(Encoding::Subsets));
        for (auto encoding : {Encoding::Subsets, Encoding::Single, Encoding::Twin,
                              Encoding::Chain, Encoding::SignedChain, Encoding::Guarded}) {
            variant = encoding;
            Formula f = problem.encode(variant);
            require(brute(f) == reference, "encoder changed the projected truth table");
            auto work = check(f, problem.weights, reference);
            for (auto &row : f.rows)
                std::shuffle(row.begin(), row.end(), rng);
            std::shuffle(f.rows.begin(), f.rows.end(), rng);
            require(work == check(f, problem.weights, reference), "order changed canonical work");
            auto prices = problem.weights;
            auto expected = rename(f, prices, reference);
            check(f, prices, expected);
            if (variant == Encoding::Single && trial % 8 == 1) {
                // Reach the large-instance retry policy without changing
                // the projected formula or its exact weight.
                auto padded = f;
                padded.vars += 8193;
                check(padded, prices, expected);
            }

            // Duplicate clauses do not imply their converses. Repeated
            // literals and tautologies must not create spurious definitions.
            auto redundant = f;
            redundant.rows.push_back(f.rows.front());
            check(redundant, prices, expected);
            auto lit = redundant.rows.front().front();
            redundant.rows.front().push_back(lit);
            redundant.rows.push_back({lit, ~lit});
            check(redundant, prices, expected);

            // Break a single implication. Deliberately target one side
            // of an alias in some trials. Recompute the full truth table.
            auto bad = problem.encode(variant);
            const auto index = bad.alias_clause && (trial & 2) ? *bad.alias_clause : rng() % bad.rows.size();
            if (trial & 1) {
                auto &row = bad.rows[index];
                auto &l = row[rng() % row.size()];
                l = ~l;
            } else {
                bad.rows.erase(bad.rows.begin() + index);
            }
            const auto changed = brute(bad);
            stats.changed += reference != changed;
            check(bad, problem.weights, changed);
            prices = problem.weights;
            const auto permuted = rename(bad, prices, changed);
            check(bad, prices, permuted);
        }
    }
    std::cout << "cases " << stats.cases << " Hamming " << stats.ball << " threshold " << stats.cut
              << " retries " << stats.retry << " classified " << stats.classified << " changed "
              << stats.changed << std::endl;
    require(stats.ball && stats.cut && stats.retry && stats.changed, "missing coverage");
}
