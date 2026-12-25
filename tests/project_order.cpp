// SPDX-License-Identifier: MIT
// Clause and literal order must change neither the answer nor the work of
// the projected counters. Answers are checked against brute force.
#include "src/direct_count/project/project_canonical.hpp"
#include "src/direct_count/project/project_hamming.hpp"
#include "src/direct_count/project/project_threshold.hpp"

#include <cstdlib>
#include <iostream>
#include <random>

namespace {
using namespace GanakInt;
using namespace GanakInt::project_enum;
std::mt19937 rng(1722026);

void require(bool ok, const std::string &message) {
    if (!ok) {
        std::cerr << message << '\n';
        std::exit(1);
    }
}

struct Formula {
    uint32_t vars = 0;
    std::vector<uint32_t> show;
    Rows rows;
    uint32_t nVars() const { return vars; }
    const std::vector<uint32_t> &get_sampl_vars() const { return show; }
    const std::vector<uint32_t> &get_opt_sampl_vars() const { return show; }
    const Rows &get_clauses() const { return rows; }

    Lit fresh() { return Lit(vars++, false); }
    void add(std::vector<Lit> row) { rows.push_back(std::move(row)); }
};

// Outputs of a totalizer: outputs[k] is implied by k + 1 true inputs.
std::vector<Lit> totalizer(Formula &f, const std::vector<Lit> &in) {
    if (in.size() == 1)
        return in;
    const auto middle = in.begin() + in.size() / 2;
    const auto a = totalizer(f, {in.begin(), middle}), b = totalizer(f, {middle, in.end()});
    std::vector<Lit> out;
    for (size_t k = 0; k < in.size(); ++k)
        out.push_back(f.fresh() ^ bool(rng() % 2));
    for (size_t i = 0; i <= a.size(); ++i)
        for (size_t j = 0; j <= b.size(); ++j) {
            if (i + j == 0)
                continue;
            std::vector<Lit> row{out[i + j - 1]};
            if (i)
                row.push_back(~a[i - 1]);
            if (j)
                row.push_back(~b[j - 1]);
            f.add(row);
        }
    return out;
}

// The target is true exactly if at least k inputs are.
void link(Formula &f, const std::vector<Lit> &in, size_t k, Lit target) {
    auto negated = in;
    for (auto &l : negated)
        l = ~l;
    f.add({~totalizer(f, in)[k - 1], target});
    f.add({~totalizer(f, negated)[in.size() - k], ~target});
}

// Projected inputs, their aliases, a bound on the changed aliases, and a
// small random formula over the outputs of a few thresholds.
Formula generate(bool ball) {
    Formula f;
    const unsigned n = 4 + rng() % 3;
    std::vector<Lit> names, outputs;
    for (unsigned i = 0; i < n; ++i)
        f.show.push_back(f.fresh().var());
    for (unsigned i = 0; i < n; ++i) {
        const Lit name = f.fresh(), x(f.show[i], rng() % 2);
        f.add({name, ~x});
        f.add({~name, x});
        names.push_back(name);
    }
    for (int i = 0; i < 3; ++i)
        outputs.push_back(f.fresh());
    if (ball)
        for (unsigned i = 0; i < n; ++i)
            for (unsigned j = 0; j < i; ++j)
                for (unsigned k = 0; k < j; ++k)
                    f.add({~names[i], ~names[j], ~names[k]});
    for (auto target : outputs) {
        std::vector<Lit> in;
        for (auto l : names)
            if (rng() % 4)
                in.push_back(l ^ bool(rng() % 2));
        if (in.size() < 2)
            in = names;
        link(f, in, 1 + rng() % in.size(), target);
    }
    for (int i = 0; i < 3; ++i)
        f.add({outputs[rng() % 3] ^ bool(rng() % 2), outputs[rng() % 3] ^ bool(rng() % 2)});
    return f;
}

unsigned brute(const Formula &f) {
    const std::vector<uint32_t> none;
    const std::vector<Price> prices;
    unsigned models = 0;
    // The plain search on the original rows is independent of the reduction.
    for (unsigned m = 0; m < 1U << f.show.size(); ++m) {
        std::vector<Lit> fixed;
        for (unsigned i = 0; i < f.show.size(); ++i)
            fixed.emplace_back(f.show[i], !(m >> i & 1));
        circuit::Budget work(1'000'000'000);
        const auto answer = Search(f.rows, none, prices, work).count(f.vars, fixed);
        require(answer.has_value(), "Reference search declined");
        models += answer->models != 0;
    }
    return models;
}

struct Outcome {
    std::optional<mpz_class> models;
    uint64_t work;
    size_t rules;
    bool operator==(const Outcome &) const = default;
};
Outcome run(const Formula &input, int route) {
    const CanonicalFormula f(input);
    const std::vector<Price> prices;
    circuit::Budget work(1'000'000'000);
    work.charge(CanonicalFormula::cost(input));
    HammingStats ball;
    threshold::Stats cut;
    std::optional<Result> result;
    if (route == 0)
        result = count_hamming(f, prices, work, ball);
    else if (route == 1)
        result = threshold::count(f, prices, work, cut);
    else
        result = Search(f.get_clauses(), f.get_sampl_vars(), prices, work).count(f.nVars());
    Outcome out{{}, work.used(), route ? cut.outputs : ball.thresholds};
    if (result)
        out.models = result->models;
    return out;
}
} // namespace

int main() {
    unsigned answered[3] = {}, reduced[2] = {};
    for (int round = 0; round < 200; ++round) {
        auto f = generate(round % 2);
        const unsigned expected = brute(f);
        std::vector<Outcome> first;
        for (int route = 0; route < 3; ++route) {
            first.push_back(run(f, route));
            const auto &got = first.back();
            answered[route] += got.models.has_value();
            if (route < 2)
                reduced[route] += got.models && got.rules;
            require(!got.models || *got.models == expected, "Wrong count in round " + std::to_string(round));
        }
        for (int i = 0; i < 4; ++i) {
            std::shuffle(f.rows.begin(), f.rows.end(), rng);
            for (auto &row : f.rows)
                std::shuffle(row.begin(), row.end(), rng);
            for (int route = 0; route < 3; ++route)
                require(run(f, route) == first[route], "Clause order changed route " + std::to_string(route));
        }
    }
    std::cout << "answered " << answered[0] << ' ' << answered[1] << ' ' << answered[2] << " with thresholds "
              << reduced[0] << ' ' << reduced[1] << '\n';
    // Declining everywhere would pass the checks above.
    require(reduced[0] >= 20 && reduced[1] >= 30 && answered[2] == 200, "Counters declined too often");
}
