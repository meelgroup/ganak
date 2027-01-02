// SPDX-License-Identifier: MIT
// Clause and literal order must change neither the answer nor the work of
// the projected counters. Answers are checked against brute force.
#include "src/direct_count/project/project_canonical.hpp"
#include "src/direct_count/project/project_hamming.hpp"
#include "src/direct_count/project/project_threshold.hpp"

#include <cstdlib>
#include <iostream>
#include <numeric>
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

// Directions in the greedy dependency order are hints. Test the actual
// remapping and the packed witness against independent scalar search on
// the original CNF, including variables with no occurrence.
unsigned check_reordered(std::mt19937 &random) {
    Formula f;
    const unsigned n = 4 + random() % 3;
    for (unsigned i = 0; i < n; ++i)
        f.show.push_back(f.fresh().var());
    std::vector<Lit> outputs;
    for (unsigned j = 0; j < 5; j++) {
        std::vector<Lit> inputs;
        for (auto v : f.show)
            inputs.emplace_back(v, random() % 2);
        auto output = f.fresh();
        outputs.push_back(output);
        link(f, inputs, 1 + random() % n, output);
    }
    f.add({outputs[0] ^ bool(random() % 2)});
    f.add({outputs[1], ~outputs[2], outputs[3]});
    f.add({~outputs[3], outputs[4]});
    f.fresh();
    std::vector<uint32_t> perm(f.vars);
    std::iota(perm.begin(), perm.end(), 0);
    std::shuffle(perm.begin(), perm.end(), random);
    for (auto &v : f.show)
        v = perm[v];
    for (auto &row : f.rows) {
        for (auto &l : row)
            l = Lit(perm[l.var()], l.sign());
        std::shuffle(row.begin(), row.end(), random);
    }
    std::shuffle(f.rows.begin(), f.rows.end(), random);
    CanonicalFormula canonical(f);
    circuit::Budget work(100000000);
    auto net = reduction::retry(canonical.get_clauses(), f.vars, f.show, work);
    if (!net)
        return 0;
    Packed packed(net->rows, net->n, work, net->rules);
    std::vector<uint64_t> ones(f.show.size());
    const unsigned size = 1u << f.show.size();
    uint64_t expected = 0;
    for (unsigned m = 0; m < size; m++) {
        std::vector<Lit> fixed;
        for (unsigned i = 0; i < f.show.size(); ++i) {
            bool bit = (m >> i) & 1;
            fixed.emplace_back(f.show[i], !bit);
            if (bit)
                ones[i] |= uint64_t(1) << m;
        }
        circuit::Budget reference(100000000);
        auto answer = Search(f.rows, {}, {}, reference).count(f.vars, fixed);
        require(answer.has_value(), "Reference search declined on permutation");
        if (answer->models != 0)
            expected |= uint64_t(1) << m;
    }
    const auto live = UINT64_MAX >> (64 - size);
    auto [yes, no] = packed.classify(net->show, ones, live);
    require(!(yes & ~expected) && !(no & expected) && !((yes | no) & ~live),
            "Wrong packed lane after reordering");
    return std::popcount(yes | no);
}

// Changing the sign of a wire is a change of vocabulary. Trace both
// directions of an exact-distance constraint through signed totalizers.
// There are too many points to accept an unrestricted enumeration here.
void signed_distance() {
    std::mt19937 local(42721);
    constexpr unsigned width = 32, distance = 2;
    for (unsigned round = 0; round < 72; ++round) {
        Formula f;
        // First test the unique signed copies. Then force the alternate
        // extraction route with inlining, duplicate copies, guards and
        // mixtures of the three variants.
        const unsigned style = round < 40 ? 0 : round < 64 ? 1 + round % 4 : 5;
        std::vector<Lit> guard;
        if (style == 3 || style == 4) {
            guard = {f.fresh(), ~f.fresh()};
            for (auto l : guard)
                f.add({~l});
        }
        std::vector<uint8_t> center;
        std::vector<Lit> input;
        for (unsigned i = 0; i < width; ++i) {
            const Lit x = f.fresh(), name = f.fresh() ^ bool(local() & 1);
            f.show.push_back(x.var());
            center.push_back(local() & 1);
            const Lit changed = x ^ bool(center.back());
            const unsigned variant = style == 4 ? 1 + i % 3 : style;
            if (variant == 1) {
                input.push_back(changed);
                continue;
            }
            if (variant == 2) {
                const Lit other = f.fresh();
                f.add({other, changed});
                f.add({~other, ~changed});
            }
            for (bool sign : {false, true}) {
                std::vector<Lit> row{~name ^ sign, changed ^ sign};
                if (variant == 3)
                    row.insert(row.end(), guard.begin(), guard.end());
                f.add(std::move(row));
            }
            if (variant == 5) {
                // A second signed name lies between the direct alias and
                // the distance circuit. Both signs can occur at each hop.
                const Lit copy = f.fresh() ^ bool(local() & 1);
                f.add({copy, ~name});
                f.add({~copy, name});
                input.push_back(copy);
            } else {
                input.push_back(name);
            }
        }
        f.add({~totalizer(f, input)[distance]});
        for (auto &l : input)
            l = ~l;
        f.add({~totalizer(f, input)[width - distance]});
        std::vector<unsigned> perm(f.vars);
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin(), perm.end(), local);
        for (auto &v : f.show)
            v = perm[v];
        for (auto &row : f.rows)
            for (auto &l : row)
                l = Lit(perm[l.var()], l.sign());
        const auto ball = domain::recognize(CanonicalFormula(f), 10'000'000);
        require(ball && ball->lo == ball->hi, "Lost signed distance bound");
        if (ball->lo == width - distance)
            for (auto &bit : center)
                bit ^= 1;
        require((ball->lo == distance || ball->lo == width - distance) && center == ball->center,
                "Incorrect signed distance certificate");
    }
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
    // Cleanup must preserve empty rows and leave the caller untouched.
    {
        Lit a(0, false), b(1, false);
        Formula f{2, {0}, {{}, {a, b, b}, {b, a}, {a, ~a, b}, {a, a}}};
        const CanonicalFormula copy(f);
        require(copy.get_clauses() == Rows{{}, {a}, {a, b}} && f.rows.size() == 5,
                "Invalid canonical clause cleanup");
    }
    {
        // The XOR result has further uses of both signs. Neither side
        // alone can own every occurrence until its consumer is placed.
        Lit use(0, false), x(1, false), a(2, false), b(3, false);
        Rows rows{{x, a, ~b}, {x, ~a, b}, {~x, a, b}, {~x, ~a, ~b}, {~use, x}, {~use, ~x}};
        circuit::Budget work(100000);
        auto rank = reduction::dependency_order(rows, 4, {2, 3}, work);
        require(rank[1] < rank[0], "Cannot schedule binate gate before its consumer");
    }
    {
        // A two-link signal between complementary cones is a boundary.
        Lit left(0, false), right(1, false), a(2, false), b(3, false), signal(4, false);
        Rows rows{{~a, ~b, left}, {a, right}, {b, right}, {~left, signal}, {~right, ~signal}};
        circuit::Budget work(100000);
        auto rank = reduction::dependency_order(rows, 5, {2, 3}, work);
        require(rank[4] < rank[0] && rank[4] < rank[1], "Lost two-link target");
    }
    // If the projected bit is true, the last clause is already satisfied
    // and x is pure. Guessing x=false would require both y and its negation.
    // The other lane forces x=false and must be rejected.
    {
        Lit x(0, false), y(1, false), bit(2, false), copy(3, false);
        Rows rows{{x, y}, {x, ~y}, {~x, copy}};
        std::vector<Threshold> gates{{copy.toInt(), 1, {bit.toInt()}},
                                     {(~copy).toInt(), 1, {(~bit).toInt()}}};
        circuit::Budget work(100000);
        Packed packed(rows, 4, work, gates);
        auto [yes, no] = packed.classify({2}, {1}, 3);
        require(yes == 1 && no == 2, "Lane-local witness failed");
    }
    std::mt19937 permutation(314159);
    unsigned certified = 0;
    unsigned answered[3] = {}, reduced[2] = {};
    for (int round = 0; round < 200; ++round) {
        auto f = generate(round % 2);
        const unsigned expected = brute(f);
        certified += check_reordered(permutation);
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
    std::cout << "reordered certified lanes " << certified << std::endl;
    require(certified > 1000, "Dependency order was never exercised");
    signed_distance();
    // Declining everywhere would pass the checks above.
    require(reduced[0] >= 20 && reduced[1] >= 30 && answered[2] == 200, "Counters declined too often");
}
