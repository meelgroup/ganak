// SPDX-License-Identifier: MIT
#pragma once
#include "choices.hpp"
#include "../circuit/disjoint_sets.hpp"
#include "../elimination/count.hpp"
#include <map>
#include <set>
#include <sstream>

namespace GanakInt::control::layers {
namespace {
using namespace circuit;
using Bits = uint64_t;
struct Unsupported {};
inline void require(bool test) {
    if (!test) throw Unsupported{};
}

struct Block {
    std::vector<unsigned> positions;
    std::vector<Bits> output;
    std::vector<mpz_class> weight;
    unsigned index(Bits assignment) const {
        unsigned i = 0;
        for (unsigned j = 0; j < positions.size(); ++j)
            i |= ((assignment >> positions[j]) & 1) << j;
        return i;
    }
};

struct Machine {
    int n;
    const Clauses &groups;
    Budget &work;
    const priced::Prices *prices;
    std::vector<Clauses> layers;
    std::vector<std::set<int>> scope, private_vars;
    std::vector<std::array<mpz_class, 2>> scale;
    mpz_class denominator = 1;
    Clauses outside;
    Clause variables, pins, order;
    unsigned width = 0;
    uint64_t chunks = 1;
    bool closed;

    Machine(int count, const Clauses &actions, Budget &b, const priced::Prices *p)
        : n(count), groups(actions), work(b), prices(p), layers(actions.size()), scope(actions.size()),
          private_vars(actions.size()), closed(!p) {}

    // A literal implying a choice belongs to the same layer. This only
    // proposes a decomposition. Every clause must have one owner.
    void partition(const Clauses &rows) {
        const int steps = groups.size();
        require(steps >= 2 && steps <= 32);
        work.charge(steps * (n + rows.size()));
        std::vector<int> owner(n + 1, -1), choice(2 * n + 1, -1);
        for (int i = 0; i < steps; ++i)
            for (int x : groups[i])
                owner[var_of(x)] = choice[n + x] = i;
        for (const auto &row : rows)
            if (row.size() == 2)
                for (int j : {0, 1}) {
                    int group = choice[n + row[j]], v = var_of(row[1 - j]);
                    if (group >= 0 && owner[v] == -1) owner[v] = group;
                }
        for (int v = 1; v <= n; ++v)
            if (owner[v] >= 0) private_vars[owner[v]].insert(v);
        Clauses rest;
        for (const auto &row : rows) {
            work.charge(1 + row.size());
            int group = -1;
            for (int l : row) {
                int i = owner[var_of(l)];
                if (i < 0) continue;
                require(group < 0 || group == i);
                group = i;
            }
            if (group < 0) {
                rest.push_back(row);
                continue;
            }
            layers[group].push_back(row);
            for (int l : row)
                if (owner[var_of(l)] < 0) scope[group].insert(var_of(l));
        }
        // Layer interfaces form a path. Each bit is local to an end
        // or shared by two neighbors. No shortcuts or cycles.
        std::vector<Clause> belongs(n + 1);
        std::vector<std::set<int>> edges(steps);
        for (int i = 0; i < steps; ++i)
            for (int v : scope[i])
                belongs[v].push_back(i);
        for (int v = 1; v <= n; ++v) {
            if (owner[v] >= 0) continue;
            auto &a = belongs[v];
            if (a.empty()) variables.push_back(v);
            require(a.size() <= 2);
            if (a.size() == 2) {
                edges[a[0]].insert(a[1]);
                edges[a[1]].insert(a[0]);
            }
        }
        int first = -1;
        for (int i = 0; i < steps; ++i) {
            require(edges[i].size() == 1 || edges[i].size() == 2);
            if (edges[i].size() == 1) first = i;
        }
        require(first >= 0);
        for (int i = first; i != -1;) {
            int next = -1;
            for (int j : edges[i])
                if (order.empty() || j != order.back()) next = j;
            order.push_back(i);
            i = next;
        }
        require(int(order.size()) == steps);
        width = scope[first].size() / 2;
        require(width > 0 && width <= 60);
        for (int i : order)
            require(scope[i].size() == 2 * width);
        for (const auto &row : rest) {
            require(!row.empty());
            work.charge(1 + row.size() * steps);
            if (std::all_of(row.begin(), row.end(), [&](int l) { return belongs[var_of(l)].empty(); }))
                outside.push_back(row);
            else if (row.size() == 1)
                pins.push_back(row.front());
            else {
                int group = -1;
                for (int i : order)
                    if (std::all_of(row.begin(), row.end(),
                                    [&](int x) { return scope[i].contains(var_of(x)); })) {
                        require(group < 0);
                        group = i;
                    }
                require(group >= 0);
                layers[group].push_back(row);
            }
        }
        closed = closed && pins.empty();
        require(closed || width <= 20);
    }

    // Clear both literal denominators once. Bound two full state vectors
    // from the product of the sums of all scaled literal prices.
    void prepare_prices() {
        if (!prices) return;
        scale.resize(n + 1);
        mpz_class bound = 1;
        for (int v = 1; v <= n; ++v) {
            auto &p = (*prices)[v];
            mpz_class den;
            mpz_lcm(den.get_mpz_t(), p[0].real.get_den_mpz_t(), p[1].real.get_den_mpz_t());
            for (int j : {0, 1})
                scale[v][j] = p[j].real.get_num() * (den / p[j].real.get_den());
            denominator *= den;
            bound *= scale[v][0] + scale[v][1];
            auto bits = mpz_sizeinbase(bound.get_mpz_t(), 2);
            require(bits <= 5000);
            // Use 512-bit groups of limbs to score repeated state updates.
            chunks = (bits + 511) / 512;
            work.charge(8 * chunks + (mpz_sizeinbase(denominator.get_mpz_t(), 2) + 63) / 64);
        }
    }

    // Check an input tuple by unit propagation. If propagation stops
    // before fixing all bits we cannot certify a unique extension.
    void certify(const Clause &vars, const Clauses &cs, const Clause &in, const Clause &out,
                 std::vector<int8_t> &value, Block &block) {
        Clause inputs;
        for (unsigned j = 0; j < width; ++j)
            if (std::find(vars.begin(), vars.end(), in[j]) != vars.end()) {
                block.positions.push_back(j);
                inputs.push_back(in[j]);
            }
        require(inputs.size() <= 8 && vars.size() <= 64);
        work.charge(2 * width * vars.size());
        for (unsigned m = 0; m < (1u << inputs.size()); ++m) {
            for (int v : vars)
                value[v] = 0;
            for (unsigned j = 0; j < inputs.size(); ++j)
                value[inputs[j]] = (m >> j & 1) ? 1 : -1;
            bool changed;
            do {
                changed = false;
                for (const auto &row : cs) {
                    work.charge(1 + row.size());
                    int last = 0;
                    for (int l : row) {
                        int val = l < 0 ? -value[-l] : value[l];
                        if (val < 0) continue;
                        if (val > 0 || last) {
                            last = n + 1;
                            break;
                        }
                        last = l;
                    }
                    require(last != 0);
                    if (last <= n) {
                        value[var_of(last)] = last > 0 ? 1 : -1;
                        changed = true;
                    }
                }
            } while (changed);
            mpz_class product = 1;
            Bits bits = 0;
            work.charge((width + 2) * vars.size());
            for (int v : vars) {
                require(value[v] != 0);
                if (prices && std::find(inputs.begin(), inputs.end(), v) == inputs.end())
                    product *= scale[v][value[v] > 0];
                auto pos = std::find(out.begin(), out.end(), v);
                if (pos != out.end() && value[v] > 0) bits |= Bits(1) << (pos - out.begin());
            }
            block.output.push_back(bits);
            if (prices) block.weight.push_back(std::move(product));
        }
    }

    // Conditioning may disconnect the layer. State variables remain
    // explicit even if the selected action no longer mentions them.
    std::vector<Block> action(int i, int selected, const Clause &in, const Clause &out, mpz_class &factor) {
        work.charge(5 * n + layers[i].size());
        std::vector<int8_t> value(n + 1);
        for (int l : groups[i])
            value[var_of(l)] = (l == selected) == (l > 0) ? 1 : -1;
        for (const auto &row : layers[i])
            if (row.size() == 2)
                for (int j : {0, 1}) {
                    int x = row[j], y = row[1 - j];
                    if (value[var_of(x)] && (x > 0) != (value[var_of(x)] > 0) &&
                        private_vars[i].contains(var_of(y))) {
                        require(!value[var_of(y)] || (y > 0) == (value[var_of(y)] > 0));
                        value[var_of(y)] = y > 0 ? 1 : -1;
                    }
                }
        Clauses residual;
        DisjointSets sets(n + 1);
        for (const auto &row : layers[i]) {
            work.charge(2 * row.size());
            Clause live;
            bool met = false;
            for (int x : row) {
                if (!value[var_of(x)])
                    live.push_back(x);
                else if ((x > 0) == (value[var_of(x)] > 0)) {
                    met = true;
                    break;
                }
            }
            if (met) continue;
            require(!live.empty());
            for (int x : live)
                sets.join(var_of(x), var_of(live[0]));
            residual.push_back(std::move(live));
        }
        std::map<unsigned, std::pair<Clause, Clauses>> parts;
        for (int v : private_vars[i]) {
            if (value[v]) {
                if (prices) factor *= scale[v][value[v] > 0];
            } else
                parts[sets.find(v)].first.push_back(v);
        }
        for (int v : scope[i])
            parts[sets.find(v)].first.push_back(v);
        for (auto &c : residual)
            parts[sets.find(var_of(c.front()))].second.push_back(std::move(c));
        std::vector<Block> blocks;
        for (auto &[key, part] : parts)
            certify(part.first, part.second, in, out, value, blocks.emplace_back());
        return blocks;
    }

    mpz_class independent() {
        Clause rename(n + 1);
        unsigned size = variables.size();
        if (!size) return 1;
        for (unsigned j = 0; j < size; ++j)
            rename[variables[j]] = j + 1;
        for (auto &c : outside)
            for (int &x : c)
                x = x < 0 ? -rename[-x] : rename[x];
        std::string info;
        if (!prices) {
            auto z = elimination::count(size, outside, work, info);
            require(bool(z));
            return *z;
        }
        priced::Prices local(size + 1);
        Projection visible(variables.size() + 1, 1);
        visible.at(0) = 0;
        for (int v : variables)
            for (int b : {0, 1})
                local[rename[v]][b].real = scale[v][b];
        auto z = priced::count(size, outside, visible, local, work, info);
        require(z && z->total.real.get_den() == 1);
        return z->total.real.get_num();
    }

    struct Action {
        mpz_class factor = 1;
        std::vector<Block> blocks;
    };

    // Certify an orientation before allocating a state vector. For an
    // unweighted open-ended chain, the certificate alone suffices.
    mpz_class run() {
        const int first = order.front();
        Clause in;
        for (int v : scope[first])
            if (!scope[order[1]].contains(v)) in.push_back(v);
        require(in.size() == width);
        auto &end = scope[order.back()];
        for (int p : pins)
            require(end.contains(var_of(p)) && !scope[order[order.size() - 2]].contains(var_of(p)));
        auto first_word = in;
        mpz_class paths = 1;
        size_t cells = 0;
        std::vector<std::vector<Action>> plan;
        for (int i : order) {
            Clause out;
            for (int v : scope[i])
                if (std::find(in.begin(), in.end(), v) == in.end()) out.push_back(v);
            require(out.size() == width);
            auto &step = plan.emplace_back();
            for (size_t k = 0; k <= groups[i].size(); ++k) {
                Action a;
                int pick = k < groups[i].size() ? groups[i][k] : 0;
                a.blocks = action(i, pick, in, out, a.factor);
                if (closed) continue;
                for (const auto &b : a.blocks)
                    cells += b.output.size();
                require(cells <= 300000);
                step.push_back(std::move(a));
            }
            paths *= groups[i].size() + 1;
            in.swap(out);
        }
        if (closed) return paths << width;
        Bits mask = 0, want = 0;
        for (int p : pins) {
            auto bit = Bits(1) << (std::find(in.begin(), in.end(), var_of(p)) - in.begin());
            if ((mask & bit) && bool(want & bit) != (p > 0)) return 0;
            mask |= bit;
            if (p > 0) want |= bit;
        }

        const size_t count = size_t(1) << width;
        work.charge(count * width * chunks);
        for (const auto &step : plan)
            for (const auto &a : step)
                work.charge(count * (width + 2 + a.blocks.size() * (prices ? 5 + chunks : 1) + (prices ? chunks : 0)));
        std::vector<mpz_class> state(count, 1);
        if (prices)
            for (unsigned j = 0; j < width; ++j)
                for (size_t m = 0; m < count; ++m)
                    state[m] *= scale[first_word[j]][m >> j & 1];
        for (const auto &step : plan) {
            std::vector<mpz_class> next(count);
            for (const auto &a : step) {
                for (size_t m = 0; m < count; ++m) {
                    if (state[m] == 0) continue;
                    Bits z = 0;
                    mpz_class w;
                    if (prices) w = a.factor;
                    for (const auto &b : a.blocks) {
                        unsigned idx = b.index(m);
                        z |= b.output[idx];
                        if (prices) w *= b.weight[idx];
                    }
                    if (prices)
                        next[z] += state[m] * w;
                    else
                        next[z] += state[m];
                }
            }
            state.swap(next);
        }
        mpz_class total;
        for (size_t m = 0; m < count; ++m)
            if ((m & mask) == want) total += state[m];
        return total;
    }
};
} // namespace

inline std::optional<mpq_class> solve(int n, const Clauses &rows, const Clauses &groups,
                                      const priced::Prices *prices, Budget &work, std::string &detail,
                                      std::string *certificate = nullptr) {
    try {
        Machine m(n, groups, work, prices);
        m.partition(rows);
        m.prepare_prices();
        auto free = m.independent();
        for (unsigned pass = 0; pass < 2; ++pass) {
            try {
                mpq_class result(m.run() * free, m.denominator);
                result.canonicalize();
                detail += " verified layers, width " + std::to_string(m.width);
                if (certificate) {
                    std::ostringstream stream;
                    stream << "count 2\nSW " << m.order.size() << '\n';
                    auto emit = [&](const auto &xs) {
                        stream << xs.size();
                        for (int x : xs) stream << ' ' << x;
                        stream << '\n';
                    };
                    Clause in;
                    for (int v : m.scope[m.order.front()])
                        if (!m.scope[m.order[1]].contains(v)) in.push_back(v);
                    for (int i : m.order) {
                        Clause out;
                        for (int v : m.scope[i])
                            if (std::find(in.begin(), in.end(), v) == in.end()) out.push_back(v);
                        emit(groups[i]);
                        emit(m.private_vars[i]);
                        emit(in);
                        emit(out);
                        in.swap(out);
                    }
                    *certificate = stream.str();
                }
                return result;
            } catch (const Unsupported &) {
                std::reverse(m.order.begin(), m.order.end());
            }
        }
    } catch (const Unsupported &) {
    }
    return {};
}
} // namespace GanakInt::control::layers
