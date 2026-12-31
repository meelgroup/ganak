// SPDX-License-Identifier: MIT
#include "choices.hpp"
#include "choice_layers.hpp"
#include "../elimination/count.hpp"
#include "../circuit/simplify.hpp"


namespace GanakInt::control {
namespace {
using namespace circuit;
struct Decline {};

struct Split {
    int n;
    Budget &work;
    Clauses rows, groups;
    std::vector<std::vector<unsigned>> use;
    std::vector<int8_t> values;
    Clause trail;
    unsigned leaves = 0;
    uint64_t patterns = 1;
    uint64_t price_words = 0;

    Split(int vars, Budget &b) : n(vars), work(b), use(2 * n + 1), values(n + 1) {}

    // Look for disjoint cliques of signed literals. Only a binary
    // (!x OR !y) certifies an edge. Occurrence counts guide selection.
    void prepare(const Clauses &input) {
        std::vector<int> marks(n + 1);
        unsigned high = 0;
        for (auto &src : input) {
            work.charge(1 + 2 * src.size());
            for (int l : src)
                if (l == 0 || l < -n || l > n) throw Decline{};
            Clause row = src;
            if (!normalize_clause(row, marks, false)) continue;
            for (int l : row) {
                auto &ids = use[n + l];
                ids.push_back(rows.size());
                high = std::max(high, unsigned(ids.size()));
            }
            rows.push_back(std::move(row));
        }
        if (high < 4 || (n > 100 && high < 20)) throw Decline{};
        // Only pair exclusions between frequent literals are useful.
        Clauses edges(2 * n + 1);
        const auto freq = [&](int x) { return use[n - x].size(); };
        for (const auto &row : rows) {
            work.charge();
            if (row.size() != 2) continue;
            int x = -row[0], y = -row[1];
            if (3 * std::min(freq(x), freq(y)) < high) continue;
            edges[n + x].push_back(y);
            edges[n + y].push_back(x);
        }
        Clause order;
        for (int x = -n; x <= n; ++x) {
            auto &nb = edges[n + x];
            if (nb.size() < 4) continue;
            if (nb.size() > 256) throw Decline{};
            work.charge(10 * nb.size());
            std::sort(nb.begin(), nb.end());
            nb.erase(std::unique(nb.begin(), nb.end()), nb.end());
            if (nb.size() >= 4) order.push_back(x);
        }
        if (order.size() < 10 || order.size() > 512) throw Decline{};
        auto before = [&](int x, int y) { return freq(x) == freq(y) ? x < y : freq(x) > freq(y); };
        std::sort(order.begin(), order.end(), before);
        std::vector<bool> taken(n + 1);

        for (int x : order) {
            if (taken[var_of(x)]) continue;
            Clause g{x};
            auto &nb = edges[n + x];
            Clause candidates(nb);
            std::sort(candidates.begin(), candidates.end(), before);
            for (int y : candidates) {
                if (taken[var_of(y)]) continue;
                work.charge(10 * g.size());
                const auto &a = edges[n + y];
                if (a.size() >= 4 && std::all_of(g.begin(), g.end(), [&](int z) {
                        return z != -y && std::binary_search(a.begin(), a.end(), z);
                    }))
                    g.push_back(y);
            }
            if (g.size() < 5) continue;
            if (patterns <= 1'200'000) patterns *= g.size() + 1;
            for (int y : g)
                taken[var_of(y)] = true;
            groups.push_back(std::move(g));
        }
        if (groups.size() < 2 || groups.size() > 32) throw Decline{};
    }

    int eval(int x) const { return x < 0 ? -values[-x] : values[x]; }
    bool pin(int x) {
        if (eval(x)) return eval(x) > 0;
        values[var_of(x)] = x < 0 ? -1 : 1;
        trail.push_back(x);
        return true;
    }
    bool propagate(size_t start) {
        for (size_t j = start; j < trail.size(); ++j)
            for (unsigned id : use[n - trail[j]]) {
                int last = 0;
                for (int l : rows[id]) {
                    work.charge();
                    if (eval(l) < 0) continue;
                    if (last || eval(l) > 0) {
                        last = n + 1;
                        break;
                    }
                    last = l;
                }
                if (!last || (last <= n && !pin(last))) return false;
            }
        return true;
    }

    // Keep every unassigned variable, even when its last clause was
    // satisfied. It contributes two models or the sum of its prices.
    mpq_class residual(const priced::Prices *prices) {
        unsigned open = n - trail.size();
        if (open > 512 || (n > 100 && 3 * open > unsigned(n))) throw Decline{};
        work.charge(n + rows.size());
        Clause id(n + 1);
        priced::Prices local;
        mpq_class factor = 1;
        if (prices) {
            // Each fixed price has one-word numerator and denominator.
            // Charge for both growing products and the final rational join.
            work.charge(2 * n * price_words + 4 * price_words * price_words);
            local.resize(open + 1);
        }
        int next = 0;
        for (int v = 1; v <= n; ++v) {
            if (!values[v]) {
                id[v] = ++next;
                if (prices) local[next] = (*prices)[v];
            } else if (prices)
                factor *= (*prices)[v][values[v] > 0].real;
        }
        Clauses sub;
        Clause line;
        for (const auto &row : rows) {
            bool sat = false;
            line.clear();
            for (int x : row) {
                work.charge();
                if (eval(x) > 0) {
                    sat = true;
                    break;
                }
                if (!eval(x)) line.push_back(x < 0 ? -id[-x] : id[x]);
            }
            if (sat) continue;
            if (line.empty()) return 0;
            sub.push_back(line);
        }
        ++leaves;
        std::string detail;
        if (prices) {
            if (!open) return factor;
            Projection mask(open + 1, 1);
            mask.front() = 0;
            auto mass = priced::count(open, sub, mask, local, work, detail);
            if (!mass) throw Decline{};
            return factor * mass->total.real;
        }
        auto f = simplify({open, std::move(sub)}, work);
        if (f.unsatisfiable) return 0;
        if (!f.formula.n) return mpz_class(1) << f.free;
        auto z = elimination::count(f.formula.n, f.formula.clauses, work, detail);
        if (!z) throw Decline{};
        return *z << f.free;
    }

    mpq_class sum(size_t i, const priced::Prices *prices) {
        if (i == groups.size()) {
            return work.limited(8'000'000, [&](Budget &) { return residual(prices); });
        }
        auto &g = groups[i];
        size_t start = trail.size();
        mpq_class total;
        // The extra branch is essential: a clique proves at most one,
        // never that any particular member must be true.
        for (size_t j = 0; j <= g.size(); ++j) {
            work.charge(1 + g.size());
            bool ok = true;
            for (size_t k = 0; k < g.size(); ++k)
                if (!pin(j == k ? g[k] : -g[k])) {
                    ok = false;
                    break;
                }
            if (ok && propagate(start)) {
                auto part = sum(i + 1, prices);
                if (prices) work.charge(4 * price_words * price_words);
                total += part;
            }
            while (trail.size() > start) {
                values[var_of(trail.back())] = 0;
                trail.pop_back();
            }
        }
        return total;
    }
};
} // namespace

std::optional<mpq_class> choices(unsigned n, const circuit::Clauses &rows, const priced::Prices *prices,
                                 circuit::Budget &work, std::string &detail, std::string *certificate) {
    if (n < 10 || n > 8192 || rows.size() > 30000) return {};
    try {
        work.charge(5 * n);
        Split s(int(n), work);
        s.prepare(rows);
        detail = "groups " + std::to_string(s.groups.size());
        if (prices) {
            if (prices->size() != n + 1) return {};
            // The product of both literal denominators is a common
            // denominator for every partial sum. The two numerator
            // lengths and one extra bit per variable also bound sums
            // over disjoint assignments after denominator clearing.
            uint64_t volume = n;
            work.charge(2 * n);
            for (unsigned v = 1; v <= n; ++v) {
                for (const auto &p : (*prices)[v]) {
                    if (p.imag != 0 || p.real <= 0) return {};
                    auto num = mpz_sizeinbase(p.real.get_num_mpz_t(), 2);
                    auto den = mpz_sizeinbase(p.real.get_den_mpz_t(), 2);
                    if (num > 64 || den > 64) return {};
                    volume += num + den;
                }
                if (volume > 32768) {
                    detail += " price volume";
                    return {};
                }
            }
            s.price_words = (volume + 63) / 64;
        }
        if (auto mass = layers::solve(int(n), s.rows, s.groups, prices, work, detail, certificate)) return mass;
        if (s.patterns > 1'200'000 || s.patterns * s.rows.size() > work.remaining()) return {};
        for (const auto &c : s.rows)
            if (c.empty() || (c.size() == 1 && !s.pin(c.front()))) return mpq_class(0);
        if (!s.propagate(0)) return mpq_class(0);
        auto z = s.sum(0, prices);
        detail += " residuals " + std::to_string(s.leaves);
        if (certificate) {
            // Checked mutex groups partition all Boolean assignments into
            // disjoint choices (including none). Residuals are independently
            // eliminated by the count-2 checker, not taken from this solver.
            std::string proof = "count 2\nCW " + std::to_string(s.groups.size()) + "\n";
            for (const auto &g : s.groups) {
                proof += std::to_string(g.size());
                for (int l : g) proof += " " + std::to_string(l);
                proof += '\n';
            }
            *certificate = std::move(proof);
        }
        return z;
    } catch (const Decline &) {
        return {};
    } catch (const circuit::OutOfBudget &) {
        detail += " work limit";
        return {};
    }
}
} // namespace GanakInt::control
