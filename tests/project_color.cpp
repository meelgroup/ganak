// SPDX-License-Identifier: MIT
#include "src/direct_count/project/color_witness.hpp"

#include <cstdlib>
#include <iostream>

namespace {
using namespace GanakInt;

unsigned brute(unsigned n, const circuit::Clauses &rows, const circuit::Projection &visible) {
    unsigned mask = 0;
    for (unsigned i = 1; i <= n; ++i)
        if (visible[i]) mask |= 1u << (i - 1);
    std::vector<bool> seen(1u << n);
    for (unsigned a = 0; a < (1u << n); ++a) {
        bool ok = true;
        for (const auto &row : rows) {
            bool sat = false;
            for (int l : row) sat |= bool(a >> (circuit::var_of(l) - 1) & 1) == (l > 0);
            if (!sat) {
                ok = false;
                break;
            }
        }
        if (ok) seen[a & mask] = true;
    }
    return std::count(seen.begin(), seen.end(), true);
}

} // namespace

int main() {
    std::mt19937 rng(170442);
    for (unsigned round = 0; round < 360; ++round) {
        const unsigned kind = round % 9;
        const unsigned k = kind == 3 || kind == 4 ? 4 : 3;
        const unsigned vertices = kind == 1 || kind == 2 ? 4 : 3, n = vertices * k;
        std::vector<int> names(n);
        std::iota(names.begin(), names.end(), 1);
        std::shuffle(names.begin(), names.end(), rng);
        for (int &v : names)
            if (rng() % 2) v = -v;
        auto at = [&](unsigned v, unsigned c) { return names[v * k + c]; };
        circuit::Clauses rows;
        circuit::Projection visible(n + 1);
        auto show = [&](unsigned v, unsigned c) { visible[circuit::var_of(at(v, c))] = 1; };
        for (unsigned i = 0; i < vertices; ++i) {
            rows.emplace_back(names.begin() + i * k, names.begin() + (i + 1) * k);
            for (unsigned j = 0; j < i; ++j) {
                if (vertices == 4 && i / 2 != j / 2) continue;
                if (i - j > 1 && rng() % 2) continue;
                for (unsigned c = 0; c < k; ++c) rows.push_back({-at(i, c), -at(j, c)});
            }
        }
        if (kind == 0 || kind == 1) {
            // Independent palettes in two disconnected components.
            for (unsigned i = 0; i < vertices - 1; i += 2) {
                show(i, 0);
                show(i + 1, 1);
            }
        } else if (kind == 2 || kind == 3 || kind == 4) {
            // Two options per shown row, or neither. Without explicit
            // exclusions both may be true, so the certificate must fail.
            for (unsigned i = 0; i < 2; ++i) {
                unsigned v = kind == 2 ? 2 * i : i, c = kind == 2 ? 0 : 2 * i;
                show(v, c);
                show(v, c + 1);
                if (kind != 4) rows.push_back({-at(v, c), -at(v, c + 1)});
            }
        } else if (kind == 5) {
            // A fully visible exactly-one row disallows "none".
            for (unsigned i = 0; i < k; ++i) {
                show(0, i);
                for (unsigned j = 0; j < i; ++j) rows.push_back({-at(0, i), -at(0, j)});
            }
        } else {
            for (unsigned v = 1; v <= n; ++v) visible[v] = rng() % 4 == 0;
            if (kind == 7) rows[rng() % rows.size()].front() *= -1;
            if (kind == 8)
                for (unsigned i = 0; i < 3; ++i)
                    rows.push_back({-names[rng() % n], -names[rng() % n]});
        }
        // One free shown and one free hidden variable.
        unsigned variables = n;
        if (round % 3 == 0) {
            visible.push_back(1);
            visible.push_back(0);
            variables += 2;
        }
        std::shuffle(rows.begin(), rows.end(), rng);
        for (auto &row : rows) std::shuffle(row.begin(), row.end(), rng);
        std::string detail;
        auto z = circuit::with_budget(100'000, detail, nullptr, [&](circuit::Budget &work) {
            return project_enum::color_witness(variables, rows, visible, work);
        });
        if ((kind <= 5 && bool(z) != (kind != 4)) || (z && *z != brute(variables, rows, visible))) {
            std::cerr << "Wrong projected count or eligibility in round " << round << '\n';
            return 1;
        }
    }
}
