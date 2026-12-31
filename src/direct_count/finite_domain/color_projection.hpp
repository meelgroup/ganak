// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"
#include <array>

namespace GanakInt::finite_domain::color_projection {
constexpr unsigned max_vars = 8192, max_rows = 50000;
using Prices = std::vector<std::array<mpq_class, 2>>;

struct Answer {
    mpq_class mass;
    mpz_class models;
};

// One-based DIMACS. Only visible variables may carry non-unit prices.
std::optional<Answer> count(unsigned n, const circuit::Clauses &rows,
                             const circuit::Projection &visible, const Prices &prices,
                             circuit::Budget &work, bool alternate, std::string &detail,
                             std::string *certificate = nullptr);

// KW proposes only a partition. The checker derives the local codes,
// relations, pins, projection and prices again from the original input.
inline std::string bit_certificate(const circuit::Clauses &blocks) {
    std::string out = "count 2\nKW " + std::to_string(blocks.size()) + "\n";
    for (const auto &block : blocks) {
        out += std::to_string(block.size());
        for (int x : block) out += " " + std::to_string(x);
        out += '\n';
    }
    return out;
}
}
