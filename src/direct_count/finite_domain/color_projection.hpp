// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"
#include <array>

namespace GanakInt::finite_domain::color_projection {
using Prices = std::vector<std::array<mpq_class, 2>>;

struct Answer {
    mpq_class mass;
    uint64_t models;
};

// One-based DIMACS. Only visible variables may carry non-unit prices.
std::optional<Answer> count(unsigned n, const circuit::Clauses &rows,
                             const circuit::Projection &visible, const Prices &prices,
                             circuit::Budget &work, bool alternate, std::string &detail);
}
