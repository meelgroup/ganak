// SPDX-License-Identifier: MIT
#pragma once
#include "../api.hpp"
#include <array>

namespace Structural {
// Only a certified dense small-label system may use the optional later
// deadline, after lifting and initial validation finish within end.
// Complete weighted assignments only. weights[v-1][0/1] is the exact
// rational weight of DIMACS variable v when false/true respectively.
std::optional<mpq_class> finite_weighted(
    unsigned nv, const Clauses& clauses,
    const std::vector<std::array<mpq_class,2>>& weights,
    Deadline end, std::string& detail,Deadline extended={});
// Count each extendible assignment to show exactly once, with prices
// only on those variables. An empty prices vector means all unit prices.
std::optional<mpq_class> finite_projected(
    unsigned nv,const Clauses& clauses,const std::vector<bool>& show,
    const std::vector<std::array<mpq_class,2>>& weights,Deadline end,std::string& detail,Deadline extended={});
}
