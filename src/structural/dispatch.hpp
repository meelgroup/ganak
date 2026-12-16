// SPDX-License-Identifier: MIT
#pragma once
#include "api.hpp"

#include "root.hpp"
namespace Structural {
struct Options {
    int milliseconds = 60000;
    int guarded = 1;
    int finite = 1;
    int affine = 1;
    int circuit = 1;
    bool sets = false;
    Deadline dense_end{};
};
// Valid only for a partition of the original unconditioned formula.
// Each clause in the remaining problem uses dense 1-based signed indices.
struct Remainder {
    unsigned nv=0;
    unsigned completed=0;
    Clauses clauses;
    mpz_class multiplier=1;
    std::string routes;
};
Result snapshot(unsigned n, Clauses clauses, const Options& opts, std::string& report);
Result try_count(RootFormula&& input, const Options& opts, std::string& report, Remainder* partial=nullptr);
}
