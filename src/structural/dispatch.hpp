// SPDX-License-Identifier: MIT
#pragma once
#include "api.hpp"

namespace ArjunNS { class SimplifiedCNF; }
namespace Structural {
struct Options {
    int milliseconds = 60000;
    int guarded = 1;
    int finite = 1;
    int affine = 1;
    int circuit = 1;
    bool colors = true;
};
Result coloring(unsigned nv, const Clauses& clauses, Deadline deadline, std::string& detail);
Result snapshot(unsigned n, Clauses clauses, const Options& opts, std::string& report);
Result try_count(const ArjunNS::SimplifiedCNF& cnf, const Options& opts, std::string& report);
}
