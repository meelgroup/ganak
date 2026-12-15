// SPDX-License-Identifier: MIT
#pragma once
#include <chrono>
#include <gmpxx.h>
#include <optional>
#include <string>
#include <vector>

namespace Structural {
// Ordinary full model counting only. Each Boolean variable is counted,
// including any declared variable absent from the clauses. Signed, one-based
// literals with duplicates, tautologies and trailing zeros removed. A missing
// result means decline. The unmodified input is available to the next solver.
using Clauses = std::vector<std::vector<int>>;
using Deadline = std::chrono::steady_clock::time_point;
using Result = std::optional<mpz_class>;
Result witnesses(unsigned nv, const Clauses& clauses, Deadline deadline, std::string& detail);
Result incidence_count(unsigned nv, const Clauses& clauses, Deadline deadline, std::string& detail);
Result guarded(unsigned nv, const Clauses& clauses, Deadline deadline, std::string& detail);
Result finite(unsigned nv, const Clauses& clauses, Deadline deadline, std::string& detail);
Result affine(unsigned nv, const Clauses& clauses, Deadline deadline, std::string& detail);
}
