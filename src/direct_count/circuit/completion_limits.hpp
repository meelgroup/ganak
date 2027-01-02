// SPDX-License-Identifier: MIT
#pragma once

#include <cstdint>

namespace GanakInt::circuit::completion {

// Heuristics only. Tests lower these per invocation to exercise the same
// proof paths on exhaustively enumerable inputs. No process-wide switches.
struct Limits {
    unsigned shrink_core = 512;     // Core minimization can make one SAT call per coordinate.
    int occurrences = 512;          // Bound dense occurrence scans in small circuit recovery.
    unsigned local_bits = 512;      // Bound the depth of recursive BDD operations.
    unsigned choices = 16;          // Each comparison may simplify the entire residual.
    unsigned tuples = 4096;         // Each split tuple needs a pair of SAT calls.
    unsigned rejected = 256;        // A rejection additionally builds a fresh BDD.
    unsigned copy_units = 64;       // Amortize a second recovery over many pinned outputs.
    unsigned residual_tests = 64;   // Limit the failure indicators in each witness copy.
    unsigned wide_units = 64;       // Bound simultaneous output goals in the cofactor DAG.
    unsigned width = 128;           // Ordinary gate recovery charges quadratic work per row.
    unsigned link_width = 4096;     // Larger link-only inputs skip that quadratic recovery.
    unsigned max_width = 8192;      // Bound fan-in for sorting and rebuilding cofactor graphs.
    unsigned split_width = 128;     // Amortize incremental SAT setup on large failure disjunctions.
    unsigned hidden = 5;            // At most 32 copies of the parameter-dependent cone.
    unsigned degree = 4;            // Scan the larger occurrence list at most four times per probe.
    int probe_conflicts = 16;       // Cheap, optional unit learning on the larger conjunction.
    int case_conflicts = 500;       // Required UNSAT per case, one tenth of a normal SAT call.
    int conflicts = 5000;           // Limit any one ordinary SAT call, also capped by work.
    uint64_t link_work = 8'000'000; // Speculative link search gets at most 1/4 of remaining work.
    uint64_t relation_work = 16'000'000; // One shared cap across all comparison branches.
};

inline constexpr unsigned max_rounds = 32; // Bound copies, rejected sets and inclusion-exclusion depth.
inline constexpr unsigned max_intersections = 65536; // Bound nonempty subsets even for cheap cubes.

} // namespace GanakInt::circuit::completion
