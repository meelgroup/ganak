// SPDX-License-Identifier: MIT
#pragma once

#include "formula.hpp"

namespace GanakInt::circuit {

// Truth table over k inputs: bit r is the output for the input row r, in
// which input j has the value of bit j of r.
using Table = std::vector<uint64_t>;
constexpr int max_table_inputs = 10;
inline size_t table_words(size_t k) { return k <= 6 ? 1 : size_t(1) << (k - 6); }
inline bool table_bit(const Table &t, uint64_t row) { return t[row >> 6] >> (row & 63) & 1; }

// The clauses of a gate are equivalent to output <-> f(inputs). An AND gate
// (or NAND) has any number of input literals. Other gates have a truth table.
struct Gate {
    int output = 0;
    bool is_and = false;
    bool negated = false;      // AND gates: output = NOT AND(literals)
    std::vector<int> literals; // AND gates: output = AND(literals)
    std::vector<int> inputs;   // ascending input variables
    Table table;               // table gates only
    std::vector<uint32_t> clauses;

    bool is_parity() const;
    // The output for 64 input assignments at once.
    uint64_t evaluate(const std::vector<uint64_t> &values) const;
};

// A formula seen as gates and constraints. The gates are acyclic and use
// disjoint clauses, so every assignment of the leaves extends to exactly
// one assignment of the gate outputs. The model count of the formula is
// therefore the number of leaf assignments that satisfy the constraints.
struct Circuit {
    const Formula *formula = nullptr;
    std::vector<Gate> gates; // inputs before outputs
    std::vector<int> gate_of; // variable -> gate index, or -1 for a leaf
    std::vector<uint32_t> constraints;
    std::vector<int> leaves;
    // Per variable, a hash of its neighbourhood that is the same under any
    // renaming. Heuristics break ties with it instead of variable numbers.
    std::vector<uint64_t> hash;
};

// Any choice of definitions is exact. The heuristics only choose
// definitions that orient the circuit from the constraints to the inputs.
Circuit recover_gates(const Formula &formula, Budget &budget);

// A parity gate defines any of its variables in terms of the others, and
// recovery picks one by local readiness. That can make a primary input the
// output of a parity of deep signals, which hides cheap structure from the
// counting methods. Exchanging the output with a leaf input keeps the gate
// exact and the leaves and constraints as many. An exchange is kept when
// it shrinks the cones of the constraint variables and stays acyclic.
void reorient_parities(Circuit &circuit, Budget &budget);

// Orient complete definitions before propagating units. The returned
// circuit borrows residual, which holds the constraints after propagation.
std::optional<Circuit> recover_conditioned(const Formula &f, Formula &residual, Budget &budget);

} // namespace GanakInt::circuit
