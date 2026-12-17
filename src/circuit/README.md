# Circuit and parity counting

Some counting benchmarks are Boolean circuits written as CNF: every gate
output gets a variable, the clauses of each gate define it from its
inputs (Tseitin encoding), and a few further clauses constrain some
signals, such as "this comparator outputs 1" or "these two words differ".
Others are systems of parity (XOR) equations whose clauses list every
forbidden assignment. In both cases most of the CNF is fully determined
by a small part of it. The leaves of a circuit fix every gate, and a
parity system's solution space is the null space of a matrix over GF(2).
Clause-level search does not see this and can time out on inputs that
have a few hundred free choices.

This counter recovers that structure and counts it directly:

- **Parity systems** (`affine.cpp`). The complete parity families become
  equations over GF(2). Gaussian elimination gives the solution space. The
  remaining clauses (at most 64) are counted over that space.
- **Circuits** (`gates.cpp`, `circuit.cpp`). Gate definitions are found
  semantically, oriented into an acyclic circuit, and the leaf assignments
  that satisfy the remaining clauses are counted with decision diagrams
  (BDDs). When one BDD over all leaves is too large, the count is split at
  a cut, using bit-parallel evaluation of the gates.

Before either runs, `simplify.cpp` applies count-preserving simplification,
including the removal of variables that only their own clauses define
(such as unused gate outputs), and splits the formula into independent
components. Each component is
counted by the first method that accepts it. The result is the exact model
count. If any component is declined, or the budget runs out, nothing is
reported and Ganak counts the CNF as usual.

## When it runs

It runs once, on the whole input, before Arjun preprocessing and before the
main search. It comes after the placement counter, the
grouped sweep and the finite-domain counter. `--circuitwork` (default
3·10^9) is the budget in work units, and 0 turns it off. The budget never
reads the clock: the same input and options give the same outcome, counted
or declined, on any machine and under any load. Every step charges units
roughly in proportion to its running time. In the BDD and cut phases, where
long attempts spend their time, a unit takes 20–50 ns on a current x86
core, so the default stops an attempt after one to three minutes. In
practice the budget is a safety net: the node limits below end every
attempt first. On the 700 Track 1 inputs the largest attempt used
1.0·10^9 units (6.8 s) and the largest count 2.7·10^8.

Most inputs are rejected quickly. On the 700 MC2023–2026 Track 1 inputs,
635 were declined. Half of the declines took under 0.06 s and 90% under
2.1 s. The slowest took 8.9 s. The cost is mostly gate recovery on inputs
with hundreds of thousands of clauses. Of the inputs develop solved within 60 s, none
would be pushed past 60 s by the time spent on a decline (develop time
plus decline time is at most 59.1 s).

**Modes.** It supports unweighted, unprojected model counting in the
default integer mode (`--mode 0`) only. It does not run on weighted
inputs, on projected inputs whose projection set excludes some variables,
on other `--mode` fields, on inputs with quantifier blocks, or with
`--compile`. It also does not run on components inside the search.
Weights would need weighted BDD and parity counts, and projection would
need existential quantification of the non-projected leaves; neither is
implemented here.

**Size limits.** The input must have at most 200000 variables, 10^6
clauses and 4·10^6 literals. A circuit may have at most 1024 leaves after
simplification, and at most 10% of its clauses may be constraints, unless
it has at most 32 leaves. Gate definitions have at most 10 inputs. A
parity system may have at most 64 other clauses, and its search at most
100000 nodes. BDDs have at most 2·10^6 nodes each and 6·10^6 nodes in
total per component, and a cut enumerates at most 2^21 models of one
side. Any limit declines the component.

## How generic it is

Nothing depends on benchmark names or on a fixed problem family. Gates are
recognized by what their clauses mean, not by their syntax: any set of
clauses that defines a variable from at most 10 others is a gate, whatever
its encoding (one clause per truth-table row, merged rows, AND/OR of any
width, XOR, majority, multiplexers). Parity families are recognized by
scope and parity alone.

On the 700 Track 1 inputs it counted 65 within 60 s, from all four
years. Develop did not solve 22 of them within 60 s: 18 circuits (MC2023
157, 158, 161, 170, 189; MC2024 139, 145, 167; MC2025 118–121, 131, 132,
136, 139, 141, 188) and 4 parity systems (MC2026 145, 147, 149, 151).
Every count with a reference matched it (develop within 60 s or one
hour). The cost of counting directly is a slowdown on inputs that
develop solves fast anyway: MC2025 138 takes 5.6 s instead of 0.7 s.

It declines when the constraints touch too many leaves at once for any
BDD or cut. Examples are inputs whose constraints are bilinear forms over
GF(2) (MC2024 142, 163, 164; MC2025 135, 146; MC2026 127). #159 counts
those with a Walsh–Fourier method that is not part of this counter.

## Sensitivity to the encoding

Gate recovery depends on what the clauses mean, not on variable names,
polarities or clause order: definitions are found from truth tables,
and the orientation visits variables by their distance from the
constraints and a hash of their neighbourhood. The BDD variable order
is a heuristic, however, and among symmetric leaves it still follows
the numbering. Measured with the counter alone (then with a 60 s time
budget) on the 22 inputs above, with MC2025 132 replaced by MC2026 119:

| Change to the CNF | Still counted directly | Count |
|---|---|---|
| Rename variables, flip polarities, reorder clauses and literals | 20 of 21, and MC2026 119 | unchanged |
| Add an AND or XOR definition of a random pair for 5% of the variables | 21 of 22 | unchanged |
| Replace the first two literals of 30% of the clauses of width ≥ 3 by a defined OR auxiliary (Tseitin split) | 0 of 22 | — |

After scrambling, MC2025 188 (30 symmetric leaves) declined because its
BDD outgrew the node limit. MC2026 119 declines in its original
numbering for the same reason, but was counted after scrambling.
Extra definitions are removed by simplification. A split hides the
definitions: the gate clause `o | t | ...` no longer defines o on its
own, so the gates become constraints. Every count that finished was
correct.

Other encoding changes can make the counter decline. These include
partial gate encodings (only one direction of a definition, as in
Plaisted–Greenbaum), gates with more than 10 inputs that are not AND/OR
or XOR, and preprocessing that eliminates gate outputs and leaves wide
clauses. A decline costs at most the budget and never changes the count.

## Why the count is exact

1. **Simplification.** Unit propagation, resolving binary clause pairs
   (`a or b` and `-a or b` give `b`), equivalences from cycles of binary
   implications, and duplicate-clause removal each keep the set of models,
   with the eliminated variables determined by the rest. A variable whose
   clauses D define it (for every assignment of the other variables of D,
   exactly one value satisfies D) is removed with D: every model of the
   other clauses extends to exactly one model. Variables that occur in no
   clause contribute a factor 2. Independent components multiply.
2. **Parity families.** The 2^(k-1) clauses over k variables that forbid
   the assignments of one parity are satisfied exactly by the assignments
   of the other parity, so they are equivalent to one GF(2) equation. An
   equation system of rank r over n variables has 2^(n-r) solutions or
   none. In the solution space every literal is an affine form in the free
   coordinates, so each remaining clause is a disjunction of affine
   equations. Unit disjunctions add equations, independent parts multiply,
   inclusion–exclusion counts a few disjunctions exactly, and a case split
   on an affine form partitions the space.
3. **Gate recovery.** A set D of clauses defines v when, for every
   assignment of the other variables of D, exactly one value of v
   satisfies D. This is checked on the truth table of D. Then D is
   equivalent to `v <-> f(inputs)` and does not restrict the inputs. Each
   clause belongs to at most one gate, and the gates are acyclic, so every
   assignment of the leaves extends to exactly one assignment of all
   variables that satisfies all gate clauses. The model count is
   therefore the number of leaf assignments that satisfy the remaining
   clauses (the constraints). Exchanging the output of a parity gate with
   one of its leaf inputs keeps this property, since a parity relation
   defines each of its variables from the others.
4. **Counting the leaves.** A BDD of the conjunction of the constraints
   over the leaves counts its satisfying paths exactly. In a cut, the
   coupling constraints depend on one side X only through the frontier
   signals, so the X models can be grouped by their frontier values, and
   the count is the sum over groups of the group size times the number of
   models of the other side with that frontier. The count per group uses
   64-bit integers only when it cannot overflow, and the sum uses GMP.

## Implementation and tests

`count.cpp` is the entry point (`count_cnf`). `simplify.cpp` does the
simplification and components. `affine.cpp` holds the GF(2) basis with an
undo trail and the residual search. `gates.cpp` finds definitions (truth
tables of clause groups by scope, AND/OR patterns), orients them top-down
from the constraints so that each clause defines at most one gate, breaks
cycles and reorients parity gates to shrink the constraint cones.
`circuit.cpp` splits the leaves into components and counts each one with a
BDD (`bdd.hpp`) or a cut. `Budget` (`formula.hpp`) counts the charged work
and stops the attempt when it exceeds the limit.

Run `ctest -R 'circuit_counts|CNF'` from the build directory. The unit
suite (`tests/circuit_counts.cpp`) compares simplification, parity
systems, random circuits in several encodings, word comparisons counted
only by cuts (with tiny BDD limits), random CNFs and a 100000-gate chain
with brute-force enumeration. The CNF fixtures `circuit_gates.cnf` and
`parity_system.cnf` check the counted path and the fallback with
`--circuitwork 0`. After changing this directory, run
`scripts/fuzz_circuit.py --num 500`, which compares `--circuitwork` with
random budgets against normal counting on random scrambled circuits,
word comparisons and parity systems.
