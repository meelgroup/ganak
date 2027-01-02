# Exact parity, circuit and projected counting

Before Arjun and the main search, the CLI can call `count_cnf` on the whole
input. For ordinary counting, the [component dispatcher](../composition/README.md)
can also call it on independent blocks. Each call returns an exact
nonnegative integer or declines without modifying the caller's formula.

## Interface and budget

- Use `--mode 0` on unweighted CNFs. A null projection counts every
  variable. A non-null mask selects the visible variables using their
  one-based DIMACS indices. The other variables are existential.
- `main.cpp` excludes compilation and debug exports. `root_count.cpp`
  checks the mode, quantifier blocks and projection before dispatch.
  Weighted inputs have a [separate counter](../priced/README.md). When
  it declines an unprojected `--mode 1` input, `count_weighted` carries
  the weights through the circuit path (see "Weights" below).
- The default `--circuitwork 3000000000` grants the root counter a shared
  allowance of logical operations. Zero disables it. No clock is consulted for choosing
  a route or returning to ordinary search.
  Use an external runner for the overall wall or CPU limit.
- All components and encodings draw from the same allowance. The charges
  account for literal visits, truth-table rows, elimination operations,
  BDD operations and join visits. A forward simulation charges the number
  of blocks times the number of input slots, gate steps and output tests
  per block. A projected join charges the number of active factors plus
  the packed polynomial width in 64-bit chunks and one per visit. Units
  estimate work and have no guaranteed conversion to seconds. A completed
  partial result cannot escape after exhaustion.
- The input caps are 200,000 variables, one million clauses and four
  million literals. Individual methods have tighter limits. In particular
  the projected witness pass admits at most 384 visible variables. The
  separate parity projection pass can handle larger visible sets.

## Preserving equivalence across encodings

`and_tables.cpp` finds clauses with identical variable sets. A complete
table of a signed conjunction has one forbidden output for each input
row. Exactly one input row forbids the minority output value. These
checks justify replacing it by binary implications and one reverse
implication. Every full assignment is preserved. The implementation
checks fan-in two through eight and retains the original representation
as a fallback.

`inline.cpp` recognizes a single positive use of a signed OR output and
its three defining clauses. Replacing the use by the two input literals
and removing those clauses gives a unique extension to the removed
variable. This also preserves projection when the removed variable is
hidden. Two substitutions can share a use but their definitions must be
disjoint. The counter retries after inlining only when the original
attempt declined.

`simplify.cpp` propagates units, resolves binary implication cycles, and
removes unused outputs whose entire remaining neighbourhood proves a
unique extension. For projection it protects every representative with
a visible alias, including complemented aliases. An unused visible root
contributes a factor of two. Unused hidden variables contribute a factor
of one.

## Unprojected paths

The counts of independent components multiply. If any component cannot
be counted, its partial result is discarded.

- `affine.cpp` uses each complete forbidden parity family as a GF(2)
  equation. Elimination expresses literals as affine forms in the free
  coordinates. Residual clauses become disjunctions of affine equations.
  Undoable elimination, component splitting, inclusion-exclusion and case
  splits count that residual.
- `gates.cpp` and `circuit.cpp` verify local truth tables before orienting
  a circuit. Each assignment to its leaves extends uniquely through the
  acyclic gates. A BDD counts the leaf assignments satisfying the
  remaining constraints. A cut groups one side by the frontier signal
  values used by the other. When a shared literal satisfies all crossing
  clauses the corresponding assignments can be counted in bulk. The
  complement still has to satisfy every crossing clause.
- A unit on a gate output can obscure the gate after propagation. A
  second path recovers definitions before applying the pins. It
  orients parity gates using fanout that reaches the pins. Unused
  definitions should have little influence on this choice.
- `quadratic.cpp` lifts supported signals to multilinear polynomials
  over GF(2). For a bipartite graph of quadratic terms, fixing one
  side Y gives linear systems A(Y)X = b(Y). Consistency requires each
  zero row combination of A to have zero right-hand side. With m rows
  and rank r, there are 2^(m-r) zero row combinations. Multiplying by
  2^(|X|-m) yields the correct multiplicity. The implementation sums
  indicators of affine conditions for small blocks and also handles
  intersections of affine tests directly. Equal terms retain their
  multiplicities. Unsupported lifts and large expansions decline.
- `forward.cpp` compiles certified AND and XOR definitions in dependency
  order. The definition proofs may overlap. All unused clauses remain
  explicit tests. Enumeration evaluates blocks of 8,192 assignments in
  parallel, specializes disjoint input prefixes when useful and restores
  the multiplicity of free inputs. The active support limit is 35.

## Weights

`count_weighted` returns the sum over the models of the product of their
literal weights, for unprojected rational weights on any variables. Each
weight pair is scaled to integers, and the product of the scales divides
the integer result at the end.

- `simplify.cpp` keeps weighted variables out of definition removal,
  since a removed definition would lose its weight. A merged literal
  gives its weights to its representative, a fixed literal multiplies a
  constant factor, and so does a free weighted variable (by the sum of its
  two weights). A component without a weighted variable takes the
  unprojected paths above. The others go to the circuit path only.
- A weighted leaf is a BDD level with those two weights. A weighted gate
  output is an observer: a level of its own directly below the last
  level of its support, with `level <-> gate` conjoined. The weighted
  count is then the mass of the BDD: the sum over the assignments of its
  levels, a level that a path skips contributing the sum of its weights.
- Which order keeps the observers small is not known beforehand. With
  observers every candidate order and its reverse is tried, first under
  1/64 and 1/8 of the node limit and then under the limit. The first
  probe of a component stops before the last step, and the final BDD of
  a component after its cuts has only the last step. All attempts of a
  last step share one full node limit, and the total node allowance is
  that of the unweighted path, so a decline costs about the same.
- In a cut, observers over X alone are evaluated with each enumerated X
  model, and a frontier group holds the mass of its models instead of
  their number. Observers over Y alone or over both sides are levels of
  the coupling BDD, and those over both sides add their X-side inputs to
  the frontier. Leaves that only observers read join Y. The bulk part is
  a product of the two sides' masses if no observer reads both sides, and
  otherwise the mass of one BDD over all leaves.
- The second path (definitions recovered before the pins) multiplies in
  the weights of the pinned variables. The quadratic and forward methods
  do not carry weights, and the parity reorientation stops after its base
  amount of work.
- `root_count.cpp` treats a result of zero as a decline unless
  propagation proved the formula unsatisfiable, because a zero weight
  leaves the satisfiability open.
- Mass arithmetic is charged by the size of the numbers. The memory of
  the masses of one BDD is bounded before they are computed.

## Counting distinct projections

Two complementary methods share one work allowance. They never multiply a
projected answer by the number of hidden witnesses.

### Local witnesses and shared inputs

`projected.cpp` removes hidden variables whose opposite occurrences all
resolve to tautologies. No fixed assignment to the remaining variables
can force both signs. The other clauses are grouped by connectivity
through hidden variables.

If every occurrence of a hidden literal l has the form (l OR A) with A
already determined, set l true exactly when one such A is false. In
that case every extension requires l. Otherwise setting it false
satisfies all occurrences of its opposite sign and leaves the first
group true. This preserves the existence of an extension. Verified
functional gates supply additional steps. Every leftover clause is
checked after substitution.

Each part's BDD has a shared prefix and private suffix. For a fixed
prefix the private visible counts multiply because their variables are
disjoint. Synchronized traversal sums over the shared inputs once.
A global Hamming-weight condition can instead be carried by a polynomial
of private counts. A candidate signed symmetric function is accepted
only after rebuilding it in the same BDD manager and proving root
identity. A few matching samples cannot certify it. Signed high edges above the
maximum accepted degree are skipped. The remaining degree allowance is
part of the memoization key whenever it can still restrict a suffix.

### Parity constraints across local clauses

`image.cpp` extracts complete parity families of width at most 16,
retaining extra forbidden assignments. Eliminate hidden XOR-only
variables first, then visible XOR-only variables. Variables used in
ordinary clauses remain. Free visible coordinates contribute a factor
of two each. For fixed values of these coordinates, triangularity makes
the visible pivot values depend on the residual assignment through
linear forms. Those forms and the visible residual bits are sufficient
to distinguish projections. The pass retains a basis of them modulo
the residual equations.

A layered graph records assignments to the live variables in the
short constraints. Long XORs label edges with parity contributions.
For each path the number of prefixes is nondecreasing. Cut at the
first edge that crosses a chosen prefix threshold, or at the last edge
if none does. This partitions complete paths. Join prefix and suffix
walks with matching parity contributions at each cut. For an injective
projection, multiplicities suffice. Otherwise collect the full
observation bit vectors across all joins and count distinct values.
Equality uses the entire key, so hash collisions do not change a count.

The residual graph admits at most 2,048 variables and 300,000 states.
Long parity checks and non-injective observations each have a 128-bit
limit. There are also bounds on live variables, partial walks and
stored images. A limit causes a decline.

## Testing

Configure with `-DENABLE_TESTING=ON`, build, and run

```sh
ctest --output-on-failure -R 'circuit_counts|parity_projection|projected_counts|and_tables|CNF'
```

The tests cover signed permutations, duplicate literals, tautologies,
partial tables, visible aliases, disconnected components, pinned outputs,
forward evaluation, guarded cuts and small projected CNFs against
exhaustive enumeration. The AND test enumerates every full-scope relation
on three and four variables. The repository's `scripts/fuzz_circuit.py`
compares different root budgets with ordinary Ganak on generated CNFs.
The weighted path is checked against enumeration with weights on leaves
and gate outputs (zero and negative ones included), small limits that
force cuts with observers on either side and across, and the pinned
path. `scripts/fuzz_circuit_weighted.py` compares `--mode 1` with and
without the circuit path, and with enumeration up to 18 variables.

Encoding changes may still alter gate orientation, BDD order, graph width
or admission under a limit. Partial definitions, deeply nested split
clauses, wide separators and high-degree relations can still lead to
fallback. No sampling or approximate result is used.

## Additional exact reductions

The OR rewrite can repeat for up to 16 rounds. Every round remaps the
projection mask. A failed trial leaves the input view intact.

`affine_recovery.hpp` handles dense groups of clauses with the same
support of at most 16 variables. The forbidden words describe a local
relation. Differences from an allowed origin give a basis for its affine
hull. All valid linear equations can be imposed simultaneously. Forbidden
words inside that hull remain as nonlinear exclusions, expressed in
independent coordinates. A separate reduction can shorten guarded copies
of a clause after proving that the remaining guards are jointly
inconsistent. Both reductions preserve the full assignments, including
the multiplicities of any unconstrained guard variables.

When deterministic witness scheduling stalls, a bounded retry can use
up to 16 hidden roots per factor. It checks all remaining constraints,
then existentially quantifies those roots before counting visible tuples.

`projected_separators.hpp` can remove up to four clauses leaving blocks
of at most 18 variables each. For one local visible tuple it computes
all masks of boundary clauses that a single hidden witness can satisfy.
Only inclusion-maximal masks are needed. The histogram counts a visible
tuple exactly once under its entire family of masks. When joining blocks,
choose one mask per block before taking their union. Taking a union over
different hidden witnesses in the same block would accept incompatible
choices. The projected counter also caps partition attempts and work on
these retries.
