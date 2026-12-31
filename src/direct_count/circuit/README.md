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
  Weighted inputs have a [separate counter](../priced/README.md).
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

## Guarded assignments

After ordinary whole-input and component methods decline, the CLI can
spend the remaining circuit allowance on the original short clauses.
Two complementary guarded equalities define a selection. The two
implications under each guard must both be present. Only acyclic
definitions with unit tests left over qualify for the extended sweep.
The evaluation covers every active input assignment in blocks of 8192.
It charges the full schedule before allocation and omits speculative
prefix recompilation. The work report for `mux` covers this last trial
alone. Earlier circuit and composition work stays charged.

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

### Signed gate products

After an unsuccessful whole-formula projected circuit attempt, the CLI
can use the remaining circuit budget for `count_products`. This path
also accepts strictly positive rational weights on visible variables,
using leftover work from the priced counter.

Gate recovery protects the visible leaves. If a hidden leaf is forced by
local tests involving already determined values, a truth table can
supply its definition. A row permitting neither bit is assigned an
arbitrary value only while keeping the original constraints. All hidden
bits must then be determined by the visible tuple. Hence, after tracking
aliases and free visible variables, ordinary counts suffice.

A local predicate lies inside the Cartesian product of its projections.
Equal cardinalities certify equality. Recursively use this identity on
the predicate or, with subtraction, on its complement. The identity
holds pointwise even when the underlying gates share inputs. Each term
retains only the needed gate definitions and pins the other unit-priced
outputs. Count with exact rational arithmetic or simplify integer terms,
combine identical residual CNFs with signed coefficients, and use factor
elimination. Every attempt must finish in full before returning a mass.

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

### Projected bucket sweep

For at most 8,192 variables, 32,768 clauses and 24 literals per clause,
try a hidden split after simplifying the formula. Choose a control by
maximizing the smaller binary implication reach of its two signs. On
both sides of the split, repeat simplification and restore all visible
coordinates, including their original signs, pins and aliases.

To find a narrow order, omit conjunction trees from the ordering graph
and compare breadth-first orders from opposite peripheral vertices.
Place omitted gates near the last of their inputs. Evaluate every clause,
including the ones omitted from the ordering graph. Bucket BDD factors
by the first hidden level in their support. Join a bucket before ORing
the two cofactors at its level. This eliminates each hidden variable
after all its occurrences have been processed. The reverse visible
order lets successive factors reuse suffixes.

Translate both projected relations into a common BDD on the visible
coordinates. Count their union to avoid double counting tuples admitted
by both signs of the cut. Allow 4 million nodes per branch, 2 million
in the union and 32 million work units from the shared circuit allowance.

### Grouped visible order

A further circuit retry handles a single projected factor with at most
eight hidden roots and 96 visible bits. It requires two or more
nontrivial connected components of the visible co-occurrence graph
and at least one isolated bit. These groups only choose the BDD order.
Hidden variables can couple the groups, so no independence is assumed.

Place the hidden roots first. Attach an isolated visible bit to the
front of a component if it reaches just that component via a hidden
neighbour. Put the remaining isolated bits before the other components.
Sort components by increasing size and their members by decreasing
occurrence count. Compile the complete relation, then repeatedly OR the
low and high cofactors while a prefix level remains. Divide the resulting
BDD count by the number of assignments to the now-unused prefix, and
restore any free visible bits. This retry uses up to 12 million nodes
and 64 million work units. Both BDD retries limit their ITE caches to
2^20 entries.

### SAT certificates for projected counts

After the other unweighted projected circuit attempts decline, CLI
builds with CaDiCaL can try a certificate. This spends at most 64 million
charged operations from the unused circuit allowance. The main search
applies to at most 20,000 variables, 65,536 clauses, 128 literals per
clause and 512 occurrences per variable. Beyond the variable or clause
limit the binary link test can run on up to 65,536 variables, 262,144
clauses, 1,048,576 literals and 4,096 literals per clause. Wider inputs
have a separate, restricted attempt as described below.

* Delete clauses blocked on hidden pivots. A model of the residual after
  erasing the visible literals handles every visible assignment. Restore
  deleted clauses in reverse by flipping a hidden pivot when needed.
* Look for a single binary link whose two variables do not occur together
  in any other row. Delete the link and prove total projection by removing
  hidden variables whose cross-resolvents are all tautological. Restore
  in reverse, since no assignment to the other variables can require both
  polarities at once. Every excluded visible tuple must now have a witness
  falsifying the link in the relaxed formula. Set either link literal
  false and derive necessary visible constraints by propagation and
  projection-preserving simplification. Only UNSAT of those constraints
  together with the original formula proves they describe exactly the
  excluded tuples. Count them by ordinary simplification and subtract
  from the full domain. Decline if residual clauses remain. On the main
  search this test uses at most eight million units and a quarter of the
  remaining budget.
* Otherwise, recover total acyclic gates on the original rows, with every
  visible variable an input. For several residual tests, try up to 32
  fixed assignments to the hidden inputs. One solver looks for a visible
  tuple missed by all assignments. A second solver either extends that
  tuple to a new witness or proves a cube of rejected inputs from failed
  assumptions. Block up to 32 such cubes. Once the first solver proves
  that no missed tuple remains outside their union, subtract its exact
  size by inclusion-exclusion. Prune incompatible intersections and
  decline if more than 65,536 nonempty intersections are needed.
* Try a constant or a two-entry table indexed by a neighbouring visible
  bit for each hidden input. A SAT instance looks for a violated residual
  clause, enforcing all gate definitions. Each counterexample adds a new
  copy of the input constraints to a second solver, sharing only the
  table entries. At most 32 such examples are used. Only UNSAT of the
  violation check proves totality.
* More than 64 unit tests can indicate many copies of one circuit.
  Look for conjunctions of parity comparisons against the same visible
  inputs. Try copying those visible bits to the hidden inputs. Select
  the definitions needed by the units. Split their rows into components
  joined by hidden variables and check that every component projects
  to true with a BDD. Each component has at most 1,024 variables, 4,096
  clauses and 64 circuit inputs. Use up to three million nodes before
  projection and 262,144 afterwards.

  Signed incidence colours propose a variable order. Reuse a projection
  only for exactly equal renamed clauses and projection masks. Share a
  hidden witness only if the corresponding signed visible inputs also
  agree. Try identifying matching gates in the remaining circuit. Recheck
  this restriction by hidden blocking with all component variables fixed.
  Finally require UNSAT of the remaining clauses together with a
  violation of the single linking test. This proves a full projection.
* For more than 64 residual clauses, skip the fixed-assignment and
  table searches.
  There and after failed witness synthesis, try a single guard. Keep only
  gates defined by visible bits and earlier retained gates. A complementary
  pair of binaries can define a constant. If the remaining clauses read
  these gates only through a single signed literal `g`, prove that the
  residual with `g` true admits a witness for every visible tuple by the
  hidden blocking test. No hidden variable of that residual occurs in a
  retained gate.

  Enumerate visible tuples under `g` false, splitting on every visible bit
  read by the residual and on those feeding several direct inputs of the
  guard gate. A SAT witness for the residual accepts every tuple agreeing
  on the bits it reads. Otherwise block only the current split tuple and
  subtract its exact multiplicity. A BDD on the remaining inputs of the
  guard counts that tuple's completions, with bits outside the guard
  accounted for by a power of two. Rejected tuples are disjoint. Only
  UNSAT of the enumeration solver closes the cover. Limits are 4,096
  tuples, 256 rejected tuples and 512 levels and 262,144 nodes per BDD.

  If the 512-level bound precludes this enumeration, try to match the
  projections onto their shared visible bits directly. On the gate side
  force the guard false. On the residual side try at most 16 comparison
  branches, one at a time. Simplify while preserving the shared inputs,
  delete clauses blocked on the other variables, then compare all renamed
  rows and the exact signed shared inputs. Equality for any branch
  suffices for full coverage. Any gate-side assignment then gives a
  shared tuple admitted by that restricted residual.

* For widths above the applicable limit, try a circuit with unit
  tests. This attempt handles up to 131,072 variables, 524,288 clauses,
  1,048,576 literals, 8,192 literals per clause and 64 units. It requires
  a width above 128, or above 4,096 where the binary link limit applies.
  Find signed aliases and conjunctions by checking their defining
  clauses. Orient them from visible and other inputs. Decline unless all
  remaining tests are units. Build a shared AND graph with signed edges
  and at most 262,144 nodes for these tests.

  A conjunction containing complementary implications can suggest
  functions for hidden inputs. For example, `(!x | !f) & (x | f)`
  suggests setting `x` to `!f`. Make all substitutions simultaneously
  using the original expressions. Treat any hidden inputs they read
  as fresh parameters, even for cyclic guesses. Enumerate at most five
  parameters and refute joint failure of all choices by SAT. If joint
  failure requires two wide conjunctions to fail, learn easy units on
  the larger one. Then consider a false input of the smaller one at a
  time. Each case must be UNSAT. This suffices since a failed
  conjunction has at least one false input.

Failure of these sufficient conditions carries no information about the
count. The caller resumes its existing search on the untouched input.

## Compiled projected witnesses

If the earlier unweighted projected counters decline, the CLI can call
`count_witness` with its own `--witnesswork` budget (zero disables the
call). The compiler accepts at most 32 visible inputs. It uses the
existing projection-preserving simplification and dense renumbering.
Up to 32 million work units are available for this phase and orientation.

View a clause as ready for hidden variable v when every other variable in
the clause already has a value or a function of the visible inputs. A
conjunction with all reverse implications or a small complete function
table among these clauses proves v uniquely. Extra clauses still have to
be tested. The compiler also accepts one-sided steps. For example, when
all positive occurrences are ready, choose v true exactly when a positive
clause needs it. Whenever a satisfying extension chooses true and the
compiler chooses false, changing v to false still satisfies every positive
clause and can only help its negative occurrences. Reversing the signs
gives the other case. Thus any feasible projection has a witness agreeing
with each successive choice. Each defining clause is satisfied by
construction. Testing all remaining clauses suffices, even if a projection
had many witnesses.

If the process stalls, the route declines. Otherwise one circuit over
the visible bits decides feasibility. Only gates reaching a remaining test
are live. Try a reduced diagram for a small live circuit and otherwise
use the same 8,192-assignment forward simulation and prefix specialization
as for ordinary gates. The budget accounts for compilation and processed
blocks. The ordinary forward counter retains its existing traversal cap.

### Wide projection by shrinking the hidden part

With 33–256 visible inputs the same entry point tries a bounded
simplification instead of truth-table simulation. It caps the initial
reductions at 32 million units. The overall allowance, including optional
splits, is bounded by both 320 million units and the configured budget.
Both routes leave the original formula unchanged.

Probe each hidden literal with a short implication search. Only a
propagation conflict proves a new unit. Then iterate two reductions on
hidden pivots. A clause blocked on a hidden literal has only tautological
resolvents on that literal. It can be deleted because a model violating
it can flip the pivot without falsifying any opposite use. A second
reduction eliminates a hidden variable by retaining every non-tautological
resolvent between the two signs. This exactly quantifies that variable.
The implementation caps the size and number of resolvents and refuses
any increase in the number of clauses.

For a sufficiently small remainder, conjoin all clauses in a BDD ordered
with visible variables first. Any non-false suffix admits some hidden
witness, so replace those suffixes by true.

For more than twelve remaining hidden variables, try a split only if
the busiest hidden pivot touches at least one sixteenth of the remaining
clauses. Both branches retain every assigned visible literal as a unit.
Keep all visible coordinates in the same order, even during renumbering.
Combine the branch projections by Boolean OR since different witnesses
may give the same visible assignment. Count the resulting diagram once.
If a probe, split or diagram exceeds its limits the ordinary solver can
still take over.
