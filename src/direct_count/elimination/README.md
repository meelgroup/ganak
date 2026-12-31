# Partial integer elimination

`elimination::count` counts all assignments to the declared variables of
an ordinary unweighted CNF. A caller must account for any outside multiplier
and exclude projection and literal weights. Input variables are one-based.

## Invariant

At every step the answer equals a scalar times the sum over live variables
of the product of active factors. Cells are nonnegative GMP integers.
Clauses on identical scopes form one Boolean table by crossing out every
forbidden assignment. Long clauses use fresh OR gates whose values are
uniquely determined by the original assignment.

A bucket contains every factor mentioning its chosen variable. For each
assignment to at most eight neighbors, multiply the incident cells once
with the variable false and once with it true, then add. Replace the entire
bucket by that table. The two products can both contribute. An empty bucket
contributes two. A scalar factor leaves the graph and multiplies the answer.
A forced bit can be fixed because all cells with the other bit are zero.
Equal slices drop an input from the table while keeping its variable live.

The usual order chooses the smallest eligible degree, updating only touched
variables. When all initial scopes fit within a span of 16 on a larger
input, consuming an eligible suffix preserves the narrow cuts in that
order. Identical local joins can share results when table IDs and all local
bit positions match exactly.

## Residual counting

Connected components include all scopes of generated tables. A component
key records its sorted factors with multiplicity, exact table IDs and
order-preserving local variable numbers. Hash collisions still require
key equality. All external scalars stay outside this cache.

On a narrow cut, dynamic programming stores the total mass for each
reachable assignment to already processed variables still used by a
future factor. A factor is charged at its last variable. Other components
branch on a frequent variable, favoring short scopes. The sum of both
conditioned counts is exact. Each child reruns propagation, elimination
and component discovery.

For signed products, the caller can request a branching order that
estimates local reductions. For each variable and each value, look up the
conditioned slices of its incident factors. Give credit for coordinates
that disappear or become forced. The product of the two scores favors
variables with a useful reduction on both branches. Overlapping effects
can be counted more than once in this estimate. It only chooses the
pivot, and both child counts are still evaluated exactly.

## Limits

The caller supplies a shared deterministic work budget. Charges include
input visits, graph and table operations, arithmetic sizes, cache work
and frontier states. Search depth is capped at 512, with at most two
million inherited factor records. The entry limits are 200,000 variables,
500,000 clauses and two million literals. The first two bounds also cover
the OR expansion. Frontier states have at most 16 bits and a 64 MiB
allocation estimate. The table and component caches each have a 128 MiB
estimate, and local joins have an 8 MiB estimate. These estimates apply
to the individual structures. Total process memory also includes graph
records, suspended search frames, allocator overhead and the caller.

Recycling table IDs clears all caches and slice links and preserves
the tables referenced by suspended frames. If a limit interrupts the
attempt, the function returns no count and leaves the input unchanged.

## Independent checks

`tests/elimination.cpp` uses exhaustive assignments on small signed and
shuffled instances, an analytic count on repeated weighted components,
a binomial sum for generated pair factors, and a legal-row dynamic
program for independent sets on rectangular strips. It also checks
long clauses, invalid literals and replay at the exact work boundary.

## Circuit supports

The CLI reserves one percent of the stand-alone allowance for narrow
integer tables. A decline leaves the remaining work available for
`circuit::count_forward_join`. Components use a bounded table attempt.
The existing circuit counter keeps its separate allowance.

The join recovers uniquely defined gates and retains the constraints that
are not gate proofs. It splits the required output into conjuncts. Each
conjunct depends on a support, the subset of inputs that can affect it.
Inputs used by the same conjuncts can share an index group. Small
conjuncts become packed truth tables on their own supports. The join
intersects the applicable tables as each group is assigned. If one
remaining predicate has wide support, evaluate it on batches of surviving
assignments. The packed route accepts at most 35 active inputs, so its
64-bit count accumulator cannot wrap.

For dense overlapping predicates, a bounded decision diagram provides
a second representation. A fixed sequence of bit flips estimates how
many conjuncts each variable changes. This estimate only orders the
variables. The answer comes from constructing the complete diagram and
counting both branches with the appropriate factors for skipped levels.
If a gate cannot be proved, it remains a constraint or the route declines.

## Complete elimination on conditioned formulas

For a simplified guard pattern, `count_dense` can avoid branching by
planning every bucket before building any factor. Its order prefers the
fewest missing edges among neighbors, then the smaller degree, then the
variable index. Fill scores are recomputed only for affected neighbors.
It accepts up to 2,048 variables and 20,000 clauses, with at most 19
surviving neighbors per step. The plan allows four million output cells
in total. Live table storage has a separate 240 MiB estimate.

For each bucket, bit zero is the variable to eliminate. A projection
maps every assignment of the union scope to its entry in each incident
factor. Multiplying the entries and summing adjacent pairs gives the
new factor. Counts and products use arbitrary precision. The tests
compare signed random formulas to exhaustive enumeration and check a
dense family with non-Boolean factors against a binomial sum.
