# Counting interchangeable labels

This route accepts whole ordinary, unweighted, unprojected CNFs. Call
`labels::count` with signed DIMACS integers or use `labels::count_raw` in
`decode.hpp` directly on a range of clauses over literals with zero-based
`var()` and Boolean `sign()`. Both entry points use a shared
`circuit::Budget`. A declined attempt returns an empty optional. Exhausting
the shared budget propagates `circuit::OutOfBudget`. No attempt modifies
the input.

## Certification

In a set-valued labeling, each row chooses a subset of q named labels that
intersects its eligibility list. Additional labels outside the list are
legal. A complete within-row exclusion clique forces a single choice. Two
neighboring rows must choose disjoint subsets.

The decoder infers signs by linking literal polarities within clauses. It
tries rectangular layouts and matching connected copies of a common
conflict graph. Each successful layout must give a bijection of variables
to cells, one positive list per row and exactly the required exclusions.
A packed bit per possible exclusion prevents a duplicate clause from
covering up a missing edge. Recognition allows up to 262,144 variables,
64 million clauses and 1,024 rows or labels in either dimension.

The separate two-bit decoder groups variables by identical clause
incidence. Each accepted edge forbids exactly four assignments on two
pairs of bits. The four forbidden tuples must identify corresponding bits
up to signed swaps. Global consistency of these identifications proves
that the edge forbids equal colors. Each assignment to a bit pair gives
one of four colors. The counter propagates forced colors in bitsets,
introduces colors in first-use order and restores the falling-factorial
multiplicity. Disconnected components choose names independently. This
path supports up to 192 vertices, and declines ambiguous groupings.

## Ordered labels

Two transverse exactly-one partitions can define a permutation. A strict
comparison between two rows forbids a triangle of label pairs. Its distinct
degrees determine an ordering of the labels. Check every pair against that
order, including every exclusion in both partitions. Once verified, each
permutation is a linear extension. Remove one minimal element at a time
and memoize by the set of remaining elements. The search accepts at most
63 elements and stores at most 500,000 ideals.

## Counting a verified grid

* For two transverse partitions into q-cliques, all rows must be
  singletons. The orbit join groups regular bipartite factors up to
  isomorphism, retaining the relative permutation of their additional
  column restrictions. It supports orders through nine on compilers
  with 128-bit integer arithmetic.
* A q-clique supplies one distinct slot for every named label. If the
  eligibility lists form a chain, singleton rules impose deadlines on slot
  permutations. The counter releases slots in reverse order and groups
  those with the same remaining restrictions.
* Otherwise the histogram counter records the future rows where each
  label remains available and where it can satisfy an eligibility
  requirement. Selecting t of m labels with identical signatures
  represents exactly binomial(m,t) named choices. After removing the
  current row, selected labels lose availability at its neighbors.
  Merging identical signatures and projecting onto separate connected
  components preserves the number of completions. No final permutation
  multiplier is needed.

These are sufficient recognition tests. Ambiguous signs or partial
layouts may decline. Large asymmetric problems may exhaust the work,
transition or storage allowances. The histogram cache has a 192 MiB
estimated storage ceiling and a 500,000-state guard. Every local decline
discards its incomplete answer.

## Signed copies

After a normal signed-row attempt declines, check for complementary
binary pairs. The clauses `(a OR b)` and `(!a OR !b)` together prove that
`a` equals `!b`. Merge these equalities transitively. Every original model
maps bijectively to a model over the representatives, including a free
bit for a class left with no occurrences. Substitute all occurrences
and normalize the rows. Then verify the whole layout again. Keeping
unit eligibility clauses preserves the information needed for deadlines.
The retry uses the original label work allowance. The large streaming
path avoids the extra materialization and skips this retry.

## Signed comparisons

Another useful symmetry occurs when every four-literal clause has its
complement. The two clauses say that the four literal values are not all
equal. For example, they can forbid the two checkerboards of a binary
matrix, or opposite choices on pairs with the same coordinate sum. The
counter uses only the signed occurrences. It needs no ordering of the
variables, matrix dimensions or fixed coordinate system.

For a signed pair (a,b), give it score [a] + [b] - 1. Complementing the
pair negates the score. The four-literal constraint says that (a,b) and
(!c,!d) cannot have opposite nonzero scores. Make a comparison edge for
each of the three pairings, together with the reversed edge. Each edge
on its own is equivalent to that constraint. Remove duplicate clauses
before computing degrees. Retain a connected component only if it is a
clique, then verify every input constraint still has a retained edge.
Now all nonzero scores in each class agree in sign. A path alone would
be insufficient because a zero score can separate opposite signs.

For a class of disjoint pairs, exchanging a with !b and b with !a in
every pair reverses its direction. Verify that this signed permutation
preserves the complete classes and every binary or unit constraint.
When a class has zero total score all its pairs tie, and the reflection
fixes the assignment. Otherwise the two signs are in bijection.

1. Choose nonnegative directions in sequence. Each new reflection fixes
   the preceding directions. Count a strict direction twice and a tie once.
2. Further reflections may permute the chosen directions. Look for a
   chain whose score changes are those of adjacent exchanges in an
   ordered list. A swap negates its own difference, adds that difference
   to each adjacent one and fixes the rest. The counter checks these
   identities on signed coefficients. Sorting the list preserves the
   previous multiplicity. For each distinct ordering the exchanges give
   a bijection to the sorted assignments. The remaining multiplier is
   the number of permutations divided by the factorial of each tie length.
3. Enforce each chosen nonnegative class by adding its pairs as binary
   disjunctions. Propagate their implications and reject a partial
   assignment as soon as it gives a class both strict signs. Restore
   multiplicities at complete assignments and free variables at the end.

This runs first on the whole ordinary unweighted input, reading its
clauses in place, so a complete system may exceed the row-copy limit
of the other direct counters. Its own allowance, `--comparisonwork`,
defaults to 600 billion units. Only a verified certificate reaches the
search. For example, the 2,388,480 clauses over the nine-dimensional
cube need 317 billion units, about 13 minutes. It runs again after the
other label methods within `--labelwork`, on components and after a
proved signed-alias substitution. It accepts up to 512 variables and four
million clauses, including up to four unit or binary clauses per declared
variable in aggregate. It tries at most 160 candidate
reflections and up to 15 adjacent swaps. Without a verified reflection
it proceeds only for up to 20 variables with a class of three or more
pairs. This leaves uncompressed bit encodings to finite-domain tables.
A failed certificate or exhausted label budget discards the attempt.
