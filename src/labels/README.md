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
