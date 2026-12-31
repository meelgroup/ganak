# Counting by clause coverage

A single clause can connect otherwise independent parts of a formula. Instead
of carrying every variable across that boundary, keep track of which crossing
clauses each part satisfies. If two assignments have the same effect on those
clauses, the rest of the formula cannot distinguish them. We can count them
together, retaining their multiplicity.

For ordinary unweighted, unprojected CNFs, the CLI tries coverage after
the other whole-input methods decline. The [component dispatcher](../composition/README.md)
can retry it on independent blocks using the remaining coverage budget.
Both uses precede preprocessing. The existing selector search can
handle paired encodings with many private bits that exceed the enumeration
limit here. This counter also accepts unequal blocks, arbitrary private CNFs
and crossing clauses without explicit selectors.

## A small example

Imagine two blocks with private variables x and y. The blocks must jointly
satisfy two clauses, (x OR y) and (NOT x OR NOT y). Call these rows A and B.

| Private assignment | Rows satisfied by this block |
| --- | --- |
| x = 0 | B |
| x = 1 | A |
| y = 0 | B |
| y = 1 | A |

A pair of assignments works if the union of its rows is {A, B}. There are
two such pairs. We can also start with four pairs, subtract the one that
misses A, subtract the one that misses B, and add back the zero that miss
both. This is the inclusion-exclusion calculation below. The example
illustrates the arithmetic. In practice the earlier grouped sweep handles
such small inputs.

## Two meanings of a row

**Fixed fragments.** Remove a proposed set of connecting clauses and find
connected components of the remaining variables. Revisit *every* original
clause. Keep it as a local constraint if it lies in one component. Otherwise,
each component gets the disjunction of its literals from that clause. A local
assignment determines exactly which fragments are true.

**Optional selectors.** A bridge clause can instead contain selector literals.
Each selector appears once in a bridge, and only with the opposite polarity
in private clauses. For example, (NOT s OR x) and (NOT s OR y) allow s to be
true precisely when x and y are both true. Setting s false is always legal.
The recognizer checks every occurrence and allows at most one selector per
block and row, with at most one selector in each private clause.

This distinction matters. If three blocks can activate selectors for a row,
there are seven nonempty choices of those three Boolean variables. If three
fixed fragments already satisfy the row, there is just one way to combine
those private assignments.

## Conditional requests

`obligations.hpp` identifies repeated disjunctions of suppliers in
crossing clauses. It checks the signs and local conditions and tracks
one pending requirement per shared disjunction. Once the last incident
block is processed the bit can be reused. Thus a long sequence can have
many more requests than are simultaneously live. The implementation
admits blocks of up to 64 variables and at most 64 simultaneous requests.
The work allowance and a separate state bound limit the size of the
histogram. When this attempt declines, the other coverage routes can
use the remaining work. All routes count ordinary unweighted models.

Conditional requests complement the other two row types. A selector
has multiple choices even after fixing all private bits. An ordinary
separator can consist entirely of binary clauses, leaving no repeated
conditional support. The tests exercise each distinction.

## Combining histograms

Let Hᵢ(S) count private assignments in block i with support S. For fixed
fragments, S is the set of satisfied rows. For selectors it is the set of
rows whose selector may be true. Given a set T of rows allowed to be true,
the number of local assignments including selector choices is

- **Fixed fragments** — Fᵢ(T) = Σ over S ⊆ T of Hᵢ(S).
- **Optional selectors** — Fᵢ(T) = Σ over all S of Hᵢ(S) × 2^|S ∩ T|.

For the full set R of rows, compute

    count = Σ over T ⊆ R of (-1)^(|R| - |T|) × ∏ᵢ Fᵢ(T).

A complete assignment covering precisely U occurs once for each T containing
U. Its signed contributions cancel unless U = R. Blocks independent of the
rows contribute a separate factor, including two choices per unused variable.

### Avoiding a full table

- **Small cuts.** For up to 16 ordinary crossing clauses, a subset transform
  computes the cumulative counts. Only one local table and the vector of
  products are needed at once.
- **Joint moments.** Partition rows into left, right and separator rows so
  that no local support meets both sides. Fix the separator. Each block's
  contribution splits into a sum L + R. For k labelled blocks with the same
  histogram, expand (L + R)^k with the binomial theorem. Sum powers on either
  side separately and combine complementary exponents. Different histograms
  get their own exponents. Rows with identical incidence can be grouped by
  how many are allowed, with binomial weights restoring the labelled choices.
- **Pivot search.** For two to seven identical histograms, pick a row with
  a small neighbourhood. Divide supports according to whether they cover
  that row. Only the second group can cover rows outside the neighbourhood.
  Enumerate multisets, cache the local sum by the projected supports, and
  restore the number of labelled orders. A row with d available selectors
  contributes 2^d − 1. Fixed-width sums require proven bounds. GMP combines
  the resulting subtotals.

### Wide private blocks

Direct enumeration evaluates 64 assignments per machine word, up to 24
private variables per block. A wider guarded block can still be tractable.
Group its variables into disjoint scopes of up to six bits, keeping each
guard clause inside one scope. Enumerate the legal assignments of each
scope. A remaining private clause forbids a Cartesian product of values.

Intersect the local restrictions imposed by sets of guards. Many sets can
lead to the same intersection. Count the assignments in each distinct
intersection outside the forbidden products, then subtract the counts of
strict supersets of its implied rows. This recovers exact support masses.
The wide-block search enumerates covers in decreasing support size, pruning
when the remaining blocks cannot cover all missing rows.

## Applicability and limits

One signed occurrence scan records binary components, preferred polarity,
and clause widths. Selector candidates require one occurrence of the
bridge polarity and at least two occurrences of the opposite polarity.
A second proposal relaxes that threshold to one. Equal cuts are tried
only once within each interpretation. The shared partition builder
checks all local clauses again and retains the row type in its histogram
system. A pair-frequency cut can reveal a separator even in an all-binary
formula. One retry inlines nested single-use ORs with unique extensions. The order
of clauses, choice of auxiliaries and induced cut widths can still affect
whether the method finishes. Every proposed cut is checked against the CNF.

The entry limits are 8,192 variables, 150,000 clauses, two million literals
and width 128. Individual algorithms have tighter limits. The default
`--coveragework 36000000000` is a deterministic work allowance shared by
all attempts. It charges for local enumeration, estimated moment work,
intersections and search visits. It has no fixed conversion to seconds.
Use `--coveragework 0` to disable this counter, or `--groupedsweep 0` to
disable the grouped paths together. Unsupported inputs, exhausted budgets
and builds without 128-bit integer support fall back to ordinary counting.

## Reading and testing the implementation

Start with [count.cpp](count.cpp) for dispatch, [blocks.hpp](blocks.hpp)
for cut verification and [obligations.hpp](obligations.hpp) for conditional
requests. [domains.hpp](domains.hpp) shares one histogram assembly path
between direct enumeration and wide-domain intersections. The two
additional summation methods live in [moments.hpp](moments.hpp) and
[pivot.hpp](pivot.hpp).

With testing enabled, run
`ctest -R 'coverage_counts|obligations|CNF' --output-on-failure`.
The kernel tests use an independent OR convolution, exhaustive Boolean
enumeration, signed permutations, and direct comparisons between domain
intersections and truth tables. The CLI fixture checks a cut wider than
the grouped scope limit and the fallback under a one-unit budget.

### Branching on uncovered rows

When a pivot projection table cannot be constructed, the incidence search
can still use up to six identical blocks, 64 rows and 1,024 support types.
Each branch fixes the earliest support present on a missing row, including its
entire multiplicity. Later branches exclude that support. This partitions
the multisets without constructing a table indexed by projected supports.
A 16-word bitset holds the available types at each recursion level.

Once the rows are covered, any multiset drawn from the remaining types is
legal. Score these completions in nondecreasing order with a four-candidate
inner loop. Five bit masks track the current row depths. Append a support
using population counts of its intersections with those masks. Accumulate
by the exponents of 3, 7, 15 and 31, folding the sixth level into the first
two since 63 = 3² × 7. A capacity dynamic program bounds the 64-bit products.
The sum of private masses raised to the number of copies bounds each
96-bit coefficient. GMP restores the selector factors and independent mass.

All attempts share the coverage allowance. Charges include support and
table scans, search nodes, candidate bitset words, final constrained
matches, copies of available types and groups of up to four unconstrained
last supports. Unsupported dimensions or arithmetic bounds cause decline.

## Projected selector blocks

For an unweighted projected count, the CLI can try
[project_selectors.cpp](project_selectors.cpp) after the circuit counter
declines. It uses the same optional selector cut and guard checks as the
ordinary method. A block's visible valuation consists of the shown private
bits and the set of its shown active selectors. For each such valuation,
collect the maximal sets of rows attainable by completing its hidden bits.
Every enabled hidden selector may be made true since its only other
occurrences are implication guards. A superset dominates any subset, but
two different witnesses for one valuation cannot be combined.

Group equal families by their number of visible valuations. To compose two
disjoint groups, take all pairwise unions and remove dominated results.
The final join splits blocks between two halves to balance the products of
local projection sizes. Test left families against batches of 64 right
families. For each left member, intersect bitsets for all its missing rows
at a single right member index. Then OR across member indices and left
members. Each compatible pair of families contributes the product of its
multiplicities just once, however many witnesses work.

This route accepts at most 60 rows, 12 blocks and 18 private bits per
block. A checked 64-bit bound on the product of local projection sizes is
required. It has separate state limits and uses the existing
`--coveragework` option. Test with `scripts/fuzz_projected_selectors.py`.
For positive requirements over binary exclusions see
[EXCLUSIONS.md](EXCLUSIONS.md).
