# Finite-domain counting

Many counting benchmarks are not really Boolean problems. They describe
variables with a few possible values (colors, positions, symbols) and
constraints between pairs of them, and the CNF encodes each value with a
group of Boolean variables. Graph coloring is the standard example: one
variable per vertex, *k* colors, and "different colors" on every edge.
Counting such an input clause by clause can be far slower than counting
the value assignments directly.

This counter recovers the finite-domain problem from the CNF and counts it
directly. Each domain is a group of Boolean variables whose possible
assignments become labels. Every clause becomes a set of forbidden label
combinations. The resulting problem is counted with propagation, component
decomposition, memoization and symmetry reduction, and the result is the
exact model count of the original CNF. If recognition or counting does not
finish, nothing is reported and Ganak counts the CNF as usual.

The recognizer (`lift.cpp`) finds the domains in an arbitrary CNF; it has
no special case for colorings. Graph colorings in one-hot or bit-plane
encoding, list colorings, colorings with precolored vertices and other
constraint problems over small domains all go through the same path.

## When it runs

Before Arjun preprocessing, Ganak tries this method on an eligible whole
input after placement, grouped sweep and label relations. It can also
use the method on [independent blocks](../composition/README.md) before
the main search. Both uses share the `--finitework` allowance (default
10^11 work units). Setting it to zero disables both.

**The budget is deterministic.** It never reads the clock. Every step of
recognition and search charges units roughly in proportion to its running
time, so the same input and options give the same outcome, counted or
declined, on any machine and under any load. On one core of the
development machine a unit took 7–16 ns, typically 9 ns, so the default
allows about 15 minutes. In the small-domain search a node charges ten
units per label plus one per active domain, which matches the measured
cost of a node within 25%.

When the recognized problem still contains single Boolean variables or
constraints over three or more domains, it is a weak match. The
recognizer then caps the remaining work at 2.5·10^7 units (about 250 ms),
or at 2·10^6 units (about 20 ms) if the match is mostly Boolean, so that
it does not spend the full budget on what is mostly a Boolean formula.

**Cost and gain on Track 1.** On the 700 MC2023–2026 Track 1 inputs,
recognition fails quickly on most of the ones it cannot count: 570
declined within 0.13 s, half of them within 0.005 s. 36 inputs needed more
than 3·10^9 units (about 30 s) without a weak match. With the default
budget it counted 20 of them, 17 in more than 100 s and the slowest in
818 s. The other 16 spent the whole budget, 12–27 minutes. Develop does
not solve any of those 16 within the time we have data for: 2 h on
Trillium for MC2023 and MC2024, and 60 s locally for MC2025 and MC2026.
So the long default costs nothing on this set. On a short benchmark,
lower `--finitework` accordingly.

**Modes.** The general lifter supports unweighted, unprojected counting in the
default integer mode (`--mode 0`) only. It does not run on weighted inputs,
on projected inputs whose projection set excludes some variables, on
other `--mode` fields, on inputs with quantifier blocks, or with
`--compile`. It also does not run on components inside the
search. Extending it to weights would require per-label weights in the
tables, and projection would require marking which domains are projected.
The separate whole-formula path below handles a narrower encoding in both modes.

**Size limits.** The fixed-word recognizer handles up to 255 domains and 64 labels per
domain. It also requires at most 32768 variables, 10^6 clauses and
3·10^6 literals, with clauses of at most 128 literals. Larger inputs can
still reach other counters and the general search.

## How generic it is

Nothing in the recognizer depends on benchmark names or on a fixed problem
family. It applies whenever the whole CNF can be partitioned into groups of
variables with few feasible assignments, and every clause is expressible as
forbidden combinations of those labels. That covers graph and list
coloring, binary CSPs with small domains, and permutation-like problems
with all-different constraints. With about 5 s of work it counted 18 of
the 700 MC2023–2026 Track 1 inputs, from all four years, and with the
default budget 88, some of which the grouped sweep or the placement
counter counts first. Develop did not solve 13 of the 18 within 60 s. When the recognizer declines, the usual reason is
that a domain or relation is too large for the tables, or that part of
the formula does not decompose into domains.

## Sensitivity to the encoding

Recognition depends on how the domains are expressed in clauses, not on
variable names or clause order. Its starting points are clause supports
(for example an at-least-one clause over a group) and the implications
between their literals. Measured on 17 Track 1 inputs that the counter
solves:

| Change to the CNF | Still counted directly | Count |
|---|---|---|
| Rename variables, flip polarities, reorder clauses and literals | 17 of 17 | unchanged |
| Replace the first two literals of every clause of width ≥ 3 by a defined OR auxiliary (Tseitin split) | 3 of 17 | unchanged |
| Both changes together | 3 of 17 | unchanged |

Splitting the at-least-one clauses with auxiliaries usually hides the
domains. Those inputs fall back to normal search, and 11 of the 14 then
time out at 90 s. Every count that finished was correct. Other encoding changes can also make the counter decline. These
include different cardinality encodings (sequential counters, binary or
log encodings of a value) and constraints that link many domains at once.
A decline costs at most the budget and never changes the count.

## How detection works

Detection turns the CNF into a *problem*: a list of domains, each with up
to 64 labels, plus tables of forbidden label pairs. Every Boolean variable
ends up in exactly one domain, and a label stands for one assignment of
its domain's variables. Take a one-hot 3-coloring, where vertex *v* has
variables `x_v1 x_v2 x_v3`, the clauses `x_v1 ∨ x_v2 ∨ x_v3` and
`¬x_vi ∨ ¬x_vj`, and `¬x_ui ∨ ¬x_vi` for every edge *uv*. Each vertex should
become a domain with the three labels 100, 010 and 001.
`lift.cpp` finds the domains in phases:

1. **Propose scopes.** A clause wider than two whose literals take part in
   binary implications is a candidate scope, like `x_v1 ∨ x_v2 ∨ x_v3`
   above. So is a path of binary implications. A chain `a → b → c → …`
   is how order or "at least *i*" variables are often encoded.
   Candidates backed by implications on every literal are tried first,
   then larger scopes before smaller ones.
2. **Probe each scope.** The recognizer enumerates the assignments of the
   scope's variables, applying unit propagation over the binary clauses
   and the short clauses after every choice. An assignment survives if it
   satisfies the scope clause and propagation finds no conflict. The
   survivors are the labels. In the example only 100, 010 and 001
   survive, because `¬x_vi ∨ ¬x_vj` rules out the rest. A scope is
   accepted if at most 64 labels survive and, for scopes of up to six
   variables, propagation pruned at least half of the assignments.
   Otherwise plain bits would be just as good.
3. **Attach determined variables.** A variable outside the scope whose
   value propagation fixes in every label, for example an auxiliary
   defined from the scope, joins that domain.
4. **Group the rest.** Variables that occur in exactly the same set of
   wider clauses are grouped into *words* of up to six bits, with all bit
   patterns as labels. A binary or log encoding of a value usually looks
   like this. Variables that occur in no clause are free and contribute
   a factor of two each. Anything left is a one-bit domain.
5. **Project every clause.** For each original clause, the recognizer
   computes per domain the labels that make the clause's literals on that
   domain false. A clause is violated exactly when every touched domain
   takes such a label. On one domain this removes labels. On two domains
   it adds forbidden pairs to a table. A clause over three or more domains
   is rewritten with helper domains, each fully determined by the
   original labels. One kind encodes the joint label of a small pair of
   domains. The other records which literal is the first true one. So
   the helpers do not change the count.
6. **Cap weak matches.** If any one-bit domains or helper domains for
   clauses over three or more domains remain, the match is weak. The
   remaining budget is then cut to 2.5·10^7 units (about 250 ms). It is
   cut to 2·10^6 units (about 20 ms) if fewer than half of the variables
   are in probed scopes, or if one-bit domains outnumber probed scopes
   four to one.

Steps 1–4 only decide the grouping. Correctness comes from step 5, which
uses every clause of the input. A poor grouping makes the problem larger
or slower but never changes the count. If it fails, the recognizer
declines.

## How counting works

The count of the problem is the number of label choices, one per domain,
that avoid every forbidden pair. By construction it equals the model
count of the CNF, times two for each free variable. `count.cpp` chooses
one of three searches:

- **Small domains** (`small_domains.cpp`) is used when every domain has at
  most eight labels and there are at least as many constraints as
  domains. This is the common case, colorings included. The state is one
  bit set per label: the domains that still allow that label. Choosing a
  label for a domain removes it from the neighbours it conflicts with,
  using whole-word operations. A domain left with one label is assigned
  immediately, and one left with none ends the branch. Below 36 open
  domains, the search splits into independent components and multiplies
  their counts. States are memoized. When the tables are unchanged by any
  renaming of the labels, as in a coloring, the memo key is sorted, so
  states that differ only by a renaming share one entry. Two labels with
  the same effect on the remaining problem are branched on once and
  counted twice.
- **Dense search** is used for up to 64 domains with many constraints and
  larger domains. It works like the small-domain search but stores
  forbidden labels per domain.
- **Sparse search** covers the rest. It propagates supports, splits into
  connected components, counts tree-shaped components exactly by passing
  per-label subtotals from the leaves to the root, and branches on the
  most constrained domain elsewhere.

Before the search, interchangeable domains are found and ordered.
Interchangeable means the same neighbours, the same tables up to a
relabeling, and all different from each other. For example, these can
be the members of a clique in a coloring. If *m* domains are
interchangeable, exactly one of every *m!* solutions lists them in
increasing label order. The search counts only those solutions and
multiplies by *m!*. Counts stay in machine words and switch to GMP
before they would overflow. A budget overrun or an unsupported case
discards the whole attempt, so a partial count is never reported.

**Fixed values.** A unit clause simply removes labels from a domain, so a
problem with some variables fixed in advance, such as a coloring with a
precolored triangle, is an ordinary finite-domain problem for the general
recognizer. The MC2024 Track 1 inputs 043–050 are 4-colorings with a
precolored triangle. The recognizer counts all eight within the default
budget: 044 and 047 in under 40 s, the others in 165–722 s on one core.
Develop's earlier precolored decoder needed 166–522 s for those other
than 049 and did not finish 049 in 600 s. Develop's normal search times
out on 043, 045 and 048–050 at 2 h.

## Implementation and tests

`lift.cpp` handles recognition, clause translation and orbit verification.
`small_domains.cpp` handles domains of up to eight labels. It stores, for
each label, the bit set of domains that still allow it. It checks that
every forbidden pair is recorded in both directions, propagates forced
labels, splits independent components, and memoizes counts keyed on the
surviving label sets. When all labels are interchangeable, as in a
coloring, the key is sorted so that states differing only by a renaming
of the labels share one entry. `count.cpp` provides
the entry point, dense row propagation for larger domains, and
sum-product messages and branching on sparse components. Subtotals promote
to GMP before overflow. An exhausted budget or a search refusal discards
the entire attempt. `Budget` (`../circuit/formula.hpp`) adds up the work each step
charges and never reads the clock.

Run `ctest -R 'finite_domain_counts|CNF'` from the build directory. The kernel
suite compares the result with Boolean enumeration and, for one-hot
colorings, with labelled graph enumeration, and checks the overflow handling of subtotals. The command-line
fixtures exercise fallback, free variables, colorings, precolored triangles and the
disabled recognizer. After changing this directory, run
`scripts/fuzz_finite.py --num 500`.

### Alternative clause encodings

On a decline the counter can try a second view with single-use signed
OR definitions inlined, including nested definitions. Only proved
unique extensions are removed. A second lift uses the remaining work
after the first attempt and the rewrite. The optional work report lets
the [component dispatcher](../composition/README.md) debit failed calls
as well as successful ones.

### Dynamic tables for larger alphabets

The unweighted, unprojected path also supports domains beyond one word.
It tries dynamic tables before the old lift on clauses wider than 64
literals and otherwise after a decline. Clauses above 128 literals only
use this extension. The variable, clause and total literal limits still
apply. Each attempt spends at most 10^8 units of the shared finite budget,
one thousandth of its default. This also pays for unsuccessful attempts.

The input must have a disjoint cover by at-least-one clauses with complete
pairwise exclusions, or signed implications forming chains, or words with
identical clause incidence. For chains, try links whose opposite literals
co-occur in multiple wider clauses to separate internal transitions from
binary endpoint exclusions, then any such link, then all binaries. Each
chain of m variables has m+1 monotone assignments. A word keeps every
code except those explicitly forbidden by full-word clauses. Free bits
are independent two-label domains in the word decoder.

Every original clause is tested against its labels. A clause mentioning
more than two domains declines. The planner repeatedly removes a domain
with at most two neighbors and joins its neighbors. It requires a complete
order and a conservative 128 MiB allowance for GMP cells. Each elimination
sums the product of all incident factors over the removed label, multiplying
that message into a scalar, a unary vector or a pair matrix. The number of
product terms is the sum over pivots of the product of their domain size
and the sizes of their remaining neighbors. This method has no fixed
alphabet cutoff, but the available work and space limit the products.

The finite_domain_counts test generates signed, permuted one-hot, order
and log encodings, checking small mutated instances by Boolean enumeration
and large triangles against q(q-1)(q-2).

## Projected and weighted colorings

Before preprocessing, `color_projection.cpp` uses `--finitework` to try
bit-encoded graphs with three to seven colors and two or three bits per
vertex. This route serves projected integer counts and rational counts.
It shares the eligibility restrictions of the corresponding root counters.
Inputs can have up to 8,192 Boolean variables and 50,000 clauses. Each
connected component can contain up to 256 vertices (128 for six or seven
colors). Above 24 vertices each degree must be at least the number of colors. Lower degrees can yield many
easy-to-factor assignments for ordinary search.

The route checks all connected components before starting a search.
Their visible coordinates are disjoint, so it multiplies their counts and
masses, using the sum of literal prices for each free visible variable.
A hidden free variable contributes one. All searches share one work
allowance. Independent components need no common labeling of colors.

Equal clause incidence proposes groups. The decoder tests all clauses,
transports the local codebooks across a spanning tree, and checks the
entire table on every edge. Only exact inequality edges and fully fixed
or unrestricted vertices pass. Column masks propagate singletons and
the search prefers two-choice vertices sharing many available colors
with other constrained vertices. An odd `--seed` changes the scoring
and reverses its tie-break for checking with another traversal.

The search introduces unfixed colors in first-use order. The branching
scores and propagation order are invariant under permutations of their
names. At a leaf, restore the names before reading out visible bits or
weights. With projection, keep the exact set of extendible bit tuples
(up to 256 bits each and 12 million distinct tuples). Once visible bits
are determined, any one extension proves that image possible, including
all its renamings. With all variables shown, count the multiplicities of
tuples of up to 16 non-unit price bits. Permutations differing only on
unused colors give the same coloring, so order their unused images.
With at most 24 vertices left (22 for six or seven colors), peel leaves
without prices. If every vertex peels, multiply the prefix multiplicity
by the number of extensions computed by sum-product on the forest.
Permutations need only distinguish names used in the prefix because the
forest count already includes every extension. Otherwise the peeled
vertices are excluded from branching but remain in the state. Each
forest count fits in a word (at most 5^24 or 7^22), and checked addition declines
before a total could overflow.

In both cases the final sum uses integer products after clearing price
denominators. Report feasibility separately from mass.

Run `scripts/fuzz_color_projection.py --ganak build/ganak` for direct
Boolean enumeration with arbitrary codebooks, renaming, sign changes,
clause mutations, signed rational prices and forced fallback.

## Weighted regular ternary clauses

The separate `flat_ternary.cpp` counter recognizes connected 3-CNFs with
positive rational prices and full visibility. Each triple of variables
may appear only once. The occurrence counts must lie in 5–12 and differ
by at most one. Limits are 96 variables and 320 clauses. Above 32
variables the counter leaves inputs having a greedy minimum-degree order
of width at most half the variable count to ordinary counting.

DPLL first propagates units. Forced and newly free variables are priced
when they leave the active set. On residual formulas below 64 variables,
a bit-set minimum-degree elimination tries to form bags of at most six
variables. When a wider core remains, branch on a core variable. The
heuristic counts occurrences of both signs, emphasizing binary clauses
and the opposite occurrences of neighboring literals. Odd seeds change
the binary weight and reverse ties.

When all variables peel, each clause restricts a 64-bit truth mask in
the bag of its first eliminated variable. Multiplying incoming messages
and summing out that variable gives a table of at most 32 entries. The
scope fits in the bag of the earliest remaining neighbor by construction
of the fill edges. Multiply scalar results across components. Clear
denominators up front and use GMP throughout. Positivity makes the
result nonzero exactly when a witness exists. The `--finitework` limit
charges clause scans, variable scans and local assignments. A failed
recognition or exhausted allowance leaves the ordinary pipeline intact.

Run `scripts/fuzz_flat_ternary.py --ganak build/ganak` for direct Boolean
enumeration with randomized signs and prices, permutations, malformed
inputs and low budgets.

## Restrictive binary tables

Before the ordinary dense search, `TightSearch` in `tight_search.hpp` checks
whether every domain has at least nine labels within a 32-bit mask,
whether the graph is connected, and whether each vertex has at least
three neighbors and at least one eighth of the graph (rounded down).
It multiplies all domain sizes by the fractions of pairs allowed on
each edge. A product at most 2^20 suggests a small number of solutions
under independent restrictions. This heuristic only chooses a search
order. It never removes an assignment or determines the answer.

The search processes singletons first, then domains of size two. It
removes neighbor values forbidden by every label in the current domain.
Branching maximizes the cube of a weighted degree plus one, divided by
the current domain size. Each active neighbor contributes one, with
additional votes for tables forbidding more than 3/8 and more than 1/2
of their pairs. A neighbor that already had at most six labels at
the parent gets one extra vote, and another if the table forbids more
than 3/8 of its pairs. These neighbors are more likely to become forced
or fail. Recording a mask during the parent’s scoring pass avoids a second
scan. Only active neighbors vote. Counts
use the usual promoted subtotals. Each recursive call charges a unit
and each group of three 32-bit mask visits another unit. The shared
finite-domain budget still applies.

Use `scripts/fuzz_tight_domains.py --ganak build/ganak` for direct
enumeration of one-hot choices, relabeling, sign flips and fallback.

On x86-64 with GCC or Clang, a runtime AVX2 check selects a filter
that processes eight neighbour domains at a time. Both paths use the
same pending sets and charge visits to active neighbours, regardless
of vector width. Only the filter uses an AVX2 target attribute. Set
`-DGANAK_ENABLE_AVX2=OFF` at configure time to compile it out.
CTest `tight_avx2` compares results, decisions, conflicts and charged work
with scalar search, including interrupted searches.
