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

There are two entry points. Both use the same search:

- The **coloring decoder** (`src/color_count.hpp`, enabled by
  `--colorcnt 1`, the default) recognizes graph colorings in one-hot or
  bit-plane encoding, optionally with a precolored triangle
  (`--colorprecolored 1`).
- The **general recognizer** (`lift.cpp`) finds domains in an arbitrary CNF.
  It handles list coloring and other constraint problems over small domains.
  It is skipped when the decoder has already recognized the input as a
  coloring.

## When it runs

It runs once, on the whole input, before Arjun preprocessing and before
the main search. `--finitems` (default 60000) is the wall-clock budget
in milliseconds; 0 turns both entry points off. The grouped sweep runs
before both entry points, and the placement counter runs between them.
When the recognized problem still contains single Boolean variables or
constraints over three or more domains, it is a weak match, and the
recognizer cuts its own budget to 20 ms or 250 ms so that it does not
spend the full budget on what is mostly a Boolean formula. Recognition fails quickly on most
other inputs. On the 700 MC2023–2026 Track 1 inputs, half of the rejections
took under 0.05 s and 90% under 0.25 s. Only a few dozen inputs spent the
whole budget.

**Modes.** It supports unweighted, unprojected model counting in the
default integer mode (`--mode 0`) only. It does not run on weighted inputs,
on projected inputs whose projection set excludes some variables, on
other `--mode` fields, on inputs with quantifier blocks, or with
`--compile`. It also does not run on components inside the
search. Extending it to weights would require per-label weights in the
tables, and projection would require marking which domains are projected.
Neither is implemented here.

**Size limits.** The recognizer handles up to 255 domains and 64 labels per
domain. It also requires at most 32768 variables, 10^6 clauses and
3·10^6 literals, with clauses of at most 128 literals. The coloring decoder
handles up to 8 colors and 256 vertices. Larger inputs go to the normal
search immediately.

## How generic it is

Nothing in the recognizer depends on benchmark names or on a fixed problem
family. It applies whenever the whole CNF can be partitioned into groups of
variables with few feasible assignments, and every clause is expressible as
forbidden combinations of those labels. That covers graph and list
coloring, binary CSPs with small domains, and permutation-like problems
with all-different constraints. With a 5 s budget it counted 18 of the 700
MC2023–2026 Track 1 inputs, from all four years. Develop did not solve 13
of them within 60 s. When the recognizer declines, the usual reason is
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

After renaming, the coloring decoder no longer recognized any of the 3
colorings in the set. The general recognizer counted all three instead.
Splitting the at-least-one clauses with auxiliaries usually hides the
domains. Those inputs fall back to normal search, and 11 of the 14 then
time out at 90 s. Every count that finished was correct. Other encoding changes can also make the counter decline. These
include different cardinality encodings (sequential counters, binary or
log encodings of a value) and constraints that link many domains at once.
A decline costs at most the budget and never changes the count.

## Why the reduction preserves the count

1. **Find disjoint scopes.** The compiler proposes scopes from clause
   supports and implication chains. It enumerates distinct assignments on
   each scope and uses implied literals to rule out impossible patterns. A
   variable outside a scope can share its labels only when propagation
   determines that variable for every label. Other variables keep all
   possible bit patterns.
2. **Preserve every clause.** Each domain label records the truth values of its
   Boolean variables. Project all original clauses into the resulting domains.
   Each clause forbids exactly the product of local values that falsify it.
   A clause involving several domains can introduce a helper for a pair of
   values or for the first true term. In either case a satisfying choice of
   original labels determines the helper uniquely.
3. **Restore multiplicities.** Unmentioned variables contribute a power of
   two. A verified interchangeable set of domains can be ordered when its
   members must take distinct labels. Every such orbit has a known factorial
   size. The search multiplies by it exactly once.

The decoder for existing graph colorings checks a more direct correspondence
between CNF assignments and proper labelled colorings. It feeds the same
search engines a graph with one domain per vertex and equal-label exclusions
on every edge. Fixing a verified clique to distinct colors leaves equally
many extensions for each injective assignment of its colors. For an input
with a precolored triangle the multiplier restores the count relative to
the already fixed triangle. `--colorcnt` and `--colorprecolored` control
the decoder.

## Implementation and tests

`lift.cpp` handles recognition, clause translation and orbit verification.
`small_domains.cpp` handles domains of up to eight labels. It stores, for
each label, the bit set of domains that still allow it. It checks that
every forbidden pair is recorded in both directions, propagates forced
labels, splits independent components, and memoizes counts keyed on the
surviving label sets. When all labels are interchangeable, as in a
coloring, the key is sorted so that states differing only by a renaming
of the labels share one entry. `count.cpp` provides
the root entry points, dense row propagation for larger domains, and
sum-product messages and branching on sparse components. Subtotals promote
to GMP before overflow. A deadline or search refusal discards the entire
attempt.

Run `ctest -R 'finite_domain_counts|CNF'` from the build directory. The kernel
suite compares the result with Boolean enumeration and direct labelled graph
enumeration, and checks the overflow handling of subtotals. The command-line
fixtures exercise fallback, free variables, precolored triangles and the
disabled general recognizer. After changing this directory, run
`scripts/fuzz_finite.py --num 500` and `scripts/fuzz_color.py --num 300`.
