# Finite-domain counting

The finite-domain counter groups Boolean assignments into labelled values,
then counts a binary constraint problem. It supports ordinary full model
counting. The general recognizer is opt-in with `--finite-ms 1000`, which
gives it one second of wall-clock time at the root. Existing coloring and
placement recognition run first. On an unsupported input or an exceeded
budget, Ganak continues with its usual search.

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
the already fixed triangle. The coloring flags still control the recognized
graph path. The node allowances are shared by the table searches.
For the 4- and 5-color graphs eligible for develop's second search, the
shared search uses the combined allowance from both former searches.

## Implementation and tests

`lift.cpp` handles recognition, clause translation and orbit verification.
`small_domains.cpp` stores small label sets as up to eight columns of bits.
It verifies the compiled relation, propagates forced labels and memoizes
counts using the complete surviving domains as the key. `count.cpp` provides
the root entry points, dense row propagation for larger domains, and
sum-product messages and branching on sparse components. Subtotals promote
to GMP before overflow. A deadline or search refusal discards the entire
attempt.

Run `ctest -R 'finite_domain_counts|CNF'` from the build directory. The kernel
suite compares the result with Boolean enumeration and direct labelled graph
enumeration. The command-line fixtures exercise fallback, free variables,
precolored triangles and the disabled general recognizer.
