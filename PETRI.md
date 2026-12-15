# Exact set-valued coloring in the Ganak command line

Ganak detects the structure after parsing the whole input, before preprocessing.
It needs no annotation, place count, unit count, file naming convention or
specific variable order. Use the usual integer or rational mode. The switch
`--petri 0` disables the optimization. With `--verb 1`, a successful run
prints `[petri] counted` with the method, layout, dimensions and gate count.

## Model and proof obligation

A place may use **multiple** labels. For each place u the CNF requires at
least one true cell x(u,j) from a nonempty eligibility set E(u). Other cells
of the same place remain free to be true. Each edge uv prohibits x(u,j)
and x(v,j) from both being true for every label j. Equivalently, each
column selects an independent set and every place must be covered by an
eligible column. Counting one color per vertex would lose valid models.

Recognition and counting are separate. A decoder returns a graph, eligibility
masks, and the signed DIMACS literal for every cell. Row and column order
are fast guesses. To handle general permutations the decoder links
literal polarities, finds connected components of the conflict graph,
and aligns isomorphic copies. The row ORs supply known vertex identities.
For a connected graph one can also learn the missing identities while
aligning partially observed copies. Disconnected blocks can reorder their
labels independently. Every path checks the same three invariants.

1. Cell literals form a signed bijection of all remaining variables.
2. Every positive OR is assigned to one distinct row. The listed cells make
   up precisely that row's eligibility set.
3. Every remaining constraint is a same-label binary exclusion between
   different rows, and every observed pair occurs in **all** columns.
   Repeating an identical binary exclusion is harmless.

The decoder needs just one such witness. Counting every possible alignment
would incorrectly introduce symmetry factors. Arbitrary label choices and
automorphisms are safe under a verified bijection. Both literal weights move
with each variable and are exchanged if the variable is complemented.

## Alternative encodings

A bounded pass can eliminate a signed variable z with a complete definition
`z <=> OR(a,b,...)` and one positive external use `(z OR R)`. It consumes
the reverse clause and **all** forward binary clauses. The remaining clause
is `(a OR b OR ... OR R)`. The external use may be a unit. The same pass
handles trees and ORs with signed inputs, including definitions of conflicts.
Each original assignment extends uniquely. With rational weights, both
weights of the removed variable must agree and their common value is
included once. A one-way implication is insufficient. New decoders should
meet the same bijection or explicit weighted extension requirement.

## Counting and fallback

* Independent blocks multiply. An isolated row contributes the product of
  all literal-pair sums less the product obtained by forbidding every
  eligible true literal.
* A clique of size q forces q distinct singleton choices. Count the
  remaining subsets symbolically and sum over bijective labelings, with a
  separate small-residual engine on compilers supporting unsigned 128-bit
  integers. Weighted labelings use an integer permanent recurrence.
* Nested eligibility sets also admit inclusion-exclusion with a transfer
  over future neighborhoods. Other small cases use exact cograph tables,
  compatibility components or subset inclusion-exclusion. The latter
  methods also support arbitrary eligibility masks with unit weights.
* Rational arithmetic factors out denominators and common factors.
  Ganak's global multiplier is applied once at output.

Projection, quantifier blocks, compilation, debug CNF emission, noncanonical
sampling sets, other arithmetic modes and redundant clauses bypass the
shortcut. The parsed input is left untouched. A missed pattern or exhausted
work budget resumes Ganak's ordinary path, never a partial answer.
The current input guard permits 65,536 variables before folding, one million
clauses and 2.1 million literal occurrences. A decoded grid has at most
512 places and 64 labels. Search, table and arithmetic budgets further restrict
each method. Orientation and alignment are bounded and can miss valid CNFs.
One failed alignment is enough to decline when later evidence contradicts
an earlier speculative choice. Arbitrary auxiliary encodings, exactly-one
encodings, and arbitrary preprocessing histories have no guaranteed support.

## Regression checks

Run these commands from the source directory with a built executable.
Python generates tests and independent reference answers only.

```sh
python3 -B tests/petri.py build/ganak --trials 512 > safety.jsonl
python3 -B scripts/fuzz_petri.py build/ganak > ordinary.jsonl
```
