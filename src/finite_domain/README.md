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
  bit-plane encoding.
- The **general recognizer** (`lift.cpp`) finds domains in an arbitrary CNF.
  It handles list coloring and other constraint problems over small domains.
  It is skipped when the decoder has already recognized the input as a
  coloring.

## When it runs

It runs once, on the whole input, before Arjun preprocessing and before
the main search. `--finitems` (default 900000, i.e. 15 minutes) is the
wall-clock budget in milliseconds; 0 turns both entry points off. The grouped sweep runs
before both entry points, and the placement counter runs between them.
When the recognized problem still contains single Boolean variables or
constraints over three or more domains, it is a weak match, and the
recognizer cuts its own budget to 20 ms or 250 ms so that it does not
spend the full budget on what is mostly a Boolean formula. Recognition fails quickly on most
other inputs. On the 700 MC2023–2026 Track 1 inputs, half of the rejections
took under 0.05 s and 90% under 0.25 s. Only a few dozen inputs spent the
whole budget. The default is long because the searches that succeed are
long. With 15 minutes the general recognizer counted 21 of the 33 inputs
that exhausted a 5 s budget, 10 of them in over a minute. Of the 12 others,
one was solved by normal search in 41 s. The other 11 are not solved by
develop within the time we have data for: 2 h on Trillium for MC2023 and
MC2024, and 60 s locally for the three MC2025 and MC2026 inputs. So the
longer budget cost nothing on this set. On a short benchmark, lower
`--finitems` accordingly.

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
   search budget is then cut to 250 ms. It is cut to 20 ms if fewer
   than half of the variables are in probed scopes, or if one-bit
   domains outnumber probed scopes four to one.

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

The coloring decoder builds the same kind of problem directly from a
verified graph coloring: one domain per vertex, and equal labels
forbidden on each edge. It then fixes a clique to distinct colors. In a
coloring every assignment of distinct colors to the clique has the same
number of extensions, so the count is multiplied by the number of such
assignments, *k*(*k*−1)⋯.

**Fixed values.** A unit clause simply removes labels from a domain, so a
problem with some variables fixed in advance, such as a coloring with a
precolored triangle, is an ordinary finite-domain problem for the general
recognizer. No special decoder is needed. The MC2024 Track 1 inputs 043–050
are 4-colorings with a precolored triangle. The general recognizer counts
043, 045, 046 and 048–050 in 155–720 s on one core. Develop's earlier
precolored decoder needed 166–522 s for those other than 049 and did not
finish 049 in 600 s. Develop's normal search times out on 043, 045 and 048–050
at 2 h.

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
