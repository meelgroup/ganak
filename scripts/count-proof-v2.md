# Count proof format, version 2 (experimental independent verifier)

This is an extension of `spec-count-proof.md`, not a replacement of version 1.
The existing `count 1` parser, Lean checker, and its explicit `--prover` names
remain unchanged. A `count 2` proof has the same whitespace token conventions,
original DIMACS variable identities, and projection-blocked deletion step X.
The following terminal rules use the original CNF, with any preceding X deletions.
No rule trusts a claimed numerical answer from the generator. The checker returns
a reduced exact integer or rational; compare the returned value against Ganak.

```
ganak --mode M --threads 1 --seed 0 --prob 0 --verb 1 --prover pr197 --certify P in.cnf
python3 scripts/certify197.py --count in.cnf P
```

Count 2 is selected only by `--prover pr197`. Without it `--certify` keeps its
count-1 (Lean) meaning, including its errors for weighted inputs and without `--arjun 0`.
The extended checker is deliberately not the Lean executable: it uses the
Python standard library and four isolated C++/GMP kernels (`certify197_domains`,
`certify197_ternary`, `certify197_transfer`, `certify197_choices_kernel`) that can be built with CMake or standalone with
`g++ -O3 -std=c++17 NAME.cpp -lgmpxx -lgmp -o NAME`. For an alternate build
folder supply `--backend`, `--ternary-backend`, `--transfer-backend` and `--choices-kernel`. Root counts are obtained from
unprocessed input. On a route that cannot emit a complete proof, the count-2
producer exits nonzero; the ordinary counting mode is unchanged.

## Grammar and semantics

First `count 2`, then a terminal, optionally preceded by X steps for P.
All `N`, `B`, and array lengths count the following elements; all variable IDs
are one-based; DW clause IDs are zero-based, matching the count-1 D tree rule.
The header is versioned to prevent a count-1 checker from interpreting a new
weighted step as an unweighted step.

* `X I P 0` (count-1 X with no hints): delete **live** original clause I
  (one-based) containing hidden pivot P when every live opposite-pivot clause
  has another complementary literal. The checker tests every such occurrence.
  Repair a model in inverse deletion order by flipping a hidden pivot; its
  projection, hence its projection weight, is unchanged. No deletion of a
  shown pivot is permitted. Then another X or terminal P.
* `DW N I1 ... IN`: the D domain rule extended to weighted/projected counts.
  Named clauses give disjoint signed one-hot domains; the checker must see all
  pair exclusions within each domain and verifies every other clause is a
  binary exclusion. Variables outside the domains must be free. Count actual
  feasible domain tuples, quotienting by the complete visible tuple before
  weighting each projected assignment once. No trusting a recognition claim.
* `KW N (B L1 ... LB)*N`: the K rule extended to bit-encoded domains. Each signed
  group names the bits of a word in little-endian order; the checker checks
  disjointness and coverage of all clause variables, reconstructs the allowed
  words and forbidden pairs from every clause, and rejects clauses spanning
  more than two words. Graph colouring is recognized only if every edge is
  a matching on the full palettes, admitting consistent names across cycles.
  Otherwise, use independent finite-domain table search (bounded to 64 domains
  per component). Colours indistinguishable by pins may be permuted; restore
  every eligible name assignment before applying weights/projecting. Count
  products of disconnected components; free shown bits contribute w(-v)+w(v).
* `TW`: fully visible ternary CNF, checked by weighted DPLL plus local
  sum-product elimination. Every clause is checked. This is a recount rule,
  not a claimed count; it may be as costly as the original count. Its work
  cap and memory cap can refuse a proof.
* `SW N (G PRIVATE IN OUT)*N`, with four length-prefixed arrays per layer:
  G is a signed mutex group, PRIVATE its layer-private variables (including
  G), IN/OUT the ordered boundary variables. Check all mutex exclusions, the
  private/scoped path disjointness, exact boundary identities, and that every
  clause is either in a layer or entirely outside the path. For each choice
  (including none) condition the original local clauses, split disconnected
  residuals and prove each local Boolean input tuple has a unique extension
  by unit propagation (or is inconsistent). Sum outside components exactly;
  multiply branch counts for total unweighted functions, otherwise sum-product
  over boundary assignments, charging every variable's weight at introduction.
* `CW N (G)*N`: length-prefixed arrays of signed mutex groups, for fully
  visible formulas without the path property. Check disjointness and every
  pair exclusion; independently sum all choices, condition by unit propagation
  and perform bounded-width exact factor elimination on each residual. The
  checker may decline on residual width/work limits.
* `P V1 ... Vk 0`: order containing exactly the shown variables. Independently
  reduce hidden local truth functions, retaining every residual test and each
  conflicting forcing condition. Count via exact sum-product of residual
  tests, with a work-limited fallback for small formulas. This is a checked
  projection/recount rule; the order alone is not a trusted witness. Supports
  weighted projected functions with non-unit weights on shown variables only.
* `Q I1 ... Ik 0`: one-based original clause IDs of positive requirements.
  The verifier checks the positive-clause/negative-pair structure against
  every row and counts feasible projected covers independently.

The input parser accepts ordinary MCC-format DIMACS with exact nonnegative
rational/decimal literal weights, explicit weight pairs, and `c p show`.
Unspecified literal pairs are (1,1); any non-unit hidden price, unsupported
semantic directive, complex weight, incomplete parse or exhausted work cap
is a rejection. Zero mass is not necessarily unsatisfiability, and these
rules certify **only** the exact count. The trusted system is these small
checkers and Python/GMP; no axioms or `sorry` are added to Lean.

`--work-limit` charges deterministic checker units: lexical input/proof
processing, search/tuple visits in DW/KW, and local table/propagation/arithmetic
operations in the other rules. These units are method-specific, not equivalent
to the solver's work units; wall time and certificate bytes are reported as
well. `scripts/run_certify197.py` uses the benchmark command and 3.5 GiB cap,
checkpoints one row per listed input, and reports a different count as a
**disagreement**, not a rejected or skipped benchmark. Use `--timeout 900`
for the prescribed external limit; `--variants` schedules additional
renaming, shuffling and polarity-flip runs on successful inputs.
