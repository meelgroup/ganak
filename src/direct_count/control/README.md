# Counting guarded comparisons

The control counter applies to ordinary unweighted CNFs with every
variable visible. It can decline at any stage. It never uses an incomplete
pattern list, a heuristic score or a sampled frequency as a count.

## Proof of the transformation

A wide clause and its matching binary implications certify an AND
definition. The compiler chooses outputs whose definitions do not use
other chosen outputs. It removes the proofs and substitutes **every** use.
The resulting CNF represents the same assignments on the remaining
variables, each with a unique extension to the removed outputs.

A distributed comparison may hide a definition. Two clauses that agree
on every literal except for two opposite pairs can be folded.

```
(C ∨ a ∨ b) ∧ (C ∨ ¬a ∨ ¬b)  ≡  C ∨ (a ⊕ b)
```

The counter introduces a variable equivalent to the comparison using
four clauses. It looks for possible comparisons on wide scopes before
folding the corresponding short implications. Each individual rewrite
is exact even if the remaining clauses do not form a gate.

## Two ways to split

1. Recover certified affine equations and retain all other constraints
   as disjunctions of affine forms. Pick a guard and sum the two disjoint
   cofactors. Propagate forced equations using a reversible basis.
   Count disconnected components independently and multiply by two for
   each unconstrained coordinate. Cache keys encode complete local forms
   with signs and row boundaries. When few disjunctions remain, subtract
   the assignments falsifying one whole disjunction. This installs only
   linear equations. Small scopes can instead pass their forbidden
   assignments to the exact factor counter.
2. With a CaDiCaL target, the CLI can define a fresh indicator for each
   distinct guard disjunction. Enumerate its feasible truth patterns by
   blocking each entire pattern. Only a final UNSAT certifies completeness.
   For each pattern, count the original free coordinates subject to those
   indicator values. The indicators have unique definitions. The patterns
   partition all models even when the controls and data overlap.

## Limits and branching

At the root, SAT enumeration reserves one sixth of the remaining
allowance for direct splitting. Unused units carry over to the next attempt.
Enumeration stops after at most 4,096 patterns and has its own ceiling
of 120 million work units. Solver calls have decision and conflict limits.
Incomplete results, exhausted limits and unsupported shapes fall through
to the other routes. Component calls use direct splitting only.

Probing can prioritize guards inside the direct counter. If the direct
counters decline, ordinary search keeps its existing
branching order. Early propagation conflicts alone do not predict how
well the search will decompose or reuse cached components.

Use `--controlwork 0` to disable these attempts. Setting `--elimwork 0`
disables the stand-alone factor counter. Leaf calls inside the control
counter draw from the control allowance.

## Large conditioned branches

After 128 million work units on one pattern, discard that incomplete
branch. Keep the sum of *completed* patterns. From this pattern onward,
pin the signed indicators on a fresh copy of the expanded CNF. Propagate
and merge implications, then try complete table elimination with a
minimum-fill order. A failed width plan can still use the narrower
partial elimination and search. Discard the whole sum if any term
remains uncounted. No CPU or wall time enters the decision.

Substituted gate outputs leave holes in the variable numbering. The
simplifier reports them as unused, but each has a unique value in the
original formula. Subtract their number from the free-variable exponent.
Retain the factor of two for every genuinely unused variable.

## Additional control splits

After the usual whole-formula attempts decline, the CLI tries the
remaining formula with a separate `--conditionwork` allowance. The
default is 180 billion deterministic work units. Set this option to zero
to disable just the additional attempts. Setting `--controlwork 0`
disables both stages. The new stage requires ordinary, unweighted
counting with all variables visible. Only the shared disjunction route
is available without the CaDiCaL target.

If the initial attempt declines, the compiler may retry after contracting
signed copies certified by complementary binary clauses. The retry draws
from the same budget. Each eliminated copy has a unique value. A single
implication is insufficient to identify two variables.

### Shared disjunctions

Suppose a set of clauses contains every signed literal of the same
disjunction G. Write R for the rest of the formula F. On the branch
where G is true those clauses impose no restrictions. Hence

    count(F) = count(R) − count(R ∧ ¬G) + count(F ∧ ¬G).

Each term uses the same variable universe. The counter checks containment
before removing clauses. It propagates units, splits independent components,
restores free factors and reuses exact local CNFs. A cheap first pass tries
sparse and dense factors. A second pass can contract decision diagrams.

### Disjoint prefixes

A SAT model proposes values in a fixed control order. At several depths the
counter tries the simplified formula with **all** remaining constraints.
Implied literals are skipped. A shorter prefix that contains a previously
counted prefix is ineligible. A successful count blocks precisely those
decisions in the SAT solver. The next residual is always constructed from
the original expanded formula. Only final UNSAT certifies coverage. A
failed residual, unknown SAT result or exhausted allowance discards the
incomplete attempt.

For a small dense core, the counter can also search its assignments and
test candidate common literals by asking whether any opposite value
remains possible. Only UNSAT proves a batch of common literals. The
counter retains all unproved constraints.

### Ordered words

Some controls encode ranks for operations and their operands. The
compiler tabulates the unary and binary constraints of small label
domains. It checks that drivers occupy distinct ranks and each operand
reads an earlier rank. It reconstructs the signed bit correspondences
independently of the original labels. Folded comparisons can be restored
when propagation proves the omitted implications. Every reachable table
entry must have a unique extension to its auxiliary variables.

For each choice of operands, Boolean decision diagrams represent output
bits as functions of the free input bits. Forcing conditions must cover
every input, agree on values and satisfy all local clauses. A state
consists of the remaining operations and the **multiset** of preceding
word values. Equal values still represent different ranks. An operand
pair may use the same rank twice. A restriction on the penultimate rank
is checked on the uncached final step. A separate feasibility test may
discard branches whose constant bits cannot reach the target. It never
supplies a multiplicity. On these fixed lanes, a sequence of small truth
tables can replace repeated propagation if every clause belongs to a
total definition. Equal word choices are grouped with their exact rank
multiplicity. Each operand loses only the specific occurrence forbidden
by a penultimate-rank restriction. The final count sums all source assignments
satisfying the target and restores independent free bits.

### Difficult residuals

A complete small projection can be replayed as disjoint cofactors.
Neighborhood colors propose a signed renaming for cache lookup.
Reuse requires equality of the entire normalized CNF and its variable
count. For a variable x, remove x from its incident clauses to form the
tails. If a subset of those tails is jointly unsatisfiable, at most
one value of x can extend an assignment to the other variables.
Resolving the certified subset against all opposing occurrences checks
existence. A failed proof leaves the variable in the formula.

The residual counter uses the dense planner's elimination order and
integer-weighted decision diagrams. It multiplies factors and sums out
the last shared variable in a single traversal. A capacity failure can
split the unchanged residual on a frequent variable. No partial diagram
or partial sum is returned as a count. All strategy decisions use
structural bounds, work charges or deterministic search limits.
Cache allowances charge a fixed overhead plus twice the encoded key
size, independent of the standard library's buffer growth policy.

## Conditioning on mutually exclusive literals

For a fully visible integer or positive rational count, the CLI can try
`choices.cpp`. Like the other control routes it requires `--controlwork`
and `--conditionwork` to be nonzero. Its own allowance is the value of
`--conditionwork`. It only accepts full counts. Costs refer to
occurrence visits, clause scans, assignment tests and table operations.

A clique on signed literals has one binary exclusion for each pair.
In each disjoint clique the choices are exactly one true literal or all
false, subject to all the other clauses. Two or more groups can give a
small enough product for direct conditioning. Propagate each choice.
Every fixed variable contributes its selected price once. Every other
variable stays in the residual, including those with no occurrences.
Pass these residuals to the existing elimination or price counter. Stop
at 1.2 million patterns and at 512 remaining variables per leaf. A
failed leaf invalidates the entire attempt.

### A chain of deterministic layers

The number of sequences may exceed the pattern limit. Before enumerating,
`choice_layers.hpp` tries to assign every clause to one group, an
independent component or a final unit test. A binary implication to a
control suggests that its other variable is local to this group. All
clauses are retained. The nonlocal variables must link the groups in a
path. Each layer has the same number of input and output bits. Its
outputs are exactly the next layer's inputs, apart from the two ends of
the path. No other variables cross the boundaries.

For each choice, including the all-false option, fix forced private
literals and form components from the remaining clauses. For every
input tuple of each component, unit propagation must give a complete,
consistent assignment. This certifies both existence and uniqueness.
The component must have at most eight input bits. Both directions of
the path are candidates, and an uncertified direction is discarded.

* Without prices or final restrictions every initial word and every
  sequence of choices determines one model. Multiply the number of
  words by the product of the choice counts. This works up to 60 bits.
* For at most 20 bits, start with the weights of all input words. Sum
  into the next state for each choice, paying for every private bit and
  output bit once. Finally apply any required output literals. The
  arrays contain integers after clearing denominators. Their entries
  are bounded by the product of the sums of the two prices per bit.
  Decline above 5000 bits per entry.

Independent variables and components are counted separately. The
unconditional chain path is checked independently by
`scripts/check_choice_layers.py` using exhaustive bitsets on small
components. The `choice_splits` CTest compares both counting paths
with exhaustive enumeration, including sign changes, mutations,
rational prices and forced fallback.

For rational choices, the sum of the bit lengths of the real numerators
and denominators of both literal prices plus one bit per variable must
fit in 32,768 bits. This bounds the length of a partial sum after using
the product of all denominators as a common denominator. The residual
route charges fixed products and joins using this bound in 64-bit words.
Layered updates count groups of eight words in the scaled state bound.
