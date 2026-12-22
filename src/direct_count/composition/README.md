# Counting across independent components and clause cuts

The CLI first tries the existing whole-input counters. For ordinary
unweighted input it can then use different exact counters on different
parts of the same CNF. This is useful when, for example, a finite-domain
constraint graph and a parity system share one clause.

`src/direct_count/root_count.cpp` checks the counting mode and runs placement and
grouped sweep. In `count.cpp`, `count_whole` and the component dispatcher
share the same four methods and their remaining work allowances. Whole
formulas try label relations first to avoid expensive table searches on
large symmetric systems. Blocks try finite domains and circuits first,
then label relations. Both orders finish with clause coverage.

## Soundness

An incidence partition assigns each variable to exactly one block. The
number of models is the product of the block counts times two for every
unused variable. On a partial success the CLI builds a fresh CNF for the
remaining blocks and multiplies the existing input multiplier by the
completed product. If only unused variables and fixed singletons would
be removed from a single remaining block, the CLI instead passes the
original CNF to preprocessing to preserve variable IDs. It never substitutes a partial answer for a full one.

Inside an unsolved connected block, iterative low-link search proposes up
to four articulation clauses. For each proposal a disjoint-set pass over
all other clauses constructs the actual variable partition. Given blocks
with counts A(i), let U(i) count local models after adding a unit that
falsifies each local literal of the removed clause. The exact block count
is the product of A(i) minus the product of U(i). Every model excluded
by the clause falsifies every local fragment. Variables occurring only in
that clause form singleton blocks. An incomplete subtraction is discarded.

An optional alternative view inlines signed OR definitions in up to 16
disjoint rounds. Both directions of the definition and the single use
must be present. Each assignment on the surviving variables has exactly
one extension on the erased outputs. The original signed clauses remain
available when a trial declines. The finite-domain, circuit, relation and
coverage paths can also use this view. In projected counting every erased
output must be hidden. Weighted inputs use a separate price-aware path.

## Limits

The composition allowance defaults to 300 million deterministic work units.
It covers dense remapping, graph passes and every local method call. Each
local call also draws on the remaining allowance for its method and has a
25 million unit cap. Rejected calls debit their work. Setting
`--composework 0` bypasses both compacting and composing. Setting
`--groupedsweep 0` keeps coverage disabled even inside components.

The preliminary dense remap is allowed on sparse ordinary, projected and
exact rational or complex inputs with at least 4,096 declared variables.
A free visible variable contributes the sum of its literal prices, two
when both are one. A free hidden variable contributes one. The CLI
preserves the original multiplier and remaps the sampling sets and
surviving weights together. It skips this operation when auxiliary input
metadata needs the original identifiers or an unused weight cannot safely
be removed.

The partial handoff and the clause subtraction apply only to ordinary
unweighted counting. In particular, different witnesses of the same
visible assignment can disagree on a bridge. The projected counter keeps
compatible families of satisfied clauses instead.

## Tests

`tests/composition.cpp` uses exhaustive Boolean enumeration to check
signed bridges, duplicates, tautologies, free variables and incomplete
handoffs at small work limits. The CLI regression
`tests/cnf-files/component_remainder.cnf` runs with composition enabled
and disabled and checks the same exact product with an external multiplier.
