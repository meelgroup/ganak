# Positive requirements and pairwise exclusions

The whole-input route accepts monotone positive clauses and binary
negative clauses, requiring both kinds. The latter form an exclusion graph. Each component of
the graph supplies an independent set and hits the positive clauses
incident on that set. Nothing requires a grid of variables or a common
conflict pattern across components. Both modes support strictly positive
rational weights by clearing denominators per visible variable. The input
multiplier is applied in the caller.

## Counting all assignments

Propagate singleton requirements and remove their excluded neighbours.
Include all fixed prices. Enumerate independent sets of each residual
component, including vertices outside the requirements. Group by the mask
of requirements hit and sum the assignment prices within each group.

For a set T of allowed requirements, sum within each component over
masks contained in T. Multiply these sums. Inclusion–exclusion cancels
assignments that miss a requirement. The computation streams the subset
tree from high to low bits. When a bit is allowed, the change to a factor
is the sum of terms with this lowest bit whose higher bits are allowed.
A small subset transform per occupied window precomputes this change.
Once the last bit of a factor is processed, pull it out of the remaining
sum. At a cut where no term straddles the cut, lower terms are unaffected
by upper bits. Cache the remaining sum by the vector of current values
of the still active factors. Equality is exact, including the prices.

## Projection

For each component, branch on visible variables first. For a fixed local
valuation enumerate maximal compatible sets of hidden vertices using
Bron–Kerbosch on the complement. This preserves feasibility since adding a
hidden vertex can only hit more positive requirements. Keep the whole
family of attainable supports for that valuation, with a single weight.

A set of k requirements incompatible in pairs over all local supports
needs one hit from each of k components. Remove supports missing all of
them. After pruning, if every support meeting i also meets j, it suffices to
demand i. In particular identical requirements need be retained only once.

Each prefix of visible choices has a downward-closed family of sets of
requirements it can meet. Start with only the empty set. Store the family
indicator in a reduced BDD. For a new visible choice, take the disjunction
over its possible supports S of the old indicator at G minus S. Require
each row when its last possible supplier is processed. Equal resulting
BDDs represent equivalent residual obligations, so add the prefix weights.
At the end the true terminal has the projected count. Hidden witnesses
never add multiplicity.

The entry limits are 2,048 variables, 100,000 clauses and 96 requirements.
The nonprojected method supports up to 30 remaining rows, 63 vertices per
component, 500,000 small transform cells and a bounded memo. Projection
supports 96 vertices per component and 1.6 million BDD nodes. Unsupported
weights, a missed structural check or an exhausted allowance cause an
ordinary decline. Set `--exclusionwork 0` to disable these methods. Both
also respect `--groupedsweep 0`.
