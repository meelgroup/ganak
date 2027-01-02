# Exact rational and complex weights

`priced::count` returns the sum of literal weight products over distinct
visible assignments that admit an extension. Each visible variable contributes
its weight for the selected polarity, including variables absent from the CNF.
Hidden variables have unit weights. The caller applies any external multiplier.
The separate feasibility flag records whether any extension exists. It stays
true even when all weights vanish or positive and negative terms cancel.

## Evaluation

For each visible variable, take a common denominator of both coordinates of
both weights. This lets products and sums use pairs of GMP integers. Every
complete term includes precisely one factor per visible variable, so the final
division by the product of those denominators is exact.

Unit propagation keeps fixed variables as unit clauses. Long clauses become
chains of OR definitions. An intermediate gate whose inputs are visible has
a unique extension and can be counted with unit weights. A gate depending
on a hidden input remains existential.

Elimination chooses a vertex of minimum eligible degree in the live primal
graph. A visible vertex is eligible when it has no hidden neighbor. Its output
factor then contains only visible variables, so no sum over visible weights
can reach a hidden bucket. Hidden buckets existentially quantify by OR.
They store a single support byte per entry. Only visible buckets also
store exact masses. Each output table goes to the first later
vertex in its scope. Its storage is released as soon as that vertex has
consumed it.

If this plan is too wide, the solver can retry with recovered gates whose
inputs have already been proved functions of the visible assignment.

## Conditioning and decomposition

With up to four visible variables whose weights differ across polarities,
the circuit counter counts each disjoint restriction, projecting hidden
variables if needed. The remaining equal weights form a common factor.

For more unequal pairs, conditioning first splits the formula into connected
components. This uses all variables, including shared hidden witnesses.
Each component inherits its own projection and integer prices. Its extendible
visible tuples combine freely with those of the other components, so their
totals multiply and their feasibility flags combine by AND.

Each reduced component can retry elimination or use the small circuit case
above. If both are inapplicable, branch on a most frequent visible variable,
preferring unequal weights on ties. Propagate each choice and split again.
A fixed visible variable contributes its selected price and a free one
contributes the sum of its prices. Hidden variables contribute no factor.
The two branches are disjoint on the projection, so their totals add and
their feasibility flags combine by OR. A zero total cannot establish
infeasibility. Any incomplete branch causes a decline.

## Limits and checks

`--pricedwork` defaults to 100 million deterministic work units. Set it to
zero to bypass this route. Work includes input visits, graph fill, table
cells, arithmetic sizes in 64-bit units and the operations consumed by
nested circuit calls. No decision uses elapsed time.

The entry caps are 32,768 variables, 120,000 clauses and 500,000 literals.
Further limits include 18 live neighbors, eight million cells in a plan
and a 96 MiB estimate for live table data. Gate recovery and conditioning
are restricted to 8,192 variables and 50,000 remaining clauses. Recursive
conditioning permits 24 decisions per path, 4,096 branch points overall and
12 million work units, since most inputs that reach it are declined.
All subproblems share this allowance and the original work budget. A decline
leaves the original CNF and weight map available for the general solver.

`tests/priced.cpp` uses independent full-assignment enumeration and exact
rational arithmetic for small random inputs. It also checks wide clauses,
an equivalent encoding with existential gates, weighted paths, dense
equality graphs, cancellation, contradictions and deterministic exhaustion.
To exercise conditioning, it expands small oracle inputs with unique signed
copies that force a wide graph. A connected 253-variable case checks that a
single selector can release twelve independent weighted components.


### Integer incidence contractions

If ordinary rational pricing declines, the CLI can try a separate exact
contraction on the original CNF. A reduced `--pricedwork` disables the
extra attempt. Its own `--tensorwork` limit defaults to 2^37 and zero
disables it. Charges include graph visits, order search, table cells
and scalar product terms. Order heuristics use floating-point scores
only to choose the tree. Feasibility and values use exact arithmetic.

Each variable tensor copies one bit to its incident edges. Each clause
returns one except at its falsifying assignment. A join sums products
over the common edges. The planner preflights every price cofactor. It
uses one annealing search per residual network. Each group of six
refinements saves a tree. Start with eight groups and allow sixteen
when they fit the estimated per-mask share of planning work. For L
leaves this charges C(L+1,3) greedy pairs, six rounds of 128 sweeps
and a scan of all one-variable restrictions per group. The shared
planning cap is always enforced on actual visits, even when a group
costs more than estimated. For a costly join, restrict these saved trees
to both cofactors of each possible additional variable and compare
the sum of the two costs with the uncut cost. Try this only if the
uncut cost exceeds the estimated scan of all restricted trees or the
uncut plan cannot fit. If a copy leaf already exceeds the rank limit,
first fix the highest-degree variable and plan each branch separately.
Explicit fused multiply-add operations reduce compiler dependence in
the order search. Different math libraries can still pick different
trees. The solver precharges every selected tree before evaluating any.

The bounds apply to all inputs. A decline prints its reason and tensor
work at verbosity 2. They have the following purposes.

- All variables must be visible and weights real. A separate feasibility
  bit preserves satisfiability even if the weighted sum cancels.
- Eight 64-bit words store a frontier of at most 512 active occurrences.
  Before removing aliases, allow twice that many variables or clauses
  and eight times that many literals to bound preprocessing. At most
  127 free variables remain after conditioning, so even the count of
  all assignments fits in an unsigned 128-bit word. At least one free
  variable must remain for the tensor representation.
- Cap rational inputs at 2 KiB per price and 8 KiB total numerator
  and denominator magnitudes, and charge for multiword products.
  The number of asymmetric prices determines the number of masks
  exponentially. Their saved trees and products must fit 128 MiB.
  With L residual variables plus input clauses, reserve two trees of
  4L nodes each (binary joins and vector growth), two price products
  and 512 bytes of metadata per mask.
- A rank-28 table at 16 bytes per entry takes 4 GiB. Cap ranks at 27,
  then preflight the peak including both inputs, transpose, output and
  row scratch against 2.75 GiB, leaving 640 MiB beyond the stored plans
  for Ganak, offsets and allocation overhead.
- Planning has a separate ceiling of 2^29 visits, 1/256 of the default
  total allowance. Product work includes every multiply-add position
  plus leaf and join array sizes. A failed trial consumes its visits
  even if nothing is contracted.

Run `tensor-test --plan < file.cnf > joins.txt` on unprojected MCC
decimal input with both or neither price supplied per variable.
Compile `scripts/check_tensor.cpp` as described at its
head and run `independent file.cnf joins.txt`. This checks the trees and
uses inclusion-exclusion on subsets of violated clauses instead of
variable assignments. It does not need the solver or its answer.
