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

## Exact reduction of weighted messages

A static elimination order may create fill edges for a message that turns
out to be constant. After the ordinary planner and the sparse-price tests,
a fully visible problem can instead eliminate a variable of minimum current
degree and immediately reduce the resulting factor. A coordinate can be
removed from its scope only if every pair of values differing there is
equal in both integer coordinates. The variable itself is still summed and
priced once. This can remove edges as well as preventing new fill.

This retry requires a checked all-false witness. Consequently a missing
entry and a feasible zero-weight entry can both be treated as numerical
zero, even for signed prices. Feasibility of the final result does not
depend on the sum. There are no hidden variables in the retry.

If only messages remain on at most 40 variables with minimum degree at
least eight, a second plan can slice a dense residual. At each step, fix
a bit present in many expensive tables and replan until each slice has
width at most ten. Each assignment to the fixed bits is a disjoint
subproblem. Multiply their literal weights once, restrict every original
message to those bits and sum over the remaining variables as usual.
The separate slice allowance, `--pricedslicework` (default 2 trillion
work units, zero disables slicing), pays for copied entries, contractions
and products including their integer sizes. Plans exceeding twelve cut
bits or eight million output cells across all slices decline. Input
messages and temporary tables each retain a 96 MiB table limit.

The ordinary priced budget pays for adaptive planning and reduction,
reserving the prior conditioning allowance for a possible fallback.
Exhausting either budget discards the entire retry. Setting
`--pricedwork 0` still disables the whole weighted route.

The adaptive cases in `tests/priced.cpp` verify signed and complex
prices, exact cancellation and an interrupted slice sum. They shuffle
the inputs and compare against direct enumeration of the primary bits
of random systems with uniquely determined AND outputs.
