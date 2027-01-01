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

## After preprocessing

`root::count_simplified` calls the same elimination a second time on the
formula that Arjun returns, with its weights already scaled to coprime
integers, in modes 0, 1 and 2. Optional sampling variables are functions
of the sampling set, so they count as visible and may carry weights. The
remaining variables stay existential. A decline hands the formula to the
general counter unchanged.

Plans here may be wide and their numbers long, so this call evaluates the
tables modulo primes below 2^62 instead of with exact integers. A cell
then takes eight bytes per prime and coordinate. Each coordinate of the
scaled total is bounded by the product, over the visible variables, of the
summed absolute coordinates of both weights. Primes whose product exceeds
twice that bound determine the total by the Chinese remainder theorem. Up
to 16 primes share one pass over the tables, fewer if the live tables
would exceed 1.5 GiB. The number of primes, the memory and the work follow
from the plan alone, so a plan beyond a limit is declined before any table
is filled.

The greedy order is tried first with a small allowance. If it declines,
the min-degree orders of FlowCutter give a tree decomposition of the primal
graph at next to no cost. Its bags, from the leaves up, give a second
elimination order, subject to the same rule for hidden neighbors. The plan
with fewer table cells is taken. Only if that plan is declined or costs more
than `--simpelimfirst`, and the decomposition has width 36 or less,
FlowCutter also computes cuts, with a ninth of the counter's iterations. For
a plan that waits for the counter (next paragraph) the cuts wait as well,
until the counter has stopped at its limit: they take seconds, and the
counter may be done before. Their order is then used if its plan is the
cheaper one. A
graph that the counter would not decompose (`--tdmaxdensity`,
`--tdmaxedgeratio`) is not decomposed here either.

A plan of up to `--simpelimfirst` units (30 billion) is evaluated at once.
A more expensive one waits: the general counter runs first, limited to as
many of its own work units as the plan has, at most `--simpelimhead` (a
trillion). Its unit is about one CPU cycle (`Counter::search_work`), so the
head start takes a quarter to three quarters of the time of the plan, and
at most about five minutes. Many formulas with an expensive plan are counted
within seconds by the search. If the counter reaches the limit it stops with
`WorkLimitReached`, and the plan is evaluated. With several threads or
`--appmct` there is no head start, and the elimination goes first.

`--simpelimwork` defaults to three trillion units. A unit took 0.4 to 1.7 ns
in the measurements, more with few primes and large tables. Zero switches this call off,
and so does the switch of the direct route of the same mode
(`--pricedwork 0`, in mode 0 `--circuitwork 0`). The caps are 27 live
neighbors and 2^31 cells in a plan.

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
