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

## Affine retry

On a fully visible rational or complex formula, a decline can trigger one
more exact route. The affine recovery code must certify a system of equations
with no residual clauses. Sparse elimination is a bijection from assignments
of its free coordinates to models of the original CNF. A price becomes a
function of one parity of those coordinates. A constant offset swaps the two
prices. Equal supports share a balanced product of their integer price pairs.
A fixed price contributes a scalar.

For long supports, write one support per row of a binary matrix. Adding
column j to column i is equivalent to replacing coordinate j by the XOR of
coordinates j and i, everywhere at once. This map is its own inverse, so it
preserves the full sum. Up to eight sweeps make only changes that strictly
reduce the number of nonzero entries. Every surviving support must fit four
bits. A new variable for each non-unary support is defined by a complete
parity table, so its extension is unique. The usual bucket sum now needs
only a compact CNF. Unused free coordinates are still counted.

The retry accepts at most 100,000 variables and 360,000 clauses, with at
most 8,192 free coordinates. Its structural allowance is separate and capped
by the smaller of --pricedwork and --affinepricework. Integer arithmetic and
planning share --affinepricework, by default 200 billion work units. Setting
either flag to zero disables the retry. Estimated live table storage must fit
1,536 MiB. A dry pass checks bucket sizes and charged operations before
constructing the first table. All failures discard the attempt.

The additional cases in tests/priced.cpp fuzz the retry directly and check
both budgets one unit below completion. For parity inputs with complete
complex weights, scripts/check_affine_prices.py takes a decompressed CNF
and a Ganak output log. It uses a separate parser, a different variable
order and either small vertex-cover conditioning or a narrow exact table
calculation. Its controls() generator also provides equality instances with
and without a non-affine residual.

For a second Ganak run use
`python3 scripts/check_affine_prices.py --shuffle input.cnf new.cnf`
and run Ganak with `--td 0` on new.cnf. The permutation changes the
pivot and elimination tie order even when the direct count finishes
before tree decomposition. The option `--controls new-directory` writes
four generated CLI controls.

### Symmetric cliques in the affine factors

If planning the compact affine graph fails, a final retry can use exact
cardinality factors. For each distinct pair of integer prices, find the
connected components of its two-variable parity edges. A component of
size m qualifies only if every unordered pair occurs exactly once. Its
product on assignments with k ones is

    u^(m(m-1)/2 - k(m-k)) v^k(m-k)

where u is the equal-bit price and v is the unequal-bit price. The
implementation extracts the minimum common power of u without dividing.
Zero and negative prices work without special cases.

Delete just these edges and find two ordinary (non-clique) bits whose
removal separates the remaining primal graph. Partition whole components
between the two sides. Each local factor is assigned to one side or is
left for the separator alone. For each assignment to the two retained
bits, a side produces a polynomial. Its exponent on axis j is the number
of eliminated ones from clique j. Multiplication convolves disjoint sums,
and eliminating a bit shifts the term for one on each applicable axis.
The separator-only product is paid exactly once.

For each axis independently, apply the matrix K[a+b] to the first side's
coefficient lines, where K is the residual clique product at Hamming
weight a+b. Then take the dot product with the second side. This computes
all cross-side interactions without expanding the full count tensor.
Since K[r] = K[m-r], reversing both indices preserves each entry. Sum
and difference vectors halve the number of large products for paired
indices. The only divisions are exact halvings, checked on both integer
coordinates. Summing the four disjoint separator assignments and restoring
the common factor completes the integer total.

The retry shares both affine budgets. Entry limits are 512 free bits and
10,000 factors. The polynomial plan allows up to six cliques of order
4–64, eight live neighbors per eliminated bit and 65,536 coefficients per
line of the Boolean table. A dry pass over table dimensions
charges all convolution, transformation and dot-product work before the
first coefficient array is built. The live table cap remains 1,536 MiB.
Every refusal discards the attempt. The original affine plan has priority.

The test in tests/priced.cpp compares generated clique systems to direct
enumeration, including odd and even orders, overlapping memberships, missing
edges, free bits and complex prices. Each completed instance is retried
one unit below the observed structural and arithmetic allowances. A CNF
with 190 parity outputs also checks the integration against a binomial sum.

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

## Walsh transform of small signed factors

A different retry handles wide networks of small integer tables. As in
the slice retry, the formula must be fully visible with a verified
all-false model. When the live minimum degree reaches seven and then
eight, check whether at least 64 variables remain, all original clauses
have been consumed, all remaining literal prices are one and every
message is a real table of at most eight axes. A decline leaves the
messages unchanged.

For a factor `f` on `m` bits compute its integer Walsh coefficients
by addition and subtraction. The inverse expansion uses characters
`(-1)^(a dot x)` and one factor `2^-m`. On multiplying expansions
and summing over the original variables, a term survives exactly when
the XOR of the selected frequency masks, embedded in the global bit
positions, is zero. A surviving term contributes one factor of two
per original bit.

A local mask orthogonal to every nonzero row of `f` is a period of its
Walsh table. Split off a basis of these periods and represent the other
nonzero frequencies in affine coordinates, keeping the exact table
value at every point even when it is zero. First insert the global
period masks in a binary row basis. If the total number of period
coordinates is `p` and their global rank is `r`, any feasible choice
of the other frequencies has exactly `2^(p-r)` completions.

Reduce the other frequency masks and their affine offset against that
same basis. The resulting dependencies give one particular solution
and independent free bits, or certify cancellation. Exchanging a
basis vector for its XOR with another can make these vectors sparse
without changing the solutions. Expand each local coefficient table
on the free bits it depends on, then run integer elimination with unit
prices. Combine the exact powers of two above, checking divisibility
before any right shift. The input multiplier and the original price
denominator are still applied only once.

The transform permits 3,072 nonperiod coordinates and 1,024 free
bits. Sparse pivots hold at most eight million indices. The transformed
tables have the same 96 MiB and eight-million-cell planning limits as
ordinary elimination. The slice allowance pays for this retry, including
the large-input reduction, sparse row operations and integer arithmetic.
Setting `--pricedslicework 0` turns off both the transform and slicing.

For larger fully visible inputs this retry accepts up to 90,000
variables and 600,000 clauses, with at least three clauses per variable.
Each original clause must contain a negative literal and at most six
literals. The ordinary planner keeps its original limits, including
the 500,000-literal cap for its input range. Beyond that range the
retry allows 2.4 million literals and stops at degree eight if the
transform cannot finish.

The weighted tests compare 240 random factor systems in the original
and transformed coordinates. Another 96 shuffled CNFs have 64 primary
bits, signed rational output prices, and equality classes on every
term of nonzero mass. Brute force over those classes checks the
end-to-end count, including cancellation and an exhausted allowance.
