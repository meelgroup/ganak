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
