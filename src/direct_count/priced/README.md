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
