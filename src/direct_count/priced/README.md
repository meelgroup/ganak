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

## Weighted label placements

After the general weighted methods decline, modes 1 and 2 can use the
placement decoder on fully visible inputs. The decoder proves the
exactly-one constraints, either by checking all exclusions or by counting
incidences against disjoint cliques. The weighted join requires all k
labels to share the same scopes of k cells. It enumerates each label's
placements once. A label that can take every cell without a given can
be saved for last. The other k−1 labels cover k−1 distinct cells in
every scope, so their complement is its unique placement.

Record a bit for each variable whose price differs across polarities
and which is true in some placements of its label and false in others.
A placement flips its selected bits on and the last label's bits in
those cells off. Disjointness guarantees that each bit flips at most
once. Each complete join contributes to one histogram bin. Only then
multiply the frequencies by the scaled integer prices. In particular,
a vanishing sum cannot mask the existence of solutions.

The extra attempt requires both `--pricedwork` and `--placementcnt`.
It charges `--placementbudget` for input clauses and literals, generated
pairs, variables per cell-search node, arithmetic, enumeration, mask
operations, probes and histogram entries. Before joining, 64 deterministic
random descents sample the charged work in eight groups of eight.
At uncompressed nodes the estimate weights word scans and candidate
intersections by the product of earlier live domain sizes. A packed
four-domain finish contributes only its scans, live candidates and
pair checks. The probe skips data-dependent triples and histogram
updates in that case. If three or more domains require more than one
word, the probe continues into the ordinary subtree, as the join does.

The lower median of group means, capped at the overall mean, limits the
influence of one unusually deep path. An estimate above four times the
remaining allowance declines early. The actual join still checks its
budget independently. The route supports up to 16 labels, 128 cells
and 20 nonconstant bits. Each domain is limited by `--placementdomain`
and a storage cap of 16,384 placements, reduced to 2,048 for all domains
except the one saved for last. Over-limit cases return no partial count.
