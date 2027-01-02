# Independent checks of exact counts

These tools use the original input. They have no dependency on the solver.
Pass the original, uncompressed DIMACS unless noted otherwise. Use a separate
process for each check and apply an external address-space limit.

## General elimination

Run `python3 scripts/verify_elimination.py file.cnf.xz --expect 17/32`.
An uncompressed file also works. This verifier accepts explicit rational or
decimal weight pairs. An unpriced variable has both prices equal to one.
Hidden variables are eliminated existentially, then the displayed bits are
summed. It reports a refusal if its work or storage estimate is too large.
A refusal is inconclusive. Increase `--work` to change the operation budget.
Run `python3 scripts/test_verify_elimination.py` for small exhaustive tests.

## Circuits in topological order

On an AVX2 host with g++ run
`python3 scripts/check_triangular.py a.cnf b.cnf`. Each non-unit clause is
assigned to the variable with the largest index in that clause. For every
such output, exhaustively verify that exactly one output value satisfies its
clauses for each local input assignment. Emit a Boolean expression for when
the positive output is forced, then count satisfying input assignments in
256-bit batches. The unit clauses are evaluated as output tests. Multiple
formulas share common expressions. Their counts remain separate.

This check requires unweighted, unprojected inputs with one clause per
line, at most six local inputs per output and at most 35 free inputs.
An arbitrary renaming may destroy the required ordering. Use it on the
original file before testing the solver on transformations.

## Minimal hitting sets

Build and run the standalone verifier from the project root.

```sh
c++ -std=c++20 -O2 scripts/check_transversals.cpp -o check -lgmpxx -lgmp
prlimit --as=3758096384 ./check < file.cnf
```

The supported layout starts with the vertices, two isolated fixed bits
(false then true), and incidence variables. Use the original sorted clauses.
The checker reconstructs each conjunction from its binary clauses and
checks the reverse implication, the edge demands and every incidence.
Each incidence bit therefore has exactly one value for every cover.
The owner demands hold exactly when removing any selected vertex would
leave at least one edge uncovered.

For unweighted ordinary input the checker either proves the edges form
a complete product of disjoint pairs, or enumerates increasing vertex
sequences until every edge is hit, then checks each vertex is needed.
In the product case, missing one endpoint of every pair permits forming
a disjoint edge. Thus each minimal cover consists of exactly one whole pair.

For projected inputs the checker keeps separate lists of uncovered edges
and edges hit exclusively by each selected vertex. It drops a candidate
that destroys the last private edge of any earlier choice. On a completed
cover it evaluates the visible variables and inserts the resulting tuple
into a set. It groups distinct tuples by their unequal weights, then sums
their exact rational masses. This parser accepts nonnegative fixed-point
decimals and integer weights, with both signs explicitly priced for a
priced variable. Variables without prices contribute one.
