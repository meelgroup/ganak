# Weighted private gate outputs as factors

`factor::count` counts a weighted CNF (rational weights, `--mode 1`) in which
weighted variables are outputs of gates that nothing else uses. The standard
CNF encoding of a Bayesian network is of this kind: one weighted variable per
row of each probability table, equivalent to the conjunction of the value
indicators of that row. Arjun has to keep every weighted variable, so on such
an input with a million rows it never gets to the counter. This route runs
before Arjun and reads the clauses in place.

## Steps

1. **Private gates.** A literal `Y` is the output of an AND gate of `k`
   literals if `Y` occurs in one clause `Y | -l1 | ... | -lk` and `-Y` occurs
   in the `k` clauses `-Y | li` and nowhere else. `k = 0` is a unit clause,
   `k = 1` an equivalence; an OR gate is the AND gate of the negated literals.
   Found with occurrence counts from one pass over the clauses and a second
   pass over the binary clauses, then checked literal by literal. Summing the
   variable of `Y` out leaves a factor over the inputs: `w(Y)` where they are
   all true, `w(-Y)` elsewhere. If two outputs define each other, one of them
   goes. With a projection, a visible output is summed out only if its inputs
   are visible, and a hidden output is just dropped.
2. **Domains.** Among the clauses that are left, a clause whose literals
   exclude each other pairwise (there is a binary clause `-a | -b` for every
   pair) makes its variables one domain with one value per literal. Every
   other variable that is left is a domain of two values. A unit clause, and a
   gate whose output has weight 0 when false, remove values.
3. **Tables.** Each clause is a 0/1 factor over the domains of its literals,
   each gate a factor over the domains of its inputs, and the weights of a
   domain's variables a factor over that domain. Factors over the same set of
   domains share one table. A cell holds the number of an exact rational in a
   list of the distinct ones, so a million table rows with a thousand
   different weights need four bytes each. Weights of variables that are in no
   clause, and `w(-Y)` of every gate, are kept apart as exact numbers.
4. **Order.** Greedy elimination: always the domain whose tables span the
   fewest cells. A hidden domain is quantified (OR) and needs tables without
   weights; a visible one is summed and has to wait until no table joins it
   with a hidden domain. The first pass (step 5) chooses the order and the
   others follow it. It may use the work limit divided by the number of
   passes, so a decline costs one such share and not the whole limit. An
   order chosen without data would not do: it cannot know which tables come
   out constant, and on Bayesian networks with 20 to 28 nodes it overestimated
   the work 4 to 128 times.
5. **Exact arithmetic.** Table `T` times the least common denominator `L_T`
   of its values is an integer table bounded by `M_T`. So with `D` the product
   of the `L_T`, `D` times the sum is an integer `N` with
   `|N| <= prod(M_T) * prod(domain sizes)`. The elimination is run once per
   prime, on 8-byte residues, for enough 62-bit primes that their product
   exceeds `2|N|`, and `N` is put together by the Chinese remainder theorem.
   The bound is proven, so nothing is guessed from the residues. During a
   pass, a table that comes out constant becomes a number: in a Bayesian
   network this removes each table as soon as its child is summed out.

## Declines

- no weighted private gate output with two or more inputs (the cost is then
  the two passes of step 1): a weighted unit or equivalence alone is left to
  Arjun and the other routes;
- a clause with the same variable twice, or an empty clause;
- a factor or an intermediate table of more than 2^27 cells, or more than
  2^27 cells alive at once (1 GiB of residues);
- the passes cannot fit, known before the tables are built: the assignments
  of the domains alone ask for `bits / 61` primes, and a pass has a step for
  every domain (so about 128,000 Boolean domains are the most that can fit);
- the cells of the tables, plus the cell operations of the first pass times
  the number of primes, exceed `--factorwork` (default 2^28 table cells, a
  second or two; 0 turns the route off). With a larger limit the route is
  slower than the search on inputs that the search solves in seconds;
- steps 1 and 2 are a few passes over the clauses and have their own
  allowance of 64 units per literal, so a large input is never declined for
  its size;
- the total is zero: whether the CNF is satisfiable is then left to the
  normal pipeline.

`--verb 2` prints the reason and what was found: gates, domains, exactly-one
groups, tables, primes, the cell operations of one pass and the widest joint
table as powers of two.

## Checks

`tests/factor.cpp` (CTest `factor`) compares the route with the sum over all
assignments on random CNFs with private and non-private gates, complete and
incomplete groups, units, zero and negative weights, weights that need several
primes, a projection, and renamed and negated variables; it also counts small
networks of tables against the sum over their node assignments.
`scripts/fuzz_factor.py` does the same through the command line.
