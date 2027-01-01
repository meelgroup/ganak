# Counting a projection through what it leaves out

For a projected count that is close to `2^|show|`, the search has to visit
nearly every assignment of the shown variables, while the assignments with
**no** extension to a model are few and often lie in a few cubes. This route
counts those instead:

    count = 2^n - #(assignments of the support with no extension)

`n` is the size of the show set that Arjun's preprocessing leaves: its
independent support. `main.cpp` calls the route after all of Arjun's steps
(`standalone_elim_to_file`), so it only sees what Arjun's own fullness test,
cover-drop, could not settle within its budget; on inputs where cover-drop
settles the projection in a second, the route would only repeat it, slower.

## Steps

1. **Gate.** Unweighted, mode 0, a strict non-empty show set, at least one
   hidden variable. With at most log2(64) = 6 visible variables, all their
   assignments are tried, one SAT call each, and counted; that is the end.
   Otherwise 64 random assignments of the support are tried with a SAT
   call each. If some have no extension, each visible variable that the other
   visible ones define is hidden (Padoa: two copies of the clauses that agree
   on the others cannot differ on it; each call capped at
   work / (4 · |support| + 4)); Arjun's support search leaves such variables
   when its own budget runs out, depending on the order of the variables, and
   each one halves the assignments that extend. The route declines if more
   than half of the samples (drawn again after hiding) have no extension.
2. **Functions.** Arjun's synthesis gives each hidden variable a function of
   the support (`standalone_get_simplified_cnf`, `standalone_autarky`,
   `standalone_extend_synth`, `standalone_backward_round_synth`, then
   `standalone_cover` with `cover_ticks` and `standalone_cegr` with `repairs`).
   No function for some hidden variable: decline.
3. **Two SAT solvers.** `extend` holds the clauses `F`. `miss` holds the
   Tseitin encoding of the functions and "some clause of `F` is false under
   them". A model of `miss` is an assignment `x` of the support that the
   functions do not extend.
4. **Cover loop.** `x` is refuted against `F` itself (`extend` with `x` as
   assumptions), and the core is shrunk by deletion to a cube that is minimal:
   no literal can be dropped. The cube is blocked in `miss`. If `extend` finds
   a model for `x`, the functions were wrong and the route declines. Literals
   of the first cube that every model of `miss` has (`common`) become units;
   they are not part of the cubes.
5. **End.** `miss` without a model proves that every assignment outside the
   cubes extends. So the functions are only a guide: a wrong function makes
   the route decline, never count wrongly.
   - no cube: the count is `2^n`;
   - an empty cube: `2^n - 2^(n - |common|)`;
   - otherwise the CNF is replaced by one clause per cube over the support
     without the common variables, all of them shown, and the ordinary counter
     runs on it without Arjun (the clauses are prime). `main.cpp` adds
     `2^n - 2^(n - |common|)` to its count.

## Work and declining

One unit of work is a propagation of a SAT call, plus one per assumption and
one per 64 literals of the cover. `--complementwork` (default 4,000,000,000,
0 = off) also charges copies, synthesis reservations and encoding. SAT calls get conflict limits from what is
left. A call may overshoot, in which case the route declines immediately.
Arjun has no global interrupt for synthesis. The route caps input volume,
reserves work before each phase and limits interpolation per variable,
cover ticks and repair count. No clock is read.

A cover with many cubes is hopeless long before the allowance is used. When
the number of cubes reaches a power of two (from 64), random assignments with
no extension are drawn inside the cube that all cubes so far share, and the
share of them that the cubes cover is extrapolated linearly against the work
spent. If the line ends beyond the allowance, the route declines
(`cover too large`). With fewer than 16 such samples there is nothing to
measure and only the work limit stops the loop.

On decline the CNF is untouched and Arjun's preprocessing goes on as without
the route. `--verb 2` prints the reason.

## Checking

`--complementcert FILE` writes Arjun's multiplier, the support, the common
literals and the cubes, and the CNF after Arjun that they are about to
`FILE.cnf`.
`scripts/check_complement.py` re-checks a count from that file with separate
tools: the support and the show set define each other (one SAT call on two
copies), no model lies in a cube (one SAT call), every other assignment
extends (`arjun --synth` functions as witnesses, encoded in Python, one SAT
call), and the arithmetic, with any exact counter for the cover.

Fuzzer: `scripts/fuzz_complement.py --num 500` (brute force on small gate
networks and random CNFs, the other root counters off, in 30 % of the runs
without Arjun's support search; the cover file is checked against brute
force too). Lit tests:
`tests/cnf-files/complement_{cover,full,common}.cnf`.

## Limits

- The cover is flat: its size is at least (share of assignments with no
  extension) x 2^(length of the shortest cube). Inputs whose cubes are long
  (25 literals and more) need millions of cubes and fall back on the limit.
- Arjun's functions are needed for every hidden variable. Inputs where its
  library calls used here leave variables open are declined.
