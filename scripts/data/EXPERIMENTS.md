# Past experiments

What was tried in ganak, what the data said, and what was decided. Check here before
re-trying an idea. Runs are cluster log dirs in `build/data`
(`out-ganak-mccomp2324-<run>-<config>`; what each one ran: `LOGDIRS.md`; DB columns:
`DB_SCHEMA.md`). Longer write-ups:
`BRANCHING_NOTES.md` (branching, TD, hyper-cut, tie-breaking), `RESTART_NOTES.md`.

## Reading results

* **Noise.** Two runs of the same binary differ by ~3% per instance and by up to +-4
  solves on the 1600-instance set (`out-ganak-mccomp2324-2357294-1` vs `out-ganak-mccomp2324-2362983-0`: identical conflicts and
  decisions on all 1201 common instances, 1206 vs 1202 solved). Instances that solve in
  the last few % of the timeout flip either way. Before blaming code, check that the
  deterministic counters (decisions, conflicts, propagations) moved.
* **Presentation.** `--shufflevars 1` alone: 3 solves apart, counting-time geomean 1.039;
  one formula can take 31 s or >120 s depending on var numbering. A counting-time geomean
  gap under ~5% is noise.
* **Arjun time** is near-deterministic in CPU work but not in wall time on the cluster:
  identical runs of Arjun-heavy instances varied 2058-3060 s (mc2024_track3_069, run
  `out-ganak-mccomp2324-3055089-*`). Near-timeout flips can come from Arjun alone.
* **Node speed** differs by config within one run (2-5% on identical searches).
* **GMP.** A static binary links `/usr/local/lib/libgmp.a`; GMP configured for an older
  CPU made mode 1 18-34% slower in instructions (mpq gcd is ~45% of mode 1 time). Run
  `out-ganak-mccomp2324-3033240-*` used such a binary: compare its configs only with each other.
* For local A/Bs use `perf stat -e instructions:u` (immune to parallel load) and pick
  instances whose Arjun + TD time is a small part of the run.

## Where the time goes

Measured 2026-09 with perf on counting-dominated instances: `CompAnalyzer::record_comp`
35-50% (hottest line: `clause_unvisited_in_sup_comp`), `propagate` 6-20%,
`record_remaining_comps_for` 10-17%. After Arjun and cubing the components are tiny
(250-1100 clause IDs), so the hot data is L1-resident: the hot line is load latency, not
cache misses. Measured and rejected: prefetching in `record_comp` / `propagate` (+8%),
32-bit stamps, reusing the cache-probe object, building comps from sorted touched lists.
On mid-range instances Arjun/CMS and FlowCutter often take 80%+ of the time.

2026-12, `record_comp` on analysis-heavy instances: up to 91% of the scanned clause entries are
clauses satisfied already (track1_177 of 2024). `CompAnalyzer::drop_dead` drops them when they are
most of a list: cycles -17% (track1_177), -12% (track3_146 of 2023), the other three +-3% (noise);
local single runs, not yet on the cluster. Rejected: dropping them from every list (+8% on
track1_087 of 2023), a branch-free scan that first collects the live entries (+10%, fewer
mispredictions but more instructions).

## Branching

| idea | runs | result | decision |
|---|---|---|---|
| TD-guided branching knobs (`--tdsepwpct`, `--freqscorediv`, ...) | see BRANCHING_NOTES | local optimum inside the TD regime | leverage is in when to trust the TD and which TD |
| `--tdflatpct 50`, `--tddensepct 100` | `out-ganak-mccomp2324-2366186-*` | -17% time where it fires; x0.90 on 98 changed | default |
| `--tdnewcentroid` | `out-ganak-mccomp2324-2366186-*` | x1.042 time | removed |
| `--cutvars`: bonus for articulation vars | `out-ganak-mccomp2324-2362983-*` | analysis costs 1.30x, -16; bonus only helps with a guiding TD (+3/-0), hurts without (+1/-9) | removed; if revisited: static, from the comp's own clause list, gated on `td_weight > 0` |
| `--tdlook`: TD lookahead per candidate var | never ran | rebuilt the primal graph of the whole formula per probe, overwrote the global TD | removed 2026-12 |
| hyper-cut `--hc 2` (KaHyPar nested dissection when the TD does not guide) | `out-ganak-mccomp2324-3033240-*` | depth 2: +3/-0; depth 4/8: +3/-2 | default, depth 2 |
| `--hc 4` (HC also on top of a guiding TD) | `out-ganak-mccomp2324-3033240-*` | 1195 vs 1223, x1.35 time | kept as an option, not default |
| `--hcrecut`: re-cut flat components during the search | `out-ganak-mccomp2324-3035917-*` | 264 vs 263 in all 7 configs (noise); decides <= 2.3% of decisions | removed |
| `--tiebreak`: break exactly equal scores by a static key | `out-ganak-mccomp2324-3055089-*` | 1226-1229 for all keys incl. hash/highest-var controls | removed: the order among equal scores does not matter |

## Restarts

Restarts lose: a new top order makes the counted work unreusable (top components are
unique). Luby restarts: 51 -> 43 solved on a test set, x1.87 decisions, even keeping the
cache. What paid was the backjump cache pollution fix, `--bjdefer 1` (default), x0.90
decisions. `--restart 1` now only restarts when a progress estimate says hopeless.
Details: `RESTART_NOTES.md`.

## Component cache

`9829f337` halved bytes per entry (~111 -> ~46 B). Run `out-ganak-mccomp2324-2872197-*`: 1218 -> 1219, memory
1519 -> 1357 MB, -7% time on cache-filling instances. Timeouts are not cache-limited:
don't expect more solves from cache-memory work.

Eviction order (local, 2026-12-25, `--prob 0`, one thread; no cluster run yet). The old
default (`--lru 0`) evicted the most recently used half, so the oldest half stayed for good.
Measured with a ghost table of evicted entries on 32 inputs: 27% of the evicted entries
that never had a hit are needed again (median over inputs), 51% of those that had one;
entries that took 4096+ stores to count are needed again 17% of the time, each at the price
of thousands of stores. `--lru 2` (new default): least recently used first, an entry counts
as used later by 1/16 of the cache per bit of its cost in stores and by 1/4 of the cache per
hit. Cache stores to finish, 8 inputs solved in 40-150 s with the cache cut to 1/8 of what
they fill: `--lru 1` x0.67-0.97 of `--lru 0` (one thrashing input x0.95), `--lru 2`
x0.49-0.94 (the thrashing input x0.56). 25% more cache with `--lru 0`: x0.92-1.00, so the
order matters more than the bytes per entry. Hit rates do not show eviction: on 323 inputs
that evict, the rate is the same before the first eviction and after (lost entries come
back as ordinary misses). Evicting 25% per pass instead of 50%, and a penalty for big
entries: no gain. Runs that never fill the cache are unchanged.

## Counting components without branching

* **Table counters** (`--frontierstates`, `--groupedsweep`), runs `out-ganak-mccomp2324-2893602-*`, `out-ganak-mccomp2324-2916601-*`:
  unweighted +2 solves, geomean 0.14 where the sweep is >= 20% of the run (small random
  3/4-SAT, 75-100 vars, width ~55), neutral elsewhere. Weighted needs the work-counter
  cost model: without it the field recount loses (`out-ganak-mccomp2324-2963257-*`: 625-633 vs 637), with it
  (`out-ganak-mccomp2324-2971543-*`) margin 2 is the default, 638.
* **BuDDy** (`--buddy`), run `out-ganak-mccomp2324-2939082-*`: 1223 solved in every cost model. Branching plus the
  cache costs 1-50 us per small component, BuDDy 3-30x more; it wins only on
  binary-heavy long-clause families (2024_track1_069). FORCE order >> min-degree.
  Dropped: complement edges, a big persistent table, CUDD-style early termination,
  per-call sifting, `--buddyglobal`, a cut-width gate.
* **Graph colorings** (`--colorcnt`, 9ceabc4b): 19 track1 inputs recognized; 3 new
  solves (2024_track1_112/115/117). 2023_160/168/187 need a better algorithm, not budget.
* **Pendant elimination** (cut off thin TD subtrees behind small adhesions), 2026-11:
  on 16 instances no piece >= 20 vars sits behind a small adhesion. Dropped.

## Simplification during the search

* **Dynamic BCE** (`--bce 1`), run `out-ganak-mccomp2324-2799164-*`: 1220 vs 1210, PAR2 1899 vs 1951. Default.
  The occurrence limit is irrelevant.
* **Vivification**, runs `out-ganak-mccomp2324-2887638-*`, `out-ganak-mccomp2324-2890750-*`: every variant within noise; `--vivifinst`
  and `--vivifimpl` removed, `--vivifsubs 1` stays.
* **Cover drop** (drop / replace existential components), runs `out-ganak-mccomp2324-2634304-*`, `out-ganak-mccomp2324-2638326-*`: fires on
  ~220-250 of 1600, +1..+4 there. Replacing components whose Y are gate-defined slows
  ganak up to 40x (gate vars are good decisions), hence the gate-defined skip.
* **Symmetries** (branch `ganak-symm`, `--symm`): no solve gains; Arjun destroys the
  rows, and keeping them made everything x1.41 slower. Dropped.

## Small things (local A/Bs, 2026-11-21)

Kept: StackLevel count reuse, `-fno-semantic-interposition`, cached `weighted()`
(instructions x0.98). Dead ends: a linear scan before the heap in SAT mode, flipping the
last projected decision in the left branch's model, `--arjunoraclemult 0.3`, chrono
backtracking in backward, FlowCutter early stop, brute-forcing tiny components.

## Preprocessing (Arjun / CadiBack, measured through ganak)

* **BVE clause tie-breaks** (mc2024_track3_182, 2026-10): one tie-break in one BVE call
  decides a 372 s solve vs a timeout. Random, min/max-var, lexicographic and
  occurrence-based tie-breaks all failed across instances; `--bvetieminocc 1` (run
  `out-ganak-mccomp2324-2535065-*`) 1196 vs 1202.
* **CadiBack**: a fixed bug where CaDiCaL's `compact` unmapped BVE-eliminated
  candidates. The ~58 timeouts that end inside CadiBack are hard SAT calls (random
  3-SAT at the threshold, pigeonhole-like), not a bug; of its strategies only
  `set_phase` helped. Never cap the backbone: find the real regression.
* **Cheaper CMS oracle** (bitset solution cache, `get_clause_query` export fix), run
  `out-ganak-mccomp2324-3079065-0` vs `out-ganak-mccomp2324-3055089-0`: 1229 vs 1227,
  PAR2 1809 vs 1823; on the 1226 solved by both Arjun time x0.931, total x0.928, all
  counts equal. The `oracle-sparsify-unsat` CMS branch is not in this run.
* **`--arjunoracleskipbins 1`** (oracle vivify skips binary clauses), run
  `out-ganak-mccomp2324-3079065-1`: 1228, PAR2 1815, time x1.009: no gain. Oracle vivify
  is budget-bound, so the budget goes to longer clauses instead (`oracle-vivif-veryfast`
  1819 s vs 1812 s in total). The +/-1-2 solved are downstream luck, e.g.
  mc2024_track3_094: a different CNF, cover-drop gives up, extend times out.
  Option removed.
* **Oracle sparsify: eager keep, model seeding, triggered pre-pass** (CMS
  `oracle-sparsify-unsat`, merged), run `out-ganak-mccomp2324-3088014-0` vs
  `out-ganak-mccomp2324-3079065-0`: 1230 vs 1229, PAR2 1795 vs 1809; on the 1228 solved by
  both Arjun x0.915, total x0.933, all counts equal. But the counting part is also x0.949
  with no change there, so part of it is node speed. Sparsify time in total did not drop
  (25.1K s -> 26.8K s): instances under 10 s and the >300 s ones got faster (x0.04-x0.3
  on several), 10-300 s ones x1.14, with 158 slower vs 131 faster. Cause: model seeding's
  work (`rot-work`) is not charged to the oracle budget; on big CNFs where sparsify is
  budget-bound it grew ~10x (mc2024_track1_176, 387K cls: 3.9G -> 40.7G, 42 s -> 180 s,
  same oracle work, same result). To fix: charge rot-work to the budget.
* **Definition completion** (`--defcomplete`, `src/defcomplete.hpp`, 2026-12-26, local
  A/B only so far, one thread, times noisy): one-sided (Plaisted-Greenbaum, totalizer)
  auxiliaries of a projected formula get their missing direction (Clark completion of
  acyclic single-head rules), which keeps the projected count and makes them functions
  of the projection, so they join the optional sampling set instead of being eliminated.
  Without it Arjun turns one big pseudo-Boolean constraint into a clique over the
  projection (knapsack: 23 vars / 43.7K clauses, no TD; with it 75 vars / 349 clauses,
  tw 19-24). Results, counts equal everywhere (73 solved inputs compared):
  one knapsack pwmc input that times out at 3600 s is counted in 9-18 s (tw 18-20, 3K
  decisions); 14 solved knapsack inputs 522 s -> 239 s in total (best 105 s -> 3.4 s,
  worst 12.7 s -> 23.6 s); 3 random-graph-coloring 32 s -> 0.8 s; 5 auction 76 s -> 102 s
  (one 10.7 s -> 37 s). Unsolved knapsack inputs with hundreds of projection variables
  get tw 270-1160 and stay unsolved. Gates, each from a measured loss: one connected
  group of the completed variables must touch the whole projection (first 50%; else the
  baseline TD is fine and the completed one is worse: auction tw 37 -> 319); completed
  >= 2x projection variables; new variables <= 1.5x completed (algebra-structures has
  DNF-like definitions, 2-7 new variables each: x1.5-x4 slower, one 100 s -> 405 s).
  Cover-drop is off when it applies (it would re-eliminate the completed variables).
  First server run (139 inputs where the gate fires, 3600 s, against older develop): +1
  (the knapsack pwmc input, 14 s), -2 (auction 1229 s and knapsack 863 s -> timeout),
  two auction inputs x3-x6 slower; 0 count differences in 84 pairs. All four keep
  thousands of completed variables after Arjun (optional/sampling 64-198, vars about as
  many as without completion), and counting over them costs 3-30x the decisions; the
  wins have a ratio <= 13 and a formula several times smaller. Keeping the completion
  clauses but not the optional variables is also slower (3x fewer decisions/s). Hence
  `--defcompletemaxopt`: if the optional set is more than that many times the sampling set after
  preprocessing, preprocessing starts again from the formula without completion. That
  wastes the first pass (locally 150-1130 s on the four) but the count then runs as on
  develop: the two losses are solved again (971 s vs 686 s off; auction 767 s vs 383 s
  off instead of 2177 s on the server). The algebra-structures and nn-verification
  differences of that run are not from this change (completion declined, resp. base).
  Against the real base (c5445a80, same list) the first run also lost a knapsack input
  that develop solves in 2630 s (ratio 6.1; 22.9M decisions at the timeout vs 18.7M).
  Decisions drop clearly only up to ratio 4.8 (x4 or more fewer); at 7.6 and 12.9 they
  are x0.74 (the time gain there is preprocessing), so the default is now 5, not 20.
  Second server run (threshold 5, 91 inputs, vs c5445a80): +1, -0, 0 count differences
  in 45 pairs; solved knapsack 5976 -> 4337 s, but solved auction 4558 -> 6900 s: the
  rejected first pass (345 -> 628 s, 1051 -> 1916 s, 1347 -> 2018 s). Hence
  `--defcompleteprobe 30`: after the minimization, one Puura pass without oracle and
  backbone on a copy; more than 30x the sampling set of variables left -> start again
  now. In the first run's logs that count is 57-436x for the solved auction inputs and
  the lost knapsack one (rejected after 18-240 s instead of 75-1096 s), <= 21x for the
  kept inputs except one (64x, x3 faster with completion, now at develop's time), and
  24x for the input lost at ratio 6.1, which the test after preprocessing still catches.
  Locally: auction 251 s (was 767 s with the late test alone), knapsack 413 s (was 972 s).
  Third server run (probe 30, 50 inputs): +1, -0; solved auction 4558 -> 5424 s (was
  6900 s), but solved knapsack 5976 -> 5222 s (was 4337 s): the probe repeats the first
  iteration on kept inputs and rejects one that was x3 faster. Then seen in the first
  run's data: on every auction input that got slower or was lost the completed group
  touches only 55-93% of the projection, on every faster knapsack input but one (80%,
  104 -> 23 s) all of it. So `--defcompletejoin` is now 100 (was 50) and the probe is off
  (`--defcompleteprobe 0`): of the 24 auction inputs only one trivial one (5 s) is still
  completed, the others run as on develop from the start.
  With #187 (polarity counter, runs before Arjun on the same shape, unweighted only)
  merged locally both work: #187 counts the pmc inputs first, this applies to what it
  declines and to pwmc.
  Fuzzer `scripts/fuzz_defcomplete.py` also checks on the `--arjundebugcnf` dump that
  every optional sampling variable is a function of the sampling set: comparing counts
  alone did not catch a mutant without the acyclicity check.
