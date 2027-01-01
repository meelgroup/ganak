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
| `--tdminfill 8`: randomized min-fill orders as extra TD candidates, used when 12% narrower | local, #168 corpus, see BRANCHING_NOTES | narrower TD on 32 of 150 inputs, 18 by 4% or more; +1 solve of 12 unsolved run, x47 and x2.8 fewer decisions on 2 solved; without a gate one solved input timed out; with a 4% gate 3 of 300 controls x1.6-2.3 slower, hence 12% | default |
| `--tiebreak`: break exactly equal scores by a static key | `out-ganak-mccomp2324-3055089-*` | 1226-1229 for all keys incl. hash/highest-var controls | removed: the order among equal scores does not matter |

## Restarts

Restarts lose: a new top order makes the counted work unreusable (top components are
unique). Luby restarts: 51 -> 43 solved on a test set, x1.87 decisions, even keeping the
cache. What paid was the backjump cache pollution fix, `--bjdefer 1` (default), x0.90
decisions. `--restart 1` now only restarts when a progress estimate says hopeless.
Details: `RESTART_NOTES.md`.

## Counting inside branches that have no model (`--satguide`, 2026-12-26)

New stat `count dec K/in UNSAT branch %`: the share of counting decisions made inside a
branch that later turns out to have no model (components counted and cached there are
thrown away). On most inputs it is under 15%, on some it is most of the search: 86%
(d4565c38 of the 3,160-input corpus), 91-98% on projected inputs whose non-projected part
is hard (06b96391, 082a2e43, c33f2297, e4173d52).

`--satguide`: before a freshly opened branch is counted, the counter's own SAT search
(the one of the leaf SAT calls) looks for a model of the branch's component. None: the
conflict is resolved as usual, before any counting. A model: its values are the polarities
below, so left branches follow it unchecked and the leaf SAT calls there are conflict-free.
The count cannot change (only ordinary learnt clauses and polarities).

* Always on (`--satguide 2`): one check per branch costs 2-20 SAT decisions; on inputs with
  few UNSAT branches that is x1.3-2 time (53cb665b 27 -> 53 s, d87327b1 130 -> 214 s).
* While it pays (`--satguide 1`, default): off, the share above is measured per 4096
  counting decisions; at >= 50% the check goes on for 8 windows (doubling each time it is
  confirmed, max 1024), then off for one window to measure again; mostly out of budget
  (2000 conflicts per check) -> off for 16, 32, ... windows. Only counters decide.
  Local, 1 thread, same counts everywhere, post-Arjun CNFs, seconds off -> on:
  e4173d52 257 -> 34, c33f2297 135 -> 41, 082a2e43 316 -> 163, 06b96391 29 -> 13,
  43369a9e 18 -> 12, efa884fd 39 -> 23, d4565c38 79 -> 48 (decisions 642K -> 129K counting);
  58b88262 (32%: never on) 101 -> 97. Five inputs under 15%: decisions and conflicts
  identical to develop.
* Inputs develop does not solve in 1 h (44-47M conflicts, 11-12M leaf SAT calls, 86-99% of
  them UNSAT), local, full pipeline: 448a7b25 516 s, 26045ac8 1158 s, 2c9d928e 1187 s,
  2c0022c0 1188 s, 59df0ece 1988 s (2-4M leaf SAT calls, 5% UNSAT). Same machine without
  the check: 448a7b25 unfinished after 3000 s of search (443 s with it). The same counts
  with `--satguide 2 --td 0`. Not solved in 1 h: 5cd86e35, 5d701e92, dd091a07.
* Server, 1 h, 845f0389 against its base c5445a80 (arms `satguard`, `devc5445`), all counts
  equal. Of 63 inputs develop's older run did not solve: 7 gained (448a7b25 717 s, 26045ac8
  1700, 2c0022c0 1849, 2c9d928e 1896, 01749cf7 2862, 59df0ece 3105, d236167a 3551), 4 more
  that the base solves near the limit get x0.54-0.76 (243cf1eb, 48c1bf5b, d84828b1,
  8a7a6642), 44 stay unsolved. 67 solved inputs side by side: where the check fires (38)
  18424 -> 16715 s, controls (29) identical. One loss: dcbd2be7 1337 -> 1816 s.
* dcbd2be7: 12.0M checks, 97% of them found a model (0.6 conflicts per check), decisions
  13.1M -> 82.5M. The decisions in UNSAT branches were not waste there: components counted
  in such a branch stay in the cache and are hit later. Over the 44 pairs of that run, the
  check gains where >= 7% of the checks find no model and gains nothing or loses below 5%
  (dcbd2be7 3.0%, d269c626 3.1%, 64d9c163 4.7%). Hence the back-off: an on phase with under
  5% UNSAT checks (`--satguideunsat`, after `--satguidemincalls` 2000 checks) switches the
  check off for 16, 32, ... windows. dcbd2be7 local, post-Arjun CNF: develop 1043 s, with the
  back-off 936 s, 13.96M decisions. The gains keep their decisions and conflicts exactly
  (448a7b25, 2c0022c0, the six short projected inputs); d84828b1 1939 -> 2087 s (4.89M vs
  5.10M conflicts; without the check unfinished after 2500 s).
* Tried for the near-limit and unsolved ones, no gain: conflict budget of a check 2000 /
  20000 / 200000 on d236167a: 34.5M / 38.1M / 33.9M conflicts, 2554 / 2846 / 2486 s;
  `--satrstmult 100|1000`, `--satrst 0`, `--rdbclstarget 40000`, `--rdbeveryn 30000`,
  `--lbd 3` on 082a2e43: all within 6% of the default's 3.19M conflicts; switching on at 20%
  or 30% instead of 50% on 58b88262: 94 / 107 s vs 96 s without the check.
* A switch on work instead of decisions (waste = work in UNSAT branches + work of the
  checks, on when the useful share is higher with the check): rejected. Where nearly all
  work is waste either way (d236167a 99.9%) both shares are noise, and it switched the
  check off on an input the check solves.
* 09a7f321 (2063 vs 1784 s): 0 counting decisions in both arms, the whole time is Arjun,
  which the change does not touch (see "Arjun time" above).
* Dropped on the way: CryptoMiniSat or the sspp oracle as the checker (0.5-0.9 ms per call,
  slower than the counter's own SAT search), plain enumeration of projected models with
  blocking clauses (16K models in 115 s where the count is in the millions), giving hard
  leaf SAT calls to CryptoMiniSat (slower than the internal search), and switching by
  progress per work unit (biased towards the check).
* 8 unsolved inputs (7a158258, 29eb0e72 and their weighted twins, ...) are plain SAT-hard:
  CryptoMiniSat needs ~30 s per model of the non-projected part. Nothing here helps them.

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
