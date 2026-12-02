# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

Ganak is a high-performance exact model counter. It counts the number of
satisfying assignments of a CNF formula, supporting multiple algebraic fields
(integers, rationals, complex, modular arithmetic, polynomials over finite
fields).

## Notes about the code
* Never use `check_count_norestart_cms` or `check_count_norestart` in normal code,
  only in `CHECK_COUNT_DO` (i.e. `CHECK_COUNT` defined) code

## Building
Always disable ccache and build the `ganak` target:

```
CCACHE_DISABLE=1 cmake --build build --target ganak -j8 2>&1 | tail -20
```

The build directory is `build/`. Go to that directory, and run:

```
./build_norm.sh
```

Common build options:
- `-DCMAKE_BUILD_TYPE=Debug` — debug symbols, assertions enabled
- `-DSANITIZE=ON` — enable Clang sanitizers
- `-DBUILD_SHARED_LIBS=OFF` — static binary

## Fuzzing (DO THIS AFTER EVERY CHANGE)

Ganak MUST be fuzzed after every change. A wrong count is a silent, severe bug,
and the fuzzers are the main line of defence. Build the binary first — note the
*executable* target is `ganak-bin` (output `build/ganak`); the `ganak` target
only builds the library:

```
CCACHE_DISABLE=1 cmake --build build --target ganak-bin -j4 2>&1 | tail -20
```

### 1. count_fuzzer (`../count_fuzzer`) — the primary fuzzer

Lives at `../count_fuzzer` (a sibling of this repo). Git remote:
`git@github.com:meelgroup/count_fuzzer.git` (`meelgroup/count_fuzzer`). It is a
crude, Ganak/ApproxMC-specific fork of
[SharpVelvet](https://github.com/meelgroup/SharpVelvet).

How it works: it builds random CNF instances with the generators in
`generators/` (build them once: `cd generators && g++ cnf-fuzz-biere.c -o
biere-fuzz`), runs `../ganak/build/ganak` on each with a wide variety of option
combinations (cache on/off, restarts, td, arjun, threads, polarity, modes,
weights, projection, complex, ...), and checks the result. For exact counting it
cross-checks the count against a trusted oracle / alternate configs; it also
catches crashes, assertion failures, OOM, and timeouts.

```
cd ../count_fuzzer
./fuzz.py --only 20              # quick sanity check after a build
./fuzz.py --only 200             # thorough
./fuzz.py --unweighted           # only unweighted
./fuzz.py --weighted             # only weighted
./fuzz.py --proj | --unproj      # projected / unprojected only
./fuzz.py --threads K            # fuzz with --threads K passed to ganak
./fuzz.py -t T                   # per-instance timeout (default 4s)
./fuzz.py --valgrind P           # P% of ganak runs under valgrind (default 1); any error fails
./fuzz.py                        # non-stop: EVERYTHING (cpx, proj, weighted, ...)
```

`fuzz_session_ganak.sh` runs a longer pre-canned session.

If `build/ganak --version` says `BuDDy: enabled` (configure with `-DBUDDY=ON`),
fuzz.py adds `--buddy 1` with random `--buddymaxcls`/`--buddymaxnodes` to half
the runs.

### BuDDy fuzzer (after EVERY significant change, like count_fuzzer)

Run it for a short while after every significant change, next to count_fuzzer,
and always after touching `src/buddy-2.4/` or ganak's `--buddy` code:

```
CCACHE_DISABLE=1 cmake --build build --target buddy-fuzz -j16
seq 1 16 | xargs -P16 -I{} sh -c './build/buddy-fuzz --num 2000 --seed {} | tail -1'
```

`src/buddy_fuzz.cpp` drives our BuDDy fork exactly as `buddy_count` does
(`bdd_clause`, AND, `bdd_appex` early quantification, local and global levels,
var-count growth, node caps and op-miss caps (`--buddymaxwork`) that force give-ups and then resume the failed op,
caches down to size 1, init/done cycles, sibling instances sharing clauses).
Every BDD is checked by scalable means only, never by enumeration: each clause
holds on it (BDD ops), and `bdd_satcount_i64`, `_rank`, the count over all
vars and the weighted walk mod p equal `build/ganak`'s counts of the same CNF
(`--arjun 0`, BuDDy, vivification, BCE and the special counters off; `--ganak
PATH` for another binary); also canonicity vs another clause order and vs
`bdd_exist`. Kept BDDs are rechecked later and no node may leak. It needs no
`-DBUDDY=ON`. ctest runs `--num 500 --seed 1`. A failure prints the seed and
the CNF with its levels.

### Vivification fuzzer (after touching vivification / watches / backtracking)

`scripts/fuzz_vivif.py --num 300` runs `build-vivif/ganak` (configured with
`-DCMAKE_CXX_FLAGS="-DCHECK_VIVIF -DSLOW_DEBUG"`) with vivification forced at
nearly every conflict on random CNFs, and compares counts with
`build/ganak --vivif 0`. Failures land in `fuzz-vivif-out/`.

### Graph-coloring fuzzer (after touching `src/color_count.hpp`)

`--colorcnt` (on by default) counts the colorings directly when the whole
unweighted, unprojected input is a bit-plane or one-hot graph-coloring
encoding. count_fuzzer never generates those, so use `scripts/fuzz_color.py
--num 300`: random graphs in both encodings, some mutated so they must not be
recognized, random `--colornodes`/`--colordomnodes` budgets, checked against
`--colorcnt 0`. Failures land in `fuzz-color-out/`.

### Placement fuzzer (after touching `src/placement_count.hpp`)

`--placementcnt` (on by default) counts the models directly when the whole
unweighted, unprojected input is a labeled exact cover: Sudokus of any box
shape, Latin squares, diagonal and irregular-region variants. count_fuzzer never
generates those, so use `scripts/fuzz_placement.py --num 300`: random puzzles in
the pairwise and the capacity encoding, with clues, excluded values, renamed
variables, mutations, and random `--placementbudget`/`--placementdomain`
budgets, checked against `--placementcnt 0`. Failures land in
`fuzz-placement-out/`.

### Table-counter fuzzer (after touching `src/frontier*.hpp`, `src/grouped_sweep.hpp`, `src/selector_*.hpp` or `Counter::try_sweep`)

`--frontierstates N` counts residual components of at most 62 independent
vars with bounded table methods, and `--groupedsweep 1` counts the whole
input (and wide residuals) by a sweep over equal-scope clause groups or
selector blocks. Both are on by default (`--frontierstates 8192 --groupedsweep 1`). Weighted comps
are recounted in the field, at 20-200x the cost per op, so a cost model
measures per size bucket the table's and branching's deterministic work and
sends a comp to the table only if that is `--frontiercostmargin` (2) times cheaper: without it, run 2963257 lost 4-14
solves on track2/4. `scripts/fuzz_sweep.py --num 1000`
generates CNFs shaped for each method (small k-CNFs, binary-heavy residuals,
banded clause groups, selector blocks, some projected, modes 0/1/2/4/5, some
weighted), runs random budgets
with and without Arjun, and checks against `--frontierstates 0 --groupedsweep 0`.
It prints how often each method fired. Failures land in `fuzz-sweep-out/`.

### ganak-model fuzzer (after touching `src/gmodel_*` or the web page's model tab)

`scripts/fuzz_gmodel.py --num 500` builds random models (its own syntax trees,
printed as `.gm`), and checks against brute-force enumeration with exact
fractions: `ganak-model --solve`, the page's route (`ganak --compile` + `bdnnf
count`/`lits`), and mangled
input (must give errors, never crash). Failures land in `fuzz-gmodel-out/`.
Uses `build/ganak-model`, `build/ganak`, `build/bdnnf`.

### 2. d-DNNF compilation (`--compile`)

count_fuzzer checks it with `--bdnnf PERC` (default 20% of tests; `--bdnnf 100`
for all; `--compile` for all, skipping the other counters so it runs several
times more compile tests per minute): it compiles with ganak, then checks the circuit
with scalable C++ tools only — `bdnnf verify --cnf F' --cnf F` (format + every
claimed property, streamed, and every circuit model satisfies every clause,
exactly; F' is the CNF the circuit is compiled from, written by `ganak
--arjundebugcnf FILE` in the input's numbering; clauses of F with a defined var
are skipped, 1 in 10 compiles checks them with `--compilecheckthorough`: Arjun's
definitions against F and the projection-defined vars by Padoa, by SAT calls), `bdnnf count` and `bdnnf sample` (the weighted/projected count, N sampled models
checked against the clauses, `--assume` conditioning on random literals, and the
count under fresh random weights), all against ganak; `bdnnf lits`/`core`/`batch`/`atomic`/`opt`
against `bdnnf count --assume`/`opt --assume`, `bdnnf twise` (uncovered tuples
must be UNSAT), `bdnnf stream` against separate runs, `bdnnf enum` for distinct models, as many as counted. `tests/bdnnf.py` is an
independent Python cross-check, run only on small files. Use `--big` (bigger
CNFs, 5x timeout) for large circuits. Minimize a failure with
`./minim_bdnnf.py file.cnf [--check verify|count|sample|structural|weights]`.
`bdnnf compact` has its own fuzzer, `build/bdnnf-compact-fuzz [--num N]`
(target `bdnnf-compact-fuzz`): random d-DNNFs full of dead and duplicate
nodes; checks per-node values under random weights, scopes, no leftover
duplicates, idempotence, and `bdnnf verify` on input and output. count_fuzzer
also compacts the compiled circuit in half its BDNNF checks and runs all the
other checks on the result.
`./ddnnife_diff.py --num 500` compares `bdnnf` with ddnnife (built in
`../ddnnife` with `cargo build --release -p ddnnife_cli`, nightly cargo).
`scripts/bench_bdnnf.py` (about 6 min) compiles a few competition CNFs (full
ones for most queries, shrunk ones for 2-wise) and compares every `bdnnf`
query with ddnnife's: times, memory, agreement, t-wise sample sizes.
d4 (the d-DNNF compiler, for comparisons) is in `../d4-mccomp2026`: build with
`cd c++/compiler && ./build.sh -j`, then
`c++/compiler/build/compiler -i in.cnf --compiler.dump-file=out.nnf` writes a
d4 `.nnf` that ddnnife reads with `-t <nvars>`.

`ganak --compile out.bdnnf in.cnf` writes a faithful d-DNNF (`spec-bdnnf.md`).
Building with `SLOW_DEBUG` (or `--compilecheck 1`) checks every node at emission:
decomposability, arc literals vs the child, smoothness of unprojected ORs, that
every arc, SAT witness and the root covers every var of its comp, and each
level's count against ganak's.

## Running Tests
```
cd build && ctest -V
```

Tests use LLVM-lit and are in `tests/cnf-files/`. They check model counts
against known correct values.

To run a single test file:
```
cd build && lit tests/cnf-files/a.cnf
```

### d-DNNF compile tests

`ctest` also runs deterministic d-DNNF compile checks. They assert only
*semantic* invariants of the emitted circuit (count, sampled models,
properties) — never the byte-exact `.bdnnf` — so they
do not break when search heuristics reshape the circuit:
- `tests/cnf-files/ddnnf/*.cnf` — lit fixtures: `--compile`, then
  `bdnnf verify --cnf --expect-count N` (format, count, claimed properties,
  every model satisfies the CNF),
  `bdnnf sample --cnf` (sampled models satisfy the CNF), and `bdnnf dot`.
  All the tools stream
  the file, with one var bitset per node at most.

## Architecture

The counting pipeline flows through these layers:

1. **`main.cpp`** — CLI parsing, reads CNF via Arjun's `SimplifiedCNF`, runs
   Arjun simplification, then calls `setup_ganak()` + `Ganak::count()`
2. **`ganak.hpp/.cpp`** — Public API (pimpl idiom via `CDat`). Delegates to
   `OuterCounter`.
3. **`outer_counter.hpp/.cpp`** — Orchestrates single vs. multi-threaded
   counting. Creates one `Counter` per thread.
4. **`counter.hpp/.cpp`** — Core DPLL-based counting engine. Implements
   DPLL-based branching, unit propagation, clause learning, restarts, and
   component-based decomposition. The main loop is `outer_count()`.
5. **`comp_management.hpp/.cpp`** — Manages connected component decomposition.
   Contains `CompManager` (exactly one per `Counter`) which uses `CompAnalyzer`
   to detect independent sub-problems and `CompCache` to memoize sub-counts.
6. **`comp_cache.hpp`** — Hash-table cache mapping component fingerprints to
   their counts. Template on cache entry type. Controlled by `--cache 0` to
   disable.
7. **`comp_analyzer.hpp/.cpp`** — Detects connected components in the current
   partial assignment using variable/clause stamps.
8. **`comp_types/`** — Component representation types: `Comp` (live component),
   `CacheableComp` (stored in cache), `HashedComp`, `DifferencePackedComp`.
9. **`counter_config.hpp`** — `CounterConfiguration` struct: all tunable
   parameters (restarts, cache size, LBD cutoffs, vivification, probabilistic
   hashing, tree decomposition, etc.).
10. **`statistics.hpp/.cpp`** — `DataAndStatistics`: runtime stats collected
    throughout solving.
11. **`structures.hpp`** — Core data structures: `LitWatchList`,
    `DecisionLevel`, `TriValue` (true/false/undef), `LiteralIndexedVector`.

### ganak-model (`src/gmodel_*.cpp`, `spec-ganak-model.md`)
Probabilistic models to weighted projected CNF (full Tseitin, exact rational
weights, show set = random vars + names + query vars). `gmodel_parse.cpp` is
the parser, `gmodel_encode.cpp` the encoder and writers, `gmodel_main.cpp` the CLI with `--solve` (Ganak
API). Lit tests: `tests/cnf-files/gmodel/`.
The web page's model tab is `html/src/model.ts`.

### Field system
All arithmetic is polymorphic over `CMSat::Field` / `CMSat::FieldGen` (from
cryptominisat5). `FG = unique_ptr<FieldGen>`, `FF = unique_ptr<Field>`. Field
implementations are in:
- `ArjunNS::FComplex` / `ArjunNS::MPFComplex` (in arjun's `arjun.h`) — complex
  rationals / complex floats
- `mparity.hpp` — parity (mod 2) counting
- `mpoly.hpp` — polynomials over finite fields

### Counting modes (`--mode N`)
| Mode | Field | Notes |
|------|-------|-------|
| 0 | Integer (default) | Supports `--appmct` approximate fallback |
| 1 | Rational (GMP mpq) | Exact weighted counting |
| 2 | Complex rational | Weights specified as `a b` (real, imag) |
| 3 | Polynomial over finite field | Requires `--npolyvars N` |
| 4 | Parity (mod 2) | |
| 5 | Integer mod prime | Requires `--prime X` |
| 6 | Complex float (MPFR) | |

## Debug flags (in `src/common.hpp`)

These are compile-time `#define`s near the top of `src/common.hpp`, all
commented out by default. Uncomment the ones you need, then **rebuild**
(`CCACHE_DISABLE=1 cmake --build build --target ganak-bin -j4`). Each flag gates
a `*_DO(x)` macro (e.g. `SLOW_DEBUG_DO(...)`) that expands to the wrapped check
only when the flag is on, so they cost nothing in normal builds but get *very*
slow when enabled. Turn on the least expensive flag that catches your bug.

| Flag | Gates | What it does | Cost |
|------|-------|--------------|------|
| `VERBOSE_DEBUG` | `debug_print` / `VERBOSE_DEBUG_DO` | Prints a full trace of the search (decisions, propagations, backtracks, component splits, counts). Enable on a *minimized* instance only — output is huge. | very high |
| `SLOW_DEBUG` | `SLOW_DEBUG_DO` | Internal consistency assertions (trail sanity, component/var invariants, cache invariants). Also enables `check_decomposable_at_and` in `ddnnf.hpp`: aborts at emission time if an AND child shares a var with another, with the offending var + child node ids + arc-lits printed. First thing to turn on for a suspected logic bug. | high |
| `CHECK_PROPAGATED` | `CHECK_PROPAGATED_DO` | After key steps, asserts every clause is properly propagated / not silently conflicting (`check_all_propagated_conflicted`, `check_trail`). Catches BCP / watch-list bugs. | high |
| `CHECK_IMPLIED` | `CHECK_IMPLIED_DO` | Asserts learnt / 1-UIP clauses are actually implied by the formula (`check_implied`). Catches conflict-analysis bugs. | high |
| `VERY_SLOW_DEBUG` | `VERY_SLOW_DEBUG_DO` | Even more expensive invariant checks than `SLOW_DEBUG`. | very high |
| `ANALYZE_VERBOSE` | `analyze_verb` | Verbose tracing inside component analysis (`comp_analyzer.cpp`) only. | high |
| `CHECK_TRAIL_ENTAILMENT` | trail-entailment check | The slowest check that does *not* verify counts: re-verifies the whole trail is entailed at each step. Last resort for trail/entailment bugs. | extreme |
| `CHECK_COUNT` | `CHECK_COUNT_DO` | **The flag for wrong-count bugs.** Cross-checks every (sub-)count against an independent recount (`check_count*`). Also disables count reuse so cross-checking is valid — additionally pass `--cache 0` on the command line (see the note next to the define). Only `CHECK_COUNT_DO`/`check_count_norestart*` code may call those checkers (see "Notes about the code"). | extreme |
| `CHECK_VIVIF` | `CHECK_VIVIF_DO` | Around every `vivify_all`: clause lists, both watches, reasons, nothing unit/conflicting, watches still valid after popping any number of levels, trail unchanged, new clauses implied and the formula equivalent (CMS). Pass via `-DCMAKE_CXX_FLAGS=-DCHECK_VIVIF` in `build-vivif/` and fuzz with `scripts/fuzz_vivif.py`. | high |
| `BUDDY_ENABLED` | BuDDy code | Not a debug check: compile-time enable of BuDDy BDD-based counting of small components (pairs with the `--buddy` option). Set by `cmake -DBUDDY=ON`. | n/a |

## Debugging a fuzzer-found bug

When `count_fuzzer` reports a wrong count or crash, isolate it before staring at
code. `../count_fuzzer` is a fairly complete find-and-isolate system:

1. **Minimize.** `minim_all.py` is the one-stop pipeline — it auto-detects
   crash vs. wrong-count, backs up the file, then minimizes options, weights,
   and clauses, re-verifying at each step:
   ```
   cd ../count_fuzzer
   ./minim_all.py "../ganak/build/ganak --mode 1 --polar 1 file.cnf"
   ```
   Individual tools if you need them:
   - `minim_cnf.py` — **delta debugger** for clauses (hierarchical delta
     debugging); produces `file_min_clauses.cnf`.
   - `minim_opts.py` / `minim_opts_crash.py` / `minim_opts_count.py` — minimize
     the command-line options (auto / crash-preserving / count-preserving;
     count-preserving allows 0.1% tolerance).
   - `minim_weights.py` — minimize `c p weight` lines.
   - `propagate.py` — unit-propagate a CNF to fixpoint to shrink it before
     minimizing.

2. **Pinpoint.** Once you have a tiny instance, rebuild with the relevant
   `common.hpp` flags and run it directly:
   - wrong count → enable `CHECK_COUNT` **and** run with `--cache 0`; it aborts
     at the first component whose recount disagrees.
   - crash / bad invariant → enable `SLOW_DEBUG` (then `CHECK_PROPAGATED` /
     `CHECK_IMPLIED` / `CHECK_TRAIL_ENTAILMENT` as needed).
   - then add `VERBOSE_DEBUG` to read the exact trace around the failure.

3. **Re-fuzz** after the fix (`./fuzz.py --only 200 ...`) before committing.

## Benchmarks

The model counting competition instances (gzipped CNFs, 200 per track) are at:
- `~/media/counting/mccomp2023/mc2023-track{1-mc,2-wmc,3-pmc,4-pwmc}/`
- `~/media/counting/mccomp2024/track{1-mc,2-wmc,2-bonus-wmc,3-pmc,4-wpmc}/`

## Data Analysis

Cluster runs are set up in `../pbs-scripts/`: `creator_ganak.sh` (binary name,
`opts_arr` of configs, benchmark set, per-job timeout) and
`run-ganak-trillium.slurm` (`--time` must cover configs x per-job timeout).
Cluster runs always land in `build/data/`. The raw per-instance logs are always
there as `build/data/out-ganak-*/<fname>.out_ganak` (plus `.timeout_ganak`):
grep these for anything not in the DB (e.g. `[cover-drop]`/`[cover]` lines with
`--arjunverb 2`). They are parsed into `build/data/data.sqlite3` by
`./get_data_ganak.py` (run it in `build/data/` if a new run is missing from the
DB). Note `fname` in the DB drops the `.gz`.
While counting, ganak prints a one-line `[progress]` at 2, 4, ..., 64 s and
then every minute, and the full statistics at 1, 2, 4, 8 minutes and then
every 5 (wall time since counting started). For a timed-out run the DB holds
the last full statistics, so they can be up to 5 minutes old.

With `--buddy 1`, the stats end with `[buddy-raw]` lines: the
cost model's weights, and per size bucket and side (branching/BuDDy) the samples,
their time and every work counter's sum. `scripts/data/buddy_calib.py LOGS`
refits the weights from them (NNLS of time on the counters, integer and field
modes apart) and shows per bucket how well they predict the time.

The exact binaries the cluster ran are in `build/oldbins/`, named as in each
run's `ganak_call`: `ganak_<ganak>_<arjun>_<approxmc>_<cms>_<treedecomp>_<cadiback>` (short
SHAs; older ones use other layouts). To check a local build still behaves like a
cluster run, run it on a few instances that run <100s in that run and diff
conflicts/decisions/final TD/count against the run's `.out_ganak` logs; there is
no need to rerun the old binary.

To view statistics about the data:
```
cd build/data && ./create_graphs_ganak.py --nograph
```

To query the database directly:
```
cd build/data && sqlite3 data.sqlite3
```

Then use SQL, e.g.:
```sql
SELECT dirname, count(*), avg(ganak_time), avg(cache_miss_rate) FROM data GROUP BY dirname;
```

### SQLite schema (`data` table)

| Column | Description |
|--------|-------------|
| `solver` | Solver name (ganak, d4, gpmc, ...) |
| `dirname` | Run directory (identifies the benchmark batch + config) |
| `fname` | CNF filename |
| `ganak_time` | Wall time in seconds (NULL = timeout/unsolved) |
| `ganak_mem_MB` | Peak memory in MB |
| `ganak_call` | Command-line flags used |
| `ganak_ver` | `ganak-<sha>-<cms-sha>` version string |
| `signal` | Exit signal (11=SEGV, 6=ABRT, 8=FPE, 14=ALRM) |
| `mem_out` | 1 if OOM (bad_alloc) |
| `timeout_t` | Timeout wrapper's reported time |
| `conflicts` | Total conflicts during solving |
| `decisionsK` | Decisions in thousands |
| `compsK` | Cache lookups/stores in thousands |
| `cache_miss_rate` | Component cache miss rate |
| `cache_del_time` | Time spent on cache deletion |
| `cache_avg_hit_vars` / `cache_avg_store_vars` | Avg vars in cached components |
| `indep_sz` | Sampling set size after Arjun |
| `opt_indep_sz` | Optional sampling set size |
| `orig_proj_sz` | Original projection set size |
| `new_nvars` | Vars after Arjun simplification |
| `unkn_sz` | Unknown vars at Arjun start |
| `arjun_time` | Time spent in Arjun preprocessing |
| `backbone_time` | Backbone computation time |
| `td_width` | Tree decomposition width |
| `td_time` | Tree decomposition time |
| `td_levels` | Distinct levels the TD order gives the branching ("max ord diff"+1). Few levels = coarse TD, dynamic scores decide more |
| `td_soft_width` | log2(sum over bags of 2^bag size): cost model of cached counting along the TD; one wide bag is cheaper than many nearly-as-wide ones |
| `td_centroid_bag` | Size of the TD's centroid bag: all its vars tie on the top TD score |
| `td_ind_n` / `td_ind_levels` / `td_ind_top_pct` | Indep vars in the TD graph / distinct TD levels among them / % of them on the best level |
| `td_weight` | TD weight actually used: 0 = TD ignored (`--tdflatpct` or no usable TD) |
| `br_multi_pct` / `br_comps_per_split` | % of component analyses yielding >=2 components / avg components per analysis |
| `br_largest_pct` | Size of the largest child component as % of its super component. Lower = decisions cut better |
| `br_td_ties` | Avg number of candidate vars tied on the best TD score at a decision |
| `br_td_obeyed_pct` / `br_td_flat_pct` | % decisions that picked a var with the best TD score / % where TD had no say (all tied) |
| `br_share_td` / `br_share_act` / `br_share_freq` | Avg share (%) of the chosen var's score from TD / activity / component frequency |
| `restarts` | Number of restarts |
| `cubes_orig` / `cubes_final` | Cubes before/after filtering per restart |
| `sat_called` | Number of SAT oracle calls |
| `gates_extended` / `gates_extend_t` | Gates added by extension + time |
| `padoa_extended` / `padoa_extend_t` | Vars added by Padoa extension + time |
| `primal_density` / `primal_edge_var_ratio` | Primal graph density metrics |
| `f_binfrac` / `f_avglong` / `f_clsvar` / `f_occcv` | `[formula]` line at count start: binary share of the clauses, avg long-clause length, clauses per var, var-occurrence coefficient of variation |
| `f_modallen` / `f_horn` / `f_polarity` / `f_binonly` | share of long clauses with the most common length (1 = uniform k-SAT), Horn clauses, avg per-var polarity imbalance, vars in no long clause (2-CNF part) |
| `f_span` / `f_random` / `f_cluster` / `f_wbits` | avg var-id span of a clause / #vars, occ CV x sqrt(mean occ) (~1 Poisson-random, 0 regular), sampled primal clustering coefficient, avg bits of the weights (FMpq) |
| `work_propK` / `work_proplK` / `work_anaK` / `work_compK` / `work_setupK` / `work_btK` / `work_branchK` | Deterministic work counters (thousands): lits propagated, long clauses visited in propagation, record_comp scans, vars+long cls of comps made, of super comps set up, trail entries undone, vars scanned by branching |
| `buddy_seen` / `buddy_tried` / `buddy_counted` / `buddy_gaveup` / `buddy_to_branch` / `buddy_time` | `--buddy 1`: comps in BuDDy's size range, sent to BuDDy, counted by it, given up, sent to branching by the cost model; BuDDy's time |
| `comps_recordK` | all comps recorded (thousands): with `buddy_seen`, the share BuDDy could take |

### Branching heuristic notes

`scripts/data/BRANCHING_NOTES.md` records what the `br_*`/`td_*` stats showed and
which branching experiments won or lost (with numbers), so they are not redone.
Knobs from that work: `--tdflatpct` (default 50: TD ignored for branching when
width >= 50% of the nodes), `--tddensepct` (default 100: the narrowest TD always wins,
never a wider one that splits better), and the off-by-default `--tdsepwpct`.

## Dependencies

GMP, MPFR, FLINT, cryptominisat5, arjun, approxmc, treedecomp, zlib (optional). ALL dependencies
are under ../ -- you can find e.g. ../arjun ../appproxmc ../treedecomp ../sbva ../cadical ../cryptominisat5 etc
