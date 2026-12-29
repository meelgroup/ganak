# CLAUDE.md

Ganak is an exact (weighted, projected) model counter over several fields, with
d-DNNF compilation (`--compile`).

## Notes about the code
* Never use `check_count_norestart_cms` or `check_count_norestart` in normal code,
  only in `CHECK_COUNT_DO` (i.e. `CHECK_COUNT` defined) code

## Building
The executable target is `ganak-bin` (output `build/ganak`); the `ganak` target
only builds the library:

```
CCACHE_DISABLE=1 cmake --build build --target ganak-bin -j16 2>&1 | tail -20
```

Full reconfigure: `cd build && ./build_norm.sh`. Develop and fuzz on the dynamic
build: if `build/CMakeCache.txt` has `STATIC_BINARY=ON` (left by
`rebuild_static_all.sh`, for cluster binaries), run `./rebuild_dynamic_all.sh`
from `build/` first. After a `CounterConfiguration` change rebuild all targets
(a stale `ganak-model` fails the gmodel lit tests).

Options: `-DCMAKE_BUILD_TYPE=Debug`, `-DSANITIZE=ON`, `-DBUILD_SHARED_LIBS=OFF`.

## Fuzzing (DO THIS AFTER EVERY CHANGE)

A wrong count is a silent, severe bug; the fuzzers are the main defence.

### count_fuzzer (`../count_fuzzer`), the primary fuzzer

Runs `build/ganak` with random option combinations on random CNFs
(generators: `cd generators && g++ cnf-fuzz-biere.c -o biere-fuzz` once) and
cross-checks counts; also catches crashes, asserts, OOM, timeouts.

```
cd ../count_fuzzer
./fuzz.py --only 40              # quick check after a change
./fuzz.py --only 200             # thorough
./fuzz.py --unweighted | --weighted | --proj | --unproj
./fuzz.py --threads K            # pass --threads K to ganak
./fuzz.py -t T                   # per-instance timeout (default 4s)
./fuzz.py --valgrind P           # P% of runs under valgrind (default 1)
./fuzz.py --proof                # only check proofs (else 20% of tests: --proofperc; with --compile and without)
./fuzz.py                        # non-stop, everything
```

If `build/ganak --version` says `BuDDy: enabled`, half the runs get `--buddy 1`.

### Specialised fuzzers: run after touching the named code

| Touched | Command | Failures in |
|---|---|---|
| `src/buddy-2.4/`, `--buddy` code (also after any significant change) | `cmake --build build --target buddy-fuzz -j16`, then `seq 1 16 \| xargs -P16 -I{} sh -c './build/buddy-fuzz --num 2000 --seed {} \| tail -1'` | prints seed + CNF |
| vivification, watches, backtracking | `scripts/fuzz_vivif.py --num 300` (needs `build-vivif/` with `-DCMAKE_CXX_FLAGS="-DCHECK_VIVIF -DSLOW_DEBUG"`) | `fuzz-vivif-out/` |
| `src/direct_count/finite_domain/` | `scripts/fuzz_finite.py --num 500` | `fuzz-finite-out/` |
| `src/direct_count/circuit/` | `scripts/fuzz_circuit.py --num 500` | `fuzz-circuit-out/` |
| `src/direct_count/placement/` | `scripts/fuzz_placement.py --num 300` | `fuzz-placement-out/` |
| `src/direct_count/{frontier,selector}/`, `Counter::try_sweep` | `scripts/fuzz_sweep.py --num 1000` | `fuzz-sweep-out/` |
| `src/direct_count/{labels,control,elimination}/` | `scripts/fuzz_structure.py --num 500` (`--family F` for one shape) | `fuzz-structure-out/` |
| `src/direct_count/polarity/`, `GaveUp` in `main.cpp`/`counter.cpp` | `scripts/fuzz_polarity.py --num 2000`; also `--ganak DRIVER` with a driver of `count.cpp` built with `-DGANAK_POLARITY_COLLECT=3` (node collection) and `-DGANAK_POLARITY_SLICE_STATES=1` (slicing) | `fuzz-polarity-out/` |
| `--satguide`, `Counter::run_sat_solver`, `guard_adapt` | `scripts/fuzz_satguide.py build/ganak --num 500` | `fuzz-satguide-out/` |
| `src/bdnnf/bdnnf_to_scpog.cpp`, `src/proof/`, conflict analysis | `cd ../count_fuzzer && ./fuzz.py --proof --only 200` | prints the commands |
| `src/direct_count/**/*proof.*`, `src/direct_count/count_proof/`, `lean/Certify/Tree.lean` and what it uses | `scripts/fuzz_count_proof.py --num 700` | `fuzz-count-proof-out/` |
| `python/`, or the API it uses (`ganak.hpp`, Arjun's `SimplifiedCNF`) | `python/tests/fuzz_vs_cli.py --module build-python/lib -n 1000` (build with `-DBUILD_PYTHON_EXTENSION=ON -DBUILD_SHARED_LIBS=ON`) | `build/fuzz-python/` |
| `src/gmodel/`, `html/src/model.ts` | `scripts/fuzz_gmodel.py --num 500` | `fuzz-gmodel-out/` |

count_fuzzer never generates graph colorings, Sudoku/Latin-square exact covers,
finite-domain CSPs, gate circuits, parity systems, table-counter-shaped CNFs,
label grids, Latin-square orbits or guarded comparisons,
hence the dedicated fuzzers.

### d-DNNF compilation (`--compile`, format in `spec-bdnnf.md`)

- count_fuzzer: `--bdnnf PERC` (default 20% of tests), `--compile` (compile
  tests only), `--big` (bigger CNFs, 5x timeout). It checks the circuit with
  the `build/bdnnf` queries against ganak, never by enumeration.
- Minimize: `./minim_bdnnf.py file.cnf [--check verify|count|sample|structural|weights]`.
- `build/bdnnf-compact-fuzz [--num N]` for `bdnnf compact`; `build/bdnnf-query-fuzz [--num N]`
  for the other `bdnnf` queries, on random circuits (`src/fuzzers/bdnnf_gen.hpp`).
- `--compilecheck 1` (or a `SLOW_DEBUG` build) checks every node at emission.
- `./ddnnife_diff.py --num 500` compares with ddnnife (`cd ../ddnnife && cargo
  +nightly build --release -p ddnnife_cli`); `scripts/bench_bdnnf.py` (~6 min)
  benchmarks every query against ddnnife.
- d4 for comparisons: `../d4-mccomp2026`, `cd c++/compiler && ./build.sh -j`,
  then `c++/compiler/build/compiler -i in.cnf --compiler.dump-file=out.nnf`
  (ddnnife reads it with `-t <nvars>`).

### Certified checker (`lean/`, plan in `plan-certify.md`)

`cd lean && lake build`: checks every proof, runs the unit tests (`Test.lean`) and
builds the checker, which `ctest -R certify` and `count_fuzzer/fuzz.py --proof` then use. Both also use `build/scpog-check`, built if `../scpog` is there (`-DSCPOG_DIR`). By hand:
`ganak --arjun 0 --compile C --uncompressed --certify P F`, `lean/.lake/build/bin/certify F C P`. Core Lean only, never `sorry` or new axioms.
`certify --arjun F P` checks a proof of `arjun --certify P F` (`Arjun.lean`, `ArjunIO.lean`; format: `spec-certify.md` of Arjun),
fuzzed by `count_fuzzer/fuzz.py --preprocess-only --proof`.

## Tests
```
cd build && ctest -V
cd build && lit tests/cnf-files/a.cnf
```
`tests/cnf-files/ddnnf/*.cnf` check only semantic properties of the compiled
circuit (count, models, properties), never its bytes, so search changes don't
break them.

## Architecture

`main.cpp` (CLI, Arjun preprocessing) → `ganak.cpp` (public API, pimpl) →
`outer_counter.cpp` (one `Counter` per thread) → `counter.cpp` (DPLL search,
learning, restarts; main loop `outer_count()`) → `comp_management.cpp`
(`CompManager`: `CompAnalyzer` finds components, `CompCache` memoizes counts).
Circuit code (`--compile`, `build/bdnnf`): `src/bdnnf/`, its proof: `src/proof/`. Counters for special structure,
tried before the search: `src/direct_count/`, chosen in `root_count.cpp`.
Config in `counter_config.hpp`, stats in `statistics.hpp`, components in
`components/`. ganak-model: `src/gmodel/`, `spec-ganak-model.md`.

Arithmetic is polymorphic over `CMSat::Field`/`FieldGen` (`FF`/`FG` are
`unique_ptr`s); complex fields in arjun's `arjun.h`, `src/modes/`.
In modes 1 and 2 the counter runs on weights scaled to integers (`src/modes/weight_scale.hpp`),
in mode 2 over `src/modes/mgauss.hpp`; Arjun and the printed count keep the original field.

| `--mode` | Field |
|---|---|
| 0 | Integer (default; `--appmct` approximate fallback) |
| 1 | Rational (GMP mpq) |
| 2 | Complex rational (weights `a+bi`) |
| 3 | Polynomial over finite field (`--npolyvars N`) |
| 4 | Parity (mod 2) |
| 5 | Integer mod prime (`--prime X`) |
| 6 | Complex float (MPFR) |

## Debug flags (`src/common.hpp`)

Uncomment the `#define`, rebuild. Each gates a `*_DO(x)` macro; use the cheapest
one that catches the bug.

| Flag | Use for |
|---|---|
| `SLOW_DEBUG` | Internal invariants (trail, comps, cache, d-DNNF decomposability, each step of a `--certify` proof, direct counters agree). First thing to turn on. |
| `CHECK_PROPAGATED` | BCP / watch-list bugs |
| `CHECK_IMPLIED` | Conflict-analysis bugs (learnt clauses implied) |
| `CHECK_COUNT` | **Wrong counts.** Recounts every sub-count; also pass `--cache 0` |
| `CHECK_VIVIF` | Vivification (via `-DCMAKE_CXX_FLAGS`, in `build-vivif/`) |
| `VERY_SLOW_DEBUG` | More expensive invariants |
| `CHECK_TRAIL_ENTAILMENT` | Last resort for trail-entailment bugs (extreme cost) |
| `VERBOSE_DEBUG` | Full search trace; minimized instances only |
| `ANALYZE_VERBOSE` | Trace of `comp_analyzer.cpp` only |

## Debugging a fuzzer-found bug

1. Minimize in `../count_fuzzer`: `./minim_all.py "../ganak/build/ganak --mode 1 --polar 1 file.cnf"`
   (crash or wrong count, options, weights, clauses). Parts: `minim_cnf.py`,
   `minim_opts*.py`, `minim_weights.py`, `propagate.py`.
2. Wrong count: `CHECK_COUNT` + `--cache 0` aborts at the first bad component.
   Crash: `SLOW_DEBUG`, then `CHECK_PROPAGATED`/`CHECK_IMPLIED`. Then
   `VERBOSE_DEBUG` for the trace.
3. Re-fuzz before committing.

## Benchmarks and data

Competition CNFs: `~/media/counting/mccomp2023/mc2023-track{1-mc,2-wmc,3-pmc,4-pwmc}/`,
`~/media/counting/mccomp2024/track{1-mc,2-wmc,2-bonus-wmc,3-pmc,4-wpmc}/`.

Cluster runs: `../pbs-scripts/` (`creator_ganak.sh`, `run-ganak-trillium.slurm`,
whose `--time` must cover configs x per-job timeout). Results land in
`build/data/`: raw logs `out-ganak-*/<fname>.out_ganak` (grep them for anything
not in the DB), parsed by `./get_data_ganak.py` into `data.sqlite3` (`fname`
drops the `.gz`; pass `--files 'out-ganak-mccomp2324-<run>*/*cnf*'` to parse one
run, a plain run reparses everything). Columns: `scripts/data/DB_SCHEMA.md`.
Overview: `./create_graphs_ganak.py --nograph`.

Ganak prints `[progress]` at 2, 4, ..., 64 s then every minute, and full stats
at 1, 2, 4, 8 min then every 5, so a timed-out run's DB stats can be 5 min old.

Binaries the cluster ran: `build/oldbins/ganak_<ganak>_<arjun>_<approxmc>_<cms>_<treedecomp>_<cadiback>_<kahypar>`.
To check a local build matches a run, diff conflicts/decisions/TD/count on a
few <100 s instances against the run's `.out_ganak` logs; don't rerun the old
binary.

Past experiments, results and decisions: `scripts/data/EXPERIMENTS.md` (check it
before re-trying an idea; details in `BRANCHING_NOTES.md`, `RESTART_NOTES.md`; add
an entry after each cluster run). What each `out-ganak-*` dir ran (commit,
options): `scripts/data/LOGDIRS.md`, one line per dir, add new runs. `--buddy 1` stats end with `[buddy-raw]`
lines; `scripts/data/buddy_calib.py LOGS` refits the cost model's weights.

## Dependencies

GMP, MPFR, FLINT, zlib, and sibling repos under `../`: cryptominisat, arjun,
approxmc, treedecomp, sbva, cadical, cadiback.

## Releasing

Release in dependency order: CryptoMiniSat → Arjun → ApproxMC → Ganak. A project
can only pin a release tag that exists, so each waits for the one before it to
be tagged. Every release, of every one of them:
- Pins: every dependency `CMakeLists.txt` fetches from GitHub points at its
  newest release tag (`release/vX.Y.Z`), or at a commit SHA for repos that have
  no releases. Never `master`/`main`: a release must build the same code forever.
- Nix: `nix flake update <inputs>` (outside the sandbox), so `flake.lock` locks
  the same releases as the pins. Commit `flake.lock`.
- Bump the version (`CMakeLists.txt`, and `pyproject.toml` if there is one).
- PR develop → master; wait for ALL CI (Intel macOS, Windows, ARM, wheels, Nix);
  merge; annotated tag `release/vX.Y.Z` on the merge commit, message "<Name> X.Y.Z".
  The tag builds the binaries (`release.yml`) and, where there is a Python
  module, publishes wheels + sdist to PyPI (`python-wheels.yml`). Then replace
  the generated release notes (`gh release edit TAG --notes-file ...`).
- Here: `declare_pinned_deps()` in `CMakeLists.txt` pins cryptominisat, arjun,
  approxmc, treedecomp, cadical, cadiback, sbva and EvalMaxSAT. Flake inputs:
  cryptominisat, arjun, approxmc, cadiback, sbva, treedecomp.
