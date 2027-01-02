# Plan: certified `--compile`

Goal: next to the circuit, Ganak writes a proof that the circuit is equivalent to
the input CNF. A small independent checker reads CNF + circuit + proof and prints
the count. Ganak itself is then not trusted.

Scope: Arjun off (a proof for it is a different project) and unweighted. Order: the regular
Ganak search, then the direct counters, then projection, then counts without a circuit, then
projected ones.

Papers: CPOG (SAT'23), SCPOG (SAT'25, projected). Code: `../cpog`, `../scpog`.

## What must be proved

| | Claim | Status |
|---|---|---|
| Structure | ANDs decomposable, ORs deterministic | `bdnnf verify` checks it |
| Reverse | circuit ⇒ CNF (no over-count) | `bdnnf verify --cnf` checks it, 64 clauses per pass, no proof needed |
| Forward | CNF ⇒ circuit (nothing left out) | the proof of `--certify` |

## The SAT call

`cpog-gen` sees only d4's circuit. Why a literal is implied, or why a branch is
empty, is lost, so it asks a SAT solver again, either per AND node or once for
the whole formula (`CNF ∧ ¬circuit` is UNSAT). Ganak knows the reasons: they are the
antecedents and learnt clauses it already has. Logged, they replace the SAT call.

We still build the one-big-call version first (step 1). It is small, works on any
circuit, and is an independent cross-check for the fuzzer.

## Main idea: one plain clause per component

A cache entry is a set of variables `V` plus a set of long irredundant clause IDs `L`.
Let `O` be the literals of the clauses in `L` that are on variables outside `V`.
Whenever this component appears, all of `O` is false: otherwise the clause would be
satisfied and not in `L`. So for the component's node `u`

    lemma(u) =  u ∨ O

holds in every context where the cache can hit. It is an ordinary clause over the
CNF's own variables. CPOG needs guard nodes ("synthetic clauses") here, because
d4 caches on clause *contents*; we cache on clause IDs and do not.

What Ganak derives directly is `u ∨ ¬S`, with `S` the outer assignments that the
derivation really used. It is computed like a conflict clause:

1. When a branch closes, start from its arc literals and its children's `S`.
2. Replace each literal set at this level by its reason, until only literals of
   lower levels remain. These are the branch's `S`; the reasons are the hints.
3. The branch is one RUP step: reasons in trail order, children's lemmas, the
   node's definition. The two branches resolve on the decision variable.

No step has the whole decision path in it, nothing is searched for, and it streams.

### The catch: learnt clauses

A learnt clause from elsewhere can bring a literal outside `O` into `S`. The lemma is
still true, but at a later cache hit that literal may not be set, and then the lemma
does not apply.

Measured with a throwaway instrumented build: 30 CPOG benchmarks + 25 MC2023 track
1/2 files, each with Arjun off and on, 12 s limit; 65 of the 110 runs finished.

| | Arjun off | Arjun on |
|---|---|---|
| finished runs | 29 | 36 |
| components | 94,739 | 164,053 |
| with `S ⊄ O` | 5.3% | 25.5% |
| cache hits | 222,257 | 327,986 |
| hits where the lemma does not apply | 264 (0.12%) | 4,973 (1.5%) |
| distinct nodes behind those | 73 | 918 |
| runs with any such hit | 2 | 7 |
| reasons per arc literal | 0.93 | 0.92 |

At every hit all of `O` was false, and no lemma with `S ⊆ O` ever failed.
Only finished (so easy) runs are in the table; step 5 must repeat it on hard ones.

What to do at a failing hit:
- **Decided, first version: treat it as a cache miss** and count the component again. Always
  sound, deterministic, and its sub-components still hit.
- If that costs too much on hard instances: replay the derivations of the learnt
  clauses used, restricted to the component, which gives `u ∨ O`. This works because a
  resolution proof restricted by an assignment is still a resolution proof. It needs a
  model of the rest of the formula to pick the restriction.
- Not: forbidding such learnt clauses in propagation. It would weaken the search.

## Format

`.bdnnf` stays as it is. The proof is a second file, append-only: [spec-proof.md](spec-proof.md).
The checker need not trust how it is read, a proof read wrongly can only be rejected.

**Decided: our own format, as tight as BDNNF, plus an exporter to SCPOG text.** So:
- binary, one pass, append-only; clause and node IDs are implicit, never written
- hints are relative varints, literals are gap-encoded as in BDNNF
- nothing the checker can recompute is written: a node lemma refers to the circuit's node
  and does not repeat its arcs or its definition clauses
- the checker streams both files and frees clauses at their delete record

The exporter gives us SCPOG's checker as an outside judge, while our own format can be compact and can
grow. Their text is a poor native format, about 10x the size of our proof on small CNFs.

### Making it more flexible, for the direct counters

Each extension is a node kind with its own counting rule and check.

| Node | Count | Proof needed | Weights | In CPOG |
|---|---|---|---|---|
| OR, decision | sum | complementary literal | yes | yes |
| OR, any arcs | sum | hints: arcs pairwise exclusive, from definitions only | yes | yes, as nested binary ORs |
| DIFF `A ∧ ¬B` | `A - B` | hints: `B ⇒ A`, from definitions only | yes | yes, by negation (not in SCPOG) |
| AFFINE `Mx = b` | `2^(n-rank)` | rows ⇔ clauses | no | no |

"From definitions only" is essential: CPOG was unsound when these hints could use input
clauses. Below a DIFF the two directions swap, so the reverse check by circuit
evaluation is no longer enough there and those clauses need explicit hints.

## Direct counters

The question for each: does its run describe a circuit of similar size?

| Option | Certifiable? | How |
|---|---|---|
| `--frontierstates` | **yes, first** | each (layer, state) is a decision node, its lemma is `u ∨` the false literals of its open clauses; hints are input clauses only |
| `--groupedsweep` in search | covered | states are assignments of the live variables, never fewer than those of `--frontierstates` in the same order |
| `--composework` | yes | components: AND. Removed clause (`∏A - ∏U`): DIFF |
| `--elimwork` | yes, the elimination part | each table cell is a node; sharing isomorphic joins must be off |
| `--buddy` | left out (decided) | it is off by default. It could be done: BDD nodes are decision nodes, one or two RUP steps per apply-cache miss |
| `--finitework` | without symmetry | labels are cubes, states are nodes; loses the `m!` and label-renaming savings |
| `--conditionwork`, `--controlwork` | partly | shared disjunctions: DIFF. Prefixes: multi-arc OR, final UNSAT from CaDiCaL's LRAT |
| `--pricedwork` | later | like elimination, needs projection |
| `--coveragework` | partly | block-by-block instead of inclusion-exclusion, can be much larger |
| `--circuitwork` | needs AFFINE | general parity systems have no small d-DNNF |
| `--placementcnt`, `--labelwork`, `--relationwork` | not soon | their speed is symmetry (`q!` orbits), which needs a count-only proof rule nobody has yet |

`--frontierstates` is first because its lemmas never use learnt clauses, so they always
apply at a cache hit. It can also speed up plain `--compile`. Cost: all layers must be kept,
not just the last one.

## Start small, then switch things on

`--certify` first runs a bare search. Each feature is switched on alone, once the fuzzers
pass without it, and has to pass them again.

| Feature | First version | Switched on |
|---|---|---|
| Restarts, chronological backtracking, BCE, threads | off (already so with `--compile`) | not planned |
| Clause minimization with binaries | off with `--certify` | `[todo]` follow-up |
| Block-wise shrinking, recursive minimization | on: the hint walk covers them | - |
| Component cache | off: every component is solved anew, no lemma is reused | `[done]` step 3 |
| Top-level probing, subsumption | off (they only run after a restart) | not planned |
| Vivification | off (already so with `--compile`) | `[todo]` after step 3 |
| `--frontierstates` | off (already so with `--compile`) | `[done]` as `--compilestates`, step 6 |
| `--groupedsweep` | off (already so with `--compile`) | not needed, step 6 |
| `--buddy` | off (already so with `--compile`) | left out, off by default anyway |

## The checker is in Lean 4

One checker, in Lean 4, proven correct: if it accepts a CNF, a circuit and a proof, the
circuit is equivalent to the CNF and the printed count is right. No C++
checker is planned: if a check is slow, the Lean code or the proof gets better. It names the first wrong step, for debugging.

- The rules and their soundness come first (the pieces compose), then the program that reads
  files, proven to accept only what the rules allow.
- Not a fork of CPOG's Lean checker (6200 lines, Lean 4.4 rc, tied to its text format), but
  its proofs on partitioned formulas and counting are worth reusing (MIT).

## Fuzzing

All in `../count_fuzzer`, no fuzzer of our own: `./fuzz.py --proof` checks only proofs, and
20% of the normal tests do it too (`--proofperc`). Each test drops the
weights, compiles with the options the test drew, and requires that

- `[done]` the circuit is certified and its count is that of a plain ganak run
- `[done]` every learnt clause checks, and a proof with one hint removed is rejected
- `[done]` the circuit is rejected against a CNF with a clause more or less, unless that has
  the same models
- `[done]` the Lean checker proves the same count as a lower bound; a randomly damaged circuit
  never gets a higher one
- `[done]` the Lean checker proves the exact count, and never another one when the proof, the
  circuit or the CNF is damaged
- `[done]` the same with the proof Ganak writes itself (`--certify`)
- `[done]` projected CNFs too (step 8); `[todo]` weights, once they can be proven
- `[done]` SCPOG's own checker proves the same count (step 8g)

## Unit tests

Every major part of the pipeline gets small, fixed tests, run by `ctest` and in CI. Each has
inputs that must pass and inputs that must be rejected, for the right reason. The fuzzers find
new bugs, these show which part broke, also when nobody runs a fuzzer. The whole suite must
stay under 20-30 s (now 9 s with `ctest -j8`), so: small and targeted, inputs inline or
generated from a fixed seed, no large CNFs in the repository.

- `[done]` `LratLog`, `tests/lrat_log.cpp`: learnt clauses, level-0 units, IDs across deletion and
  compaction, branch lemmas, joins, the root
- `[done]` cache, `tests/comp_cache.cpp`: refused entries are passed over, a second entry for the
  same component is found, each keeps its node through eviction and removal; the size of an
  entry depends only on its content. An entry whose lemma does not apply: a case of `certify_lean`
- `[done]` Lean, parsers: CNF, circuit and proof, malformed ones included
- `[done]` Lean, rules: `Marks`, `rup`, `checkArc`/`checkNode` (shared variable, arcs that are not
  exclusive), `descend` and its fallback, `runSteps`; `#guard`s in `lean/Certify/Test.lean`, run
  by `lake build`
- `[done]` Lean, the first wrong step and why, for each kind of damage: `check_messages` in `tests/certify.py`
- `[done]` what the Lean checker and `bdnnf` print, above all for wrong files and arguments: `lit`,
  `tests/cnf-files/ddnnf/{certify,bdnnf}_messages.cnf`
- `[done]` Lean, whole program: exit codes and output for exact, lower bound, UNSAT, "true"
  circuit, rejected; 100,000 nodes, clauses and steps in a 256 KB stack
- `[done]` end to end, `tests/certify.py` on 28 small CNFs: `ctest -R certify_tools` (`bdnnf verify`), `ctest -R certify_scpog` (SCPOG's checker) and `ctest -R certify_lean` (`--certify`, the Lean
  checker on the circuit; skipped where it is not built)
- `[done]` the Lean checker reads the circuit file itself, if written with `--uncompressed`
  (core Lean has no zstd), and `.gz` CNFs through `gzip`
- `[done]` the arithmetic of the weights of every `--mode`, `tests/fields.cpp`: the laws, and the same results as GMP
- `[done]` with `SLOW_DEBUG`, `StepCheck` follows each step of a circuit's proof as it is logged and aborts at the first
  wrong one, and all direct counters that can count a CNF have to agree
- `[wip]` CI builds the Lean checker on Linux (`build.yml`), so that `certify_lean` runs there;
  not run yet: the pull request of `develop-certified` is exempt from CI for now, drop the
  `if: github.head_ref != ...` lines in `.github/workflows/` before merging

## Where to continue

Stopped on 2026-12-22 in step 9, with 87 of the 113 directly counted track 1 files certified (one by one, the
full set was not run again at the end). Next, easiest first:

1. `[todo]` The colorings `2023_173`, `2024_112`, `2024_115`: time the check with a longer limit, no result so far
   (cut off at 60 s; a run with 235 s was stopped before it ended). If too slow, speed up `Color.lean`: the
   profile is flat, over the table, the renaming and the numbers for the states.
2. `[todo]` `2024_021`, `2024_096`: give each independent part to the proof writer that suits it (9c, `--composework`).
3. `[done]` The rule that joins two sweeps at a cut, for circuit files (9d).
4. `[todo]` Hardest, maybe skip: `--coveragework` (`2024_102`, `106`, `111`), quadratic parity systems.
5. `[todo]` The simplifications below, those that are wanted.
6. `[todo]` Before merging PR 173: CI on again, see the end of "Unit tests". `ctest -R fields` needs an Arjun release with the
   fix of `FComplex` (2026-12-25).

## Possible simplifications

From a review of the whole branch (2026-12-22):

- `[done]` `bdnnf verify-proof` and `rup_check.hpp` are removed: Lean checks all of it, and now also says which step
  is wrong and why.
- `[done]` `bdnnf trim-proof` is removed: no step of the pipeline used it, and it rarely paid.
- `[done]` Circuits and proofs are only binary, in C++ and in Lean; `dump` and `dump-proof` print them as text. The tests
  damage that text and turn it back with `tests/to_binary.py`.
- `[done]` All `bdnnf` commands read the CNF with CryptoMiniSat's parser too. `count --cnf` had missed that a `.gz` was
  cut short, and then gave a wrong count.
- Not done: moving `LratLog` into the solver, as in CaDiCaL. CaDiCaL collects the hints during conflict analysis and
  clause minimization. We also need them for the lemmas of circuit nodes, where there is no conflict, so the walk over the
  implication graph would stay, and the hot code would get a second way to do the same.
- `[done]` the CNF is read once, by CryptoMiniSat's parser: `CertifiedCNF` in `main.cpp` notes the clauses as they are in the file.
- `[done]` Rule `e` of the count proofs is removed, it was `E` with one variable. The parity prover now puts all variables
  that do not depend on each other into one `E`. The Lean checker is 2.5x to 9x faster on three proofs, and five that took
  over 25 s take 1 to 18 s (MC2023 `000`, `011`, `018`, `056`, `079`). Writing takes up to 1.3 s longer.
- `[done]` The provers share `word` and `key` of `count_proof/problem.*`. Not worth it: components and renaming, they
  look alike but work on clauses, on XOR forms, or in a pool.

Not to be removed: any prover or any other rule. Each is used by some CNF of MC2022-2026 track 1.

## Steps

Status: `[todo]`, `[wip]`, `[done]`. Each step ends with its check passing and a commit.
Off by default; normal counting must not get slower.

1. `[done]` **Baseline with one SAT call.** `bdnnf certify C --cnf F`: structure + reverse, then
   CaDiCaL on `F ∧ circuit definitions ∧ ¬root`. CaDiCaL is not trusted: each of its proof
   steps went through `src/rup_check.hpp`. **Removed again**
   (2026-12-22): Ganak now proves UNSAT inputs itself, and Lean checks the rest.
2. `[done]` **LRAT in Ganak.** `--compile C --lrat P --arjun 0` writes every learnt clause and
   level-0 unit with the IDs of all clauses it follows from, in propagation order;
   the checker needs no search. `src/proof/lrat_log.cpp`:
   - A long clause has its ID in its header (2026-12-22), as in CaDiCaL: 8 bytes, normal counting is
     as fast as before (10 files, 3 runs each). Binary clauses, only in the watch lists, need a map.
     Without `--certify` nothing is logged.
   - The option `--lrat` alone is **removed again** (2026-12-22), `--certify` writes the same steps.
   - The hints come from a walk from the conflict to the final clause, so `create_uip_cl()`
     is unchanged, and shrinking and recursive minimization are covered.
2b. `[done]` **Lean checker**, in `lean/`: core Lean 4 only (no Mathlib), no `sorry`, only the
   standard axioms `propext` and `Quot.sound`. `certify CNF CIRCUIT [PROOF]`:
   - Counting rules (`Count.lean`), circuits (`Circuit.lean`), and the reverse direction, i.e.
     every model of the circuit satisfies the CNF (`Reverse.lean`, `Stream.lean`). Without a proof this
     gives a lower bound, `Reverse.le`.
   - Forward direction, as one LRAT proof (`Rup.lean`, `Forward.lean`): every node gets a
     variable, its definition gives the clauses `node ∨ ¬arc`, and `CNF ∧ definitions ∧ ¬root`
     must be refuted. `Checked.sound`: the printed number is the CNF's model count.
     `Checked.equiv`: the circuit has exactly the CNF's models.
   - At first the proof came from the SAT call of step 1. Learnt clauses
     and node lemmas (step 3) are steps of the same kind, so the checker stays as it is.
   - Trusted: Lean itself, the definition of `modelCount` (`Basic.lean`), and the reader of
     the CNF (`Parse.lean`).
3. `[done]` **Node lemmas.** `--compile C --certify P --arjun 0`: Ganak writes the forward proof
   itself, the Lean checker accepts it. **No SAT call left.**
   - `[done]` without a cache: one lemma per branch, one that resolves them, then the root's
     (`LratLog::close_branch`, `branch_lemma`, `join`). Clauses are never deleted from the
     proof, a closed left branch still needs its reasons.
   - `[done]` with the cache: a lookup skips entries whose lemma does not apply, so the comp is
     counted again and gets a second entry. `--verb 1` prints how many were refused.
   - `[done]` UNSAT inputs (decided): CryptoMiniSat finds them before the search, so `--certify`
     copies CryptoMiniSat's refutation into our proof: its XLRUP output with XOR finding off,
     which is plain LRUP.
   *Done when* checker and step 1 agree on all fuzz runs, and mutated proofs (dropped
   hint, literal, arc, clause) are rejected.
4. `[done]` **Outside judge and sanity checks.**
   - `[done]` An export for an outside checker, first CPOG's, now only SCPOG's: `bdnnf to-scpog`, see 8g. The
     refutation assumes that the root is false, (S)CPOG cannot: each clause that depends on it gets the
     literal `root`, so the empty clause becomes the unit clause `root`. Hints are filtered by replaying them,
     unused clauses are dropped. With CPOG, all 15 of its paper's unweighted CNFs that compile in 12 s were accepted.
   - Their verified checkers are not used in tests (decided), the C one is enough.
   - **Removed again** (2026-12-22): `bdnnf verify-proof`, a second checker in C++ that named the first wrong
     step. The Lean checker does that now.
5. `[wip]` **Scale.** Drop unused learnt clauses with a backward pass. Reverse check that visits
   only nodes implying the clause. Less memory for variable sets (now nodes × vars bits).
   Then a cluster run against d4 + `cpog-gen`: solved, sizes, times, failing hits.
   Measured on the CPOG paper's 15 unweighted CNFs that compile in 12 s: in 9 every step is
   needed, in the others 27-97% of the bytes are (`track1_047` 27%, `_051` 41%, `_079` 69%).
   - `[done]` Binary format, `spec-proof.md`: 2.5-3.6x smaller than the text on these CNFs, and
     the Lean checker reads it itself. `bdnnf dump-proof` prints it as text.
     Fuzzed with bytes changed, tested with every byte changed or cut.
   - **Removed again** (2026-12-22): `bdnnf trim-proof` dropped unused steps in a backward pass: 6 of the 15 CNFs get
     smaller, `track1_047` 3.4x and checked in 0.08 s instead of 0.18 s, `_051` 2.5x. It holds
     the hints in memory. Tried: deleting each clause after its last use costs 12-19% of the
     size where nothing is dropped, and saves nothing before the checker streams the proof.
   - `[todo]` zstd frames: another 1.4-8.6x, but Lean has no zstd. Compress the file for storage.
   - The checker stays on a single core (decided).
   - `[done]` Smaller proofs: `track1_081` 43 MB to 24 MB, `track1_054` 3.8 MB to 2.0 MB. A decision node has two lemmas
     instead of three (the right branch's one is also the node's), and literals are sorted and stored as gaps.
     - Hints cannot shrink much: 5.5M in `track1_081`, whose circuit has 5.4M literals on its arcs, and each needs its reason.
     - Tried and dropped: leaving out the literals of a lemma that follow from its others by one clause. In `track1_081`
       literals 9.7M to 4.7M, but hints 5.5M to 8.6M, 23.5 to 27.6 MB, the check as fast as before.
     - `[todo]` maybe: one step per decision node with two lists of hints, one per branch. Saves the left branch's literals,
       20-25% of the file, but needs a new rule in Lean and is no LRAT any more, which `to-scpog` would have to undo.
   - Where the checker's time goes, `track1_092` (1.7M nodes, 4.7M steps, 76 s, 9 GB): the
     circuit implies the clauses 51 s, proof 22 s, structure 5 s, reading the circuit 4 s. The
     proof has all its hints, nothing is searched. Good enough for now (decided): no
     micro-optimizing, features first. Later, if needed:
     - `[todo]` circuit implies clauses: each node now gets a list of all clauses it must imply.
       SCPOG's C checker goes from the clause up instead (`rup_run_input`)
     - `[done]` memory: MC2023 `track1_081` 1690 MB to 186 MB, MC2024 `track1_054` 606 MB to 128 MB, as fast as before.
       Use these two to work on the checker, 5-6 s each. The proof is read twice: first for the last use of each clause,
       then to check it, with deletions added after
       the last uses. Both times it comes from the disk in pieces of 64 KB. The variable list of a node is kept as
       bytes (`Packed.lean`), each literal is one shared object, the circuit is only copied if something is
       projected out, and the clauses go down the circuit in batches, at most 16: every batch looks at all
       nodes again. With thousands of batches `2023_133` did not finish in 900 s.
     - **Good larger CNFs to work on the checker**, from track 1 (`mc`, unweighted, not projected) of the Model Counting
       Competitions 2023 and 2024. Ganak with `--arjun 0 --maxcache 2000`, 10 at a time; the check 3 at a time (2026-12-24):

       | File, in `~/media/counting/` | Ganak | Circuit | Proof | Check | Peak memory of the check |
       |---|---|---|---|---|---|
       | `mccomp2023/mc2023-track1-mc/mc2023_track1_119.cnf.gz` | 107 s, 834 MB | 193 MB, 228k nodes | 836 MB, 188M hints | over 180 s, stopped (547 s before the speedups) | 5.7 GB |
       | `mccomp2023/mc2023-track1-mc/mc2023_track1_133.cnf.gz` | 134 s, 659 MB | 172 MB, 686k nodes | 648 MB, 174M hints | 169 s (over 900 s before) | 4.6 GB |
       | `mccomp2024/track1-mc/mc2024_track1_174.cnf.gz` | 102 s, 1590 MB | 126 MB, 13.5M nodes | 315 MB, 70M hints | 119 s (260 s before) | 4.9 GB |

       `119` has many variables below each node, `133` many clauses and 240k refused cache entries (1.18M hits), `174` only
       64 variables but many nodes. Always give a run a limit of 3 minutes.
     - The checker is fast enough for now (decided). Next would be: hints, 1.3M per second, much of it for making and
       freeing small objects; the variables of a node as an array and not as a list; what takes the 5 GB is not measured.
6. `[done]` **In-search counters.** `--frontierstates` and `--groupedsweep`; `--buddy` is left
   out (decided), it is off by default.
   - `[done]` `--compilestates N`: `--compile`, also with `--certify`, builds small components
     from the states of the clause-frontier sweep. A state with one dead side is only a
     literal. Two proof steps per node, hints are input clauses and the children's lemmas. The word table
     and bucket elimination of `--frontierstates` are not used, they have no such states. UNSAT
     components are left to the search, their proof needs a learnt clause.
   - Off by default, it can blow up the circuit. MC2023/24 track 1 with Arjun, no proof, limit
     7-9 s, 1024 states: three CNFs compile only with it (`2023_128` 0.1 s, `2024_186` 2.7 s,
     `2024_190` 2.3 s), but `2024_118` gets 1.2M nodes instead of 109k. On the CPOG paper's
     CNFs it saves no time; `track1_047` with 256 states has a proof 5x as large.
   - `[todo]` Cluster run to choose a default, or a rule for when to use it.
   - `[done]` `--groupedsweep` needs nothing of its own: in the same variable order, the
     clause-frontier sweep never has more states, as the live variables' values decide which
     clauses are open. So `--compilestates` does not have the 128 states cap that
     `--frontierstates` has above 64 clauses (`2024_118`: 4x smaller, 3x faster).
7. `[done]` **Whole-input counters**, none gets its own code (decided). First measured what they are needed for: every second CNF
   of MC2023 and MC2024 track 1 (200), 6 s limit. They count 67. Of these, plain `--compile`
   (12 s, no proof, with or without `--compilestates 1024`) finishes 18, all with the same count:

   Certified runs have Arjun off, so the other 49 were run again with `--arjun 0 --certify`, 26 s:
   11 more finish, again all with the same count.

   | Counter | Counts | `--compile`, Arjun on | more with `--arjun 0 --certify` |
   |---|---|---|---|
   | `--composework` | 5 | 5 | |
   | `--elimwork` | 3 | 3 | |
   | `--groupedsweep`, whole input | 7 | 4 | 0 |
   | `--controlwork` | 6 | 2 | 1 |
   | `--circuitwork`, parity | 15 | 4 | 1 |
   | `--circuitwork`, conditioned gates | 3 | 0 | 0 |
   | `--relationwork` | 11 | 0 | 6 |
   | `--finitework` | 8 | 0 | 1 |
   | `--placementcnt` | 4 | 0 | 0 |
   | `--labelwork` | 2 | 0 | 2 |
   | `--conditionwork`, `--coveragework` | 2, 1 | 0 | 0 |

   - Not planned: `--composework`, `--elimwork`, they would bring nothing on these.
   - Skipped (decided): `--finitework`. 4 of its 8 use symmetry (step 9). The other 4 are a plain search
     over the domains, without a cache, 0.1M-9M nodes. The normal search does the two smaller ones
     itself: `2024_041` in 23 s (134k nodes, the domain search has 103k; the Lean checker accepts
     it in 11 s), `2024_039` in 68 s with `--compilestates 1000`. `2024_035` and `_037` do not
     finish in 108 s. A circuit from the domain search would be about as large, so only
     Ganak would get faster, not the checker.
   - The rest needs a new rule: symmetry, or AFFINE for parity (step 9).
8. `[done]` **Projection.** Simpler than SCPOG, no Skolem nodes. Let `C'` be the circuit without its
   literals on projected-out variables. If the ANDs share no variable, projected-out ones
   included, then `C'(x)` holds exactly if some `y` makes `C(x,y)` true. So the count is that of
   `C'`, given that `C ⇒ CNF` (checked as now), `CNF ⇒ C'` (the same kind of proof) and that the arcs
   of an OR are exclusive on projection variables.
   - `[done]` **8a. Lean, the rule.** Define the projected count (trusted, in `Basic.lean`), prove
     the above. Comes first: if the idea is wrong, it shows here.
   - `[done]` **8b. Lean, the checker.** Read `c p show` from the CNF (trusted too), drop those literals in
     the count and in the definition clauses. Unprojected stays the special case.
   - `[done]` **8c. Baseline with a SAT call.** Tested the checker before Ganak wrote such proofs.
   - `[done]` **8d. Ganak.** `--certify` on projected CNFs: a witness leaf of the SAT oracle
     is true in `C'`, its lemma is its definition. When the oracle finds UNSAT, the learnt clause
     says why, and the search backjumps on it as in the rest of a certified run. No branching on opt-indep
     variables: those ORs are exclusive only modulo the CNF. A `c p optshow` line in the input is
     ignored (without Arjun there is no other source of them): the count is defined by `c p show`.
   - `[done]` **8e. Tests and fuzzing.** Small cases in `ctest`, `fuzz.py --proof` keeps the projection,
     damaged files and a wrong projection set are rejected.
   - `[done]` **8f. Measure** on every 5th CNF of MC2023 and MC2024 track 3 (80). With Arjun off, 21 are
     counted in 8 s, 5 of them only by a direct counter (step 9). `--certify`, 25 s, on the 21:

     | | |
     |---|---|
     | compiled, same count | 8 |
     | of these accepted by Lean | 8, in 0.1 to 46 s; the slowest is `2023_005`, with 7.5 GB |
     | UNSAT, accepted with the SAT solver's proof | 1 |
     | not finished, counted by a direct counter | 5 |
     | not finished, only counted thanks to BCE (step 11) | 7 |

     Plain `--compile` does not finish those 7 either, so the proof is not what is slow.
     `--compilestates 1000` changes nothing here.
   - `[done]` **8g. Outside judge** (2026-12-22): `bdnnf to-scpog`, and `../scpog`'s C checker judges
     it, in `ctest -R certify_scpog`, in CI and in `fuzz.py --proof`.
     - An AND keeps its literals on the projection, the others go into a Skolem node: true in the count
       and in `CNF ⇒ C'`, a product in `C ⇒ CNF`. So the same `C'` as ours, only written down.
     - Their formally verified checker (`cake_scpog`) accepts our files, too (12 tried by hand), but not
       a CNF with only tautologies.
     - **Unprojected circuits, too** (decided): the export to CPOG and the use of its checker are
       **removed again**. SCPOG has less to write: its checker finds itself why `C ⇒ CNF`, and UNSAT is simple.
     - Learnt clauses with projected-out variables are fine for both.
     - Our proof needs no change. An idea for our checker, step 5: for `C ⇒ CNF` theirs starts at each
       clause's literals and goes up to the root, so it visits only nodes that become false.
     - Found in their C checker: projected-out literals in a product are only refused if the root line
       comes before the node, so a file with that line in the middle gets a wrong count accepted (1 for
       2 models). `cake_scpog` refuses it. We write the root line first. Without `-n 1` it divides by 0.
9. `[wip]` **Count without a circuit**, for the direct counters. One *counting proof* format for all of
   them: a tree of rules, each rewrites the problem and says how its count follows from those of its
   children. Lean proves each rule once, so a new rule does not touch the old ones. The output has to say
   that only the count is certified.

   A problem is a set of variables and a set of constraints. General rules:

   | Rule | Count |
   |---|---|
   | replace constraints by equivalent ones | same |
   | remove a variable that the others determine | same |
   | split on a condition; split by cases that a clause proof shows to be complete | sum |
   | independent parts; free variables | product; times 2 each |
   | subtract: without a constraint, minus where it fails | difference |
   | reuse a subproblem already counted | its count |
   | sum a variable out of tables | same, tables with numbers |
   | hide a projected-out variable | same, "some value" in place of the sum |
   | symmetry | one case, times their number |

   - `[done]` **9a. One checker for all rules** (`lean/Certify/Tree.lean`, `spec-count-proof.md`,
     `certify --count`). `checkCount_sound`: an accepted proof has the CNF's model count. Rules: recover
     equations, eliminate one or many variables, split, cases closed by a clause proof, subtract, parts,
     reuse with renaming, tables, sweeps over states, remove or replace definitions, symmetric cases,
     interchangeable forms.
   - `[done]` **9b. Parity** (`circuit/affine_proof.cpp`), `ganak --certify` without `--compile`, tests,
     `scripts/fuzz_count_proof.py`. Of 2023+2024 track 1 (400), 14 proven; Lean accepts 12, 2 take over 100 s.
   - `[wip]` **9c. Proof writers for the other counters**, tried in turn (`--prover NAME`: only one).
     - `[done]` labels, with pigeonholes and equal forms (`finite_domain/proof.cpp`); circuits
       (`circuit/circuit_proof.cpp`), also with wide AND gates by their guards (`--prover control`); circuits on all inputs (`circuit/forward_proof.cpp`); relations;
       selector blocks (`blocks_proof.cpp`); no solution: CryptoMiniSat's proof, first in turn.
     - The general search (the fallback) is **removed again** (2026-12-22). Only it proved 5 of the files,
       in 3-40 s: 2024_010, 013, 052, 055, 183. `--compile --certify` proves each in under 3 s,
       and 2023_014 in 11 s. Open: 2024_053, over 40 s with the search and over 55 s with `--compile`.
       On 737 other files (MC2022, 2025, 2026 track 1, every 8th of `kuldeeps-list-1896`) it proved 127 in 6 s each. All
       are still proven: 122 in 9 s, by a direct prover or `--compile`, 5 in 18-39 s by `--compile`.
     - Which provers are needed, on these 737 and 2023+2024 (400): all. `inputs` proves 59, three of them (2026_168,
       173, 174) in 0.1 s when nothing else does in 70 s. `relations` is needed for 2023_156. Judge a
       prover on all years, on 2023+2024 alone `inputs` looked useless.
       Placements (`placement_proof.cpp`); 2023_104 and 149: 393 MB, 3 min to write, 5 min to check.
     - Of 2023+2024 track 1 (400 files) the direct counters count 113 in 8 s; 75 files were certified
       with 45 s to write and 40 s to check, and 12 more since: 5 by `control`, 6 by `domains` and `labels`, and
       `2023_002`. So 87 of 113. Checks take under 5 s, except 2 (`parity`, `circuit`).
     - `[todo]` `--composework` (`2024_021`, `2024_096`; `2023_002` is certified by `circuit`, 9 s): needs writers that return a lemma or a tree, not a whole proof.
     - `[wip]` `--controlwork`, `--conditionwork` (`--prover control`): 8 of 13 files, parts that recur
       are lemmas. Left: 2023_029, 082, 128, 171, 2024_009.
   - `[wip]` **9d. Rules that are missing.**
     - `[done]` selector blocks, a circuit on all inputs, pigeonholes, equal forms, propagation in one
       pass, no solution with only some of the constraints.
     - `[done]` join two sweeps at a cut (`--prover join`, `lean/Certify/Join.lean`, line `J`): a decision diagram for each
       group of tests, multiplied where they share no more inputs. The proof has only the order of the inputs, the checker
       builds the diagrams (`Bdd.lean`). It certifies 12 files of 2023+2024 track 1 that no other circuit prover does
       in 20 s, each in 1-5 s to write and to check: 2023_068, 121, 141, 142, 146, 150, 188, 2024_017, 022, 024, 025, 026.
     - `[todo]` quadratic parity systems.
     - `[todo]` layers over (used cells, labels left) computed by the checker, for the placement counts
       of 87M and 644M; slot permutations for the label deadlines that still fail.
     - `[todo]` relations: the symmetric part times the renamings that are allowed.
     - `[wip]` one-hot domains (`--prover domains`, `lean/Certify/Domains.lean`): the proof names the domains,
       the checker searches. `2024_041` 4 s, `2024_039` 14 s, `2024_035` 124 s; `2024_037`, `040` need
       over 230 s. Propagating inside the checker's search saved nodes but was 4x slower in all. `2024_170`
       (8 interchangeable queens) is certified by `labels`, 28 s.
     - `[done]` colorings (`lean/Certify/Color.lean`, line `K`): the proof names the vertices in a good order, the
       checker goes through the states, up to renamed colors. `2023_137` 1 s.
     - `[done]` new variables with a definition (`lean/Certify/Extend.lean`, line `A`). With it and the rules that were
       there, the proof goes from values in binary to one variable per value: `2024_117` 3 s.
     - `[wip]` `2023_173`, `2024_112`, `2024_115`: written in 6 s, 1.4M to 7.1M states, the check takes over 60 s and has not finished yet.
   - `[wip]` **9e. Checker speed**: a sweep goes over all open constraints for every variable; an
     elimination over every constraint, normalizing it. Recursion depth on the stack.
   - Not covered so far: orbit joins in `--labelwork` that divide by the size of a symmetry group.
10. `[wip]` **Projected model counting**, for the counts without a circuit (step 9): hidden variables.
    With a circuit it is done (step 8).
    - `[done]` **10a. Lean, the rule** (`lean/Certify/Hide.lean`). Not a rule of the tree but steps before it: they turn
      the CNF into one over the same variables whose plain count is the projected one, so all rules and provers of step 9
      work as they are. A hidden variable is shown once clauses over shown ones allow it one value at most. Before that,
      clauses can be resolved, and added or deleted if they are redundant on a hidden literal (RAT).
      `checkProjCount_sound`: an accepted proof has the projected count.
    - `[done]` **10b. Ganak** (`count_proof/hide.cpp`). Variables that are determined are shown, those that are not needed
      dropped, the others get a definition ("only true if a clause needs it") or are resolved away. Two forms, definitions
      first or resolution first; every prover tries both.
    - `[done]` **10c. Tests and fuzzing**: `ctest -R certify_count`, `scripts/fuzz_count_proof.py --proj PERC`.
    - `[done]` **10d. Measure.** Of 2023+2024 track 3 (400), the direct counter counts 27 in 10 s. With 45 s to write and 45 s
      to check, Lean accepts 10. The slowest check is `2024_147`, 35 s.
    - `[done]` 11 circuits (`2024_127`, 130, 137, 139, 145, 146, 157, 160, 162, 164, 166), up to 34k definitions: prover
      `join`. 0.2-40 s to write, under 5 MB, 0.2-20 s to check, but `2024_139` 67 s, `137` 87 s, `145` 202 s.
    - `[todo]` `2024_171`: 251 inputs, 15 groups and a bound on how many of all inputs are true, so nothing can be
      multiplied. Needs a rule that counts each group's own inputs by how many are true.
    - `[done]` 5 parity systems (`2023_161`, 165, 167, 194, 196), with 1 or 2 solutions: prover `solutions` lists up to 16
      solutions, blocks each, and refutes the rest with CryptoMiniSat's XOR steps (`lean/Certify/Solution.lean`,
      `Equation.lean`). 3-24 s to write, 25-170 MB, 1-7 s to check. The projection need not be removed for this.
11. **Blocked clauses (BCE): left out** (decided 2026-12-25). The search drops a clause K when flipping one
    projected-out literal of K repairs any model. K may be all that connects two components, so a circuit without it
    has the right projected count, but models that violate the CNF, and queries that need them are wrong.
    So `--compile` keeps BCE off, and there is nothing to certify.

## Risks

- Failing hits may be common on hard instances. Step 5 tells; the replay is the fallback.
- The structure and reverse checks, not the proof, may dominate on large circuits.
- `cpog-check` uses 32-bit clause IDs, and the Lean checker is pinned to an old Lean 4.

## Decisions

- Own proof format, as tight as BDNNF; SCPOG text only through an exporter.
- A cache hit whose lemma does not apply is a cache miss, in the first version.
- The checker is in Lean 4 only, no C++ one as long as Lean is fast enough. CPOG is not forked.
- Circuit first. A certified count without a circuit is fine, but later (step 9).
- Direct counters, projection, counts without a circuit, then projected ones. A proof for Arjun is a
  different project, not part of this plan.
- `--buddy` is left out: off by default.

## Follow-ups

- `[wip]` Speed of the Lean checker. Done: constant-time sets (`Marks.lean`), a merge sort for
  the variables, and one pass from the root for the reverse direction (`Descend.lean`) in place
  of one per clause. MC2023 track1_146 (86k clauses, 51 MB circuit as text): 9 s, was over 30 s.
  2026-12-30: sets of variables as bits, freed after the last parent (`Words.lean`), the implied clauses of all
  nodes as bits where that pays (`Bits.lean`), proof steps checked without making lists (`rupIds`), a faster varint
  reader. Whole check, before and after (the last two: 4 runs at a time):

  | | before | after | `cake_ddnnf` |
  |---|---|---|---|
  | `2024_054` | 4.0 s | 0.40 s | 0.12 s |
  | `2023_081` | 5.1 s | 2.9 s | 1.6-1.9 s |
  | `2024_174` | 112 s, 5.2 GB | 70 s, 4.3 GB | circuit 29 s + proof 25 s |
  | `2023_133` | 163 s, 4.9 GB | 90 s, 4.6 GB | circuit 23 s + proof 28 s |

  `cake_ddnnf` needs its own marks in the circuit file for the last two, else it runs out of 12 GB.
- `[done]` **Streaming check** (`Stream.lean`, 2026-12-31), the only one (decided): circuits can have terabytes, so nothing is ever
  loaded, and what the stream rejects is rejected. Circuit and proof are read side by side, once, so that both directions see
  the same nodes; also with weights, projection and Arjun's definitions, and from pipes. The theorem: there are nodes and a
  proof, those that were read, that the specification accepts.
  - Of a node: its variables, count, weight and implied clauses, as bits, until its delete frame (`spec-bdnnf.md` 3.2). Of a
    clause: itself, until its deletion. Both are in hash tables by number (`Table.lean`), as large as what is in use. Of the arcs
    only the last 1024 nodes': the proof was never more than one node behind.
  - `ganak --certify` ends with a clean-up (`bdnnf_trim.hpp`, also `bdnnf trim`, for files of `--certifytrim 0`), from the end of
    both files to the start: the first use it sees is the last one, and what has no use by then is not needed and dropped.
    Then a pass forward writes the new files with new numbers. Only what is in use at one place is in memory. It needs disk
    space for the new files next to the old ones.
  - A circuit of several blocks without delete frames is refused.
  - Removed: the check in memory, the pass from the root (`Descend.lean`), and the estimates that chose between methods.
  - Against `cake_ddnnf` (2026-12-31), `--arjun 0 --maxcache 2500`, one Lean and one cake check at a time, one run each. Both
    read the circuit with Ganak's delete frames; cake's proof went through its `reuse_ids` first (not in its time: 14 s,
    425 MB for the last one). Cake has its default heap limit, its peak may be more than it needs. All counts agree.

    | | circuit, proof | Ganak | Lean | cake |
    |---|---|---|---|---|
    | `2023_066` | 43 MB, 137 MB | 30 s, 170 MB | 10 s, 48 MB | 4 s, 266 MB |
    | `2023_133` | 172 MB, 653 MB | 118 s, 671 MB | 90 s, 316 MB | 33 s, 1.05 GB |
    | `2024_174` | 127 MB, 390 MB | 103 s, 1.6 GB | 93 s, 321 MB | 43 s, 2.1 GB |
    | `2023_082` | 365 MB, 1.3 GB | 160 s, 2.8 GB | 192 s, 446 MB | 74 s, 2.1 GB |
    | `2024_168` | 981 MB, 3.7 GB | 537 s, 2.7 GB | 487 s, 463 MB | 178 s, 4.2 GB |
  - Many checks at once slow Lean down more than cake (10 at once: `2023_066` 31 s and 6 s), so time them alone or in pairs.
  - A profile of `2023_066` showed no hot spot but many small allocations. Four fixes (negated literals are not made, single
    bits from a table instead of Lean's shift, which uses GMP, a loop for the literals in the circuit, nodes without hidden
    variables are not copied): 13.6 s to 9.3 s alone, circuit only 5.2 s to 2.7 s. To profile: `moreLeancArgs := #["-O3",
    "-fno-omit-frame-pointer"]` in the lakefile, `perf record --call-graph fp`.
  - With the clean-up (cake now without `reuse_ids`, one Lean and one cake check at a time). Ganak ran next to other jobs:

    | | nodes needed | circuit, proof | Ganak | Lean | cake |
    |---|---|---|---|---|---|
    | `2023_066` | 6% | 2.9 MB, 9.6 MB | 31 s, 178 MB | 0.8 s, 48 MB | 0.3 s, 266 MB |
    | `2023_133` | 14% | 49 MB, 187 MB | 127 s, 688 MB | 23 s, 265 MB | 8 s, 1.05 GB |
    | `2024_174` | 40% | 51 MB, 159 MB | 103 s, 1.7 GB | 38 s, 235 MB | 17 s, 1.05 GB |
    | `2023_082` | 99.99% | 365 MB, 1.3 GB | 210 s, 2.8 GB | 193 s, 447 MB | 78 s, 4.2 GB |
    | `2024_168` | 60% | 591 MB, 2.3 GB | 595 s, 2.7 GB | 280 s, 463 MB | 119 s, 4.2 GB |
  - The clean-up took 38 s for `2023_082`, spread over decoding, hash tables and allocations. Now 19 s with 30 MB of memory
    (`2024_174`: 11.2 to 4.8 s, `2023_066`: 1.0 to 0.5 s; same output): a flat hash table, short numbers decoded inline, and
    nodes copied, not rebuilt. The table's Ganak times are from before this.
  - Can Ganak help with the sets of clauses that each node implies? Measured on finished circuits (3M nodes at most): words
    of these sets read or written per node, if all are, only those from the first to the last that is not 0, or only those
    that are not 0. "Order": clauses by their first variable in an elimination tree.

    | | all (now) | first to last | the same, order | not 0 | the same, order | share of Lean's time |
    |---|---|---|---|---|---|---|
    | `2023_066` | 260 | 193 | 176 | 54 | 39 | 16% |
    | `2023_133` | 9588 | 4171 | 1164 | 165 | 155 | 10% |
    | `2024_174` | 271 | 178 | 177 | 57 | 58 | 22% |
    | `2023_082` | 124 | 20 | 18 | 16 | 15 | 4% |

    So no order from Ganak: without the empty words it hardly matters. Marking what no parent needs is no use either
    (`2023_066`: 19.1 of 19.3 words are needed). Allocating and freeing is 22 to 33% of the time, checking steps 11 to 39%.
  - The clause sets of the nodes are kept without their empty words (`Sparse.lean`), but put together in arrays of all words.
    Billions of instructions and MB, before and after: `2023_066` 6.5, 45 and 6.5, 43; `2023_133` 133, 243 and 120, 166;
    `2024_174` 303, 236 and 299, 110; `2023_082` 1119, 361 and 1139, 314. So less memory, but hardly faster. Putting them together
    without the empty words as well was slower (`2024_174`: 491): of the 550 words that go into an OR there, 502 are from
    literals, whose sets are 60% full, and such a word costs about 7 times as much.
  - `[todo]` The same for the variable sets: likely also memory only.
  - No checks of the bounds in the loops over sets and clauses (`csimp`: fast versions, proven equal). Alone on the machine:
    `2023_082` 94.5 to 84.8 s (1142 to 1090 G instructions), `2024_174` 23.0 s, `2023_133` 8.3 s. cake: 76, 17.3 and 7.8 s.
  - Where the time goes in `2023_082` before that: proof steps 23%, reading the proof 18%, variable sets 16%, hash table 12%,
    clause sets 10%, reading the circuit 8%. In all of it, freeing is 23% and allocating 7%. Of its variable sets 13 of 61 words
    are not empty.
  - The hash table as flat arrays (linear probing) was tried and dropped: 2 to 7% more instructions, and no clear gain in
    cycles. Its cost is cache misses, which both have. Spreading the numbers made it worse (`2023_082`), as clauses used
    together have numbers near each other; with 16 in a row kept together it was even, measured on a busy machine.
  - The variables of an arc start as those of its first child, not as none (`arc0Fast`, as cake does): `2023_082` 1086 to 1054 G
    instructions and about 4% fewer cycles, `2024_174` +0.3% and about 3% fewer cycles, `2023_133` and `2023_066` +1% and no
    clear change in cycles. Measured side by side on a busy machine.
  - Can the literals' share in the clause sets be cut? Not in a way that pays everywhere. Measured on the first 300k nodes
    (`2023_133`: 60k). `2024_174` has 9632 clauses over 64 variables, so 93 of 153 words per literal. Of its 520 words from
    literals per OR, 3% change nothing and 10% are of a list among the last 1024. 58% are in words that end up 0, but that is
    only known after the AND. Sorting the clauses by literal: `2024_174` 408 words, but `2023_133` 753 to 821 and `2023_066`
    141 to 160.
  - `[todo]` Reading the proof without lists. No threads: decided against.
  - Clauses and hints are flat arrays of numbers, as the proof file has them, not linked lists (`Codes.lean`). Each alone on the
    machine, with cleaned-up files:

    | | Lean before | Lean | cake |
    |---|---|---|---|
    | `2023_066` | 0.68 s, 46 MB | 0.45 s, 45 MB | 0.31 s, 266 MB |
    | `2023_133` | 19.2 s, 266 MB | 13.3 s, 267 MB | 7.8 s, 1.05 GB |
    | `2024_174` | 30.3 s, 234 MB | 23.9 s, 230 MB | 17.3 s, 1.05 GB |
    | `2023_082` | 157 s, 447 MB | 97 s, 365 MB | 76 s, 4.2 GB |
  - The same for the nodes (`Flat.lean`: proven to give what the list functions give, so the theorems about counts are as
    before): 0.40, 9.7, 22.7 and 91 s for these four. Little for the last two: in `2024_174` most of the freeing that is left is
    of the clause sets, as Lean goes over all words of an array to free it.
  - `[todo]` Arjun's proof is still read as a whole; its size is that of the preprocessing, not of the count.
- `[todo]` Minimization with binaries: log the binaries used, in reverse order of removal.
- `[todo]` Repeat the failing-hit measurement on hard instances (with step 5).
- `[done]` Lemmas of evicted cache entries are deleted (`keep_nodes`).
- `[todo]` Replay of learnt clauses at failing hits, only if misses cost too much.
