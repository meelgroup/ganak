# Deadline experiment on MC2023 and MC2024 Track 1

The primary outcomes are paired gains and losses at 3,600 and 7,200 seconds.
Run each configuration once per input until it finishes or reaches 7,200
seconds. Score both deadlines from the same observation. The [Trillium results](3099495/README.md)
cover the original standalone prototype.

| Arm | Build | Change from previous row |
|---|---|---|
| stock | baseline | Default settings for unweighted MC |
| cap | baseline | Limit Puura backbone detection to 20,000 conflicts |
| combined | baseline | Enable precolored triangles and remove the domain search node cap |
| memo | experimental | Enable the signed residual cache |

Compare memo with combined to measure the cache. Compare combined with cap
to measure the two coloring options together. The 400-input manifest puts
the 97 timeouts, five errors and 20 solves taking at least ten minutes in
Trillium job 3017201 first. The scoring includes all 400 inputs. That job's
baseline predates the [pinned experimental baseline](revisions).

## Residual cache

Set `GANAK_RESIDUAL_MEMO=1` before starting Ganak to enable the cache.
The worker reads the variable once. The cache is off by default. It runs
after the grouped attempt, before the word, bucket and frontier counters.
Only unweighted integer sweeps with caching enabled, 12–62 active variables,
at most 96 clauses and all component variables in the independent support
are eligible. The usual sweep checks still apply.

Four rounds of signed incidence refinement choose a variable permutation
and polarity for each variable. The key contains the variable count and
the entire sorted list of relabeled positive and negative clause masks.
Refinement ties can miss an isomorphism. A hash collision alone cannot
cause a hit. Equal keys exhibit a bijection on assignments, so even a
cached zero count can be reused. Only successful integer sweeps populate
the table. At most 62 Boolean variables means every count fits in 64 bits.

Each worker lazily allocates 8,192 direct-mapped slots, shared across
components on the same thread. Low reuse (fewer than 32 hits per 1,024
probes) triggers a pause of 16,384 eligible opportunities after the next
probe. The table has its own memory cost outside the ordinary component
cache budget. `[residual-memo]` reports cumulative probes, hits and skips.
A timeout can leave only an intermediate sample. Hits alone do not measure
the cost of refinement or the work avoided.

## Running

Build two Release executables with matching dependencies, one from the
baseline and one from this branch. The original standalone Trillium bundle
applied an experimental patch to Ganak `94f26d56`. This branch factors that
prototype into a header, allocates the table lazily on the heap, reuses
the integer completion path and reports samples on hits as well as misses.
Record the actual builds when comparing results across runs.

From this directory, in a writable copy on a Linux host with Python 3.9+
and util-linux, run the following. On Trillium, load the same compiler,
Boost and FLINT modules used to build the binaries. The Slurm script assumes
the indicated module versions and a 192-core node. Supply the allocation
at submission time.

```sh
mkdir -p work/stock work/experiment
ln -s /absolute/path/to/baseline/ganak work/stock/ganak
ln -s /absolute/path/to/experimental/ganak work/experiment/ganak
python3 -m unittest test_deadlines
python3 synthetic.py work/experiment/ganak
python3 inputs.py inputs /optional/path/to/existing/inputs
sbatch --account="$ACCOUNT" run.slurm
```

The input helper checks SHA-256 on uncompressed CNFs and downloads missing
Track 1 inputs from the versioned Zenodo archives. The smoke test compares
twenty renamed and sign-flipped copies of each formula with a brute-force
count raised to the twentieth power. It also checks for actual cache hits.

Each solver gets one core, one thread, seed zero, exact mode and a 3.5 GiB
address-space limit. The queue rotates arm order and starts likely long
tasks first. The requested 6 h 45 min allocation is an estimate. A slow
node or regressions can leave the job incomplete.

## Reading the results

The runner writes logs and atomic JSON records under `results/JOBID/logs`.
It produces `results.csv` and `summary.json` after the queue finishes.
Run `python3 deadlines.py results/JOBID` to regenerate `deadlines.csv`
and `paired.csv` even after an interrupted job.

Coverage totals exclude missing pairs, premature timeouts, errors and count
disagreements. Check those columns before interpreting a net gain. Only
gains and losses with a saved reference count contribute to the verified
columns. The runner compares decimal-count hashes across arms and against
available references. A disagreement causes the scorer to fail after writing
the reports. The full runner also exits unsuccessfully on solver errors.
