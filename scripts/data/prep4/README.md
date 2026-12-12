# Sampling and keep hints in CryptoMiniSat sparsification

**Neither change increased one-hour coverage.** In Trillium job 3089616, all four
configurations solved the same 299 of 400 original MC2023/2024 Track 1 inputs.
The same 96 timed out and the same five ran out of memory. All 1,196 completed
counts matched their saved references. We recommend keeping the defaults.

| Configuration | Solved by 30 min | Solved by 60 min | Sparsification CPU seconds | Total wall seconds |
|---|---:|---:|---:|---:|
| Stock | 297 | 299 | 3,253 | 43,940 |
| Keep hint | 297 | 299 | 3,208 | 44,010 |
| Sample | 298 | 299 | 2,551 | 43,338 |
| Combined | 298 | 299 | 2,524 | 43,161 |

Both time columns sum over the 299 common solves. Wall seconds include preprocessing
and counting and are summed across individual runs. The combined configuration
reduced sparsification CPU time by 22% and total wall time by 1.8%. Each configuration
ran once per input, so small timing differences may reflect machine load.

![Cactus plot of the last 30 solves. All four curves end at 299.](cactus.png)

## What changed

The [archived patch](cryptominisat.patch) changes CryptoMiniSat. Ganak does not
apply it during a normal build. The experiment used two Release builds of Ganak
at `94f26d56` with Arjun at `c2c9b170` and CryptoMiniSat at `089ef7a2`.

* **Stock** used unmodified CryptoMiniSat.
* **Keep hint** skipped checking a local-search solution when the only consequence
  of success was retaining a clause. Debug builds still check the solution.
* **Sample** ran a deterministic pilot on passes with at least 4,096 clauses.
  It selected about 1/64 of the clause positions by hashing their indices and
  visited them first. If the number removed was less than 1/128 of the pilot size,
  the pass stopped. Otherwise it continued with the remaining positions. This
  changes the order even when the pass continues.
* **Combined** enabled both changes.

## Where the time went

* On **MC2024 187**, combined removed zero clauses across four pilots. Sparsification
  fell from 145 to 5 seconds and wall time from 293 to 149 seconds.
* On **MC2023 159**, combined finished in 1,741 seconds versus 2,197 for stock.
  This accounts for the extra solve at 30 minutes. Sparsification took about three
  seconds in both runs. Most of the difference arose during counting.
* On **MC2023 174**, combined saved 18 seconds in Arjun, but the decomposition
  width rose from 73 to 77 and decisions rose from about 65,000 to 1.18 million.
  Wall time increased from 433 to 641 seconds. The experiment cannot separate
  the effects of reordering clauses and stopping early across the full suite.

Of the 96 stock timeouts, 83 logged counting progress. Of these, 65 spent less
than three minutes in Arjun. Twelve other logs ended at a CaDiBack backbone call.
The remaining input, MC2024 114, reached tree decomposition. The run did not
measure two-hour coverage.

The five memory failures were MC2023 052 and MC2024 000, 007, 008 and 171.
Each of the 20 corresponding logs explicitly reported memory exhaustion.

## Reproducing the comparison

Use the [pinned revisions](revisions.txt). Keep a clean CryptoMiniSat checkout for
the control. In a separate checkout at the same revision, apply the patch before
building the experimental solver.

```sh
# Run in the experimental CryptoMiniSat checkout.
git checkout --detach 089ef7a2d14a8f4c3125ae2b1a7a8f10b3306557
git apply --check /path/to/ganak/scripts/data/prep4/cryptominisat.patch
git apply /path/to/ganak/scripts/data/prep4/cryptominisat.patch
```

The patch SHA-256 recorded by the job is
`92602a6d7e61f16d711f2108832769fa35db56fdf261f9e7b9625fb9a49173d8`.
Point each Ganak build's `FETCHCONTENT_SOURCE_DIR_CRYPTOMINISAT5` at the
corresponding checkout. Use separate build directories. Run each input on one
physical core with a 3,600-second wall limit and a 3.5 GiB address-space limit.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
# Set STOCK and EXPERIMENT to the two Ganak executables and CNF to the input.
for arm in stock keep_hint sample combined; do
    binary="$EXPERIMENT"
    if [ "$arm" = stock ]; then binary="$STOCK"; fi
    GANAK_PREP_ARM="$arm" timeout -s KILL 3600s prlimit --as=3758096384 -- \
        "$binary" --mode 0 --threads 1 --seed 0 --prob 0 --verb 1 "$CNF" \
        > "$arm.log" 2>&1
done
```

[Per-run measurements](results.csv) include all 1,600 runs. A blank field means
the corresponding statistic was unavailable. Sparsification totals include
only completed passes reported in the log. On interrupted runs a zero can mean
no completed pass was logged. Pilot passes count eligible sampled passes.
Primary probes count calls to the local-search check in the patched build.
