# Selector moments on Trillium, job 3112554

Each build ran once on all 400 original MC 2023 and 2024 Track 1 inputs. The
control used develop at `ae355bb6`. The candidate used `d8caa48d` with the
then-experimental flag `--selectormoments 1`. Both ran with
`--mode 0 --threads 1 --seed 0 --prob 0 --verb 1`, one physical core per
process, a 3.5 GiB address-space limit and a 7,200 s wall-clock cutoff. The
one-hour score uses the same runs.

The separate flag has since been removed. The default `--groupedsweep 1`
now includes moments for eligible repeated blocks. See the [original
benchmark and cactus plot](https://github.com/meelgroup/ganak/pull/145#issuecomment-7702805959).

| Deadline | Stock | Moments enabled | Gains | Losses |
|---|---:|---:|---:|---:|
| 60 min | 298 | 301 | 3 | 0 |
| 120 min | 302 | 305 | 3 | 0 |

The new method ran on exactly three inputs. All three timed out on stock.

| MC 2024 Track 1 | Moments wall time | Peak RSS |
|---|---:|---:|
| 102 | 12.2636 s | 23,976 KiB |
| 106 | 6.6679 s | 23,972 KiB |
| 111 | 0.4037 s | 23,972 KiB |

The log and count checks covered all 800 runs. Both builds returned identical
counts on their 302 shared solves. Their total wall times on those solves
were 62,664.6 s and 62,711.6 s respectively (+0.08%). A single run per build
cannot resolve a difference that small. Both builds exhausted memory on the
same five inputs. The remaining 90 timeouts were common to both.

No archived reference was available for the three gains. Each matched the
standalone prototype and a separate direct subset calculation in full. That
check enumerated all 65,536 assignments to one block's 16 feature variables,
accumulated signed frequencies of the one-block counts over the grouped row
subsets and evaluated the resulting powers with GMP. It used the same
inclusion-exclusion identity without the separator or moment expansion.

[Paired measurements](by-input.csv) include wall times for all outcomes.
The change column is the candidate time minus stock time in seconds for
shared solves. The hash is SHA-256 of the decimal model count when solved.
