# Trillium job 3099495

The [four configurations](../README.md) ran once on each of 400 original
MC2023/2024 Track 1 inputs. The job used the standalone prototype on Ganak
`94f26d56` with patch SHA-256
`b7f3fb5ec0f253c0ca94614f7665ec8b540a60ad8a74a81e5cb3743755696692`.
The cache implementation on this branch was subsequently refactored.

| Configuration | Solved by 60 min | Solved by 120 min | Two-hour timeouts | Memory errors |
|---|---:|---:|---:|---:|
| Stock | 298 | 302 | 93 | 5 |
| Backbone cap | 286 | 294 | 101 | 5 |
| Cap + coloring | 296 | 300 | 95 | 5 |
| Cap + coloring + memo | 296 | 300 | 95 | 5 |

All 1,600 runs were accounted for. The same five inputs exhausted the 3.5 GiB
address-space limit in every configuration. No counts disagreed across arms
or with available references. Some inputs lack a saved reference.

![Hard end of the cactus plot and net solves relative to the preceding configuration](cactus.png)

## Findings

- **Cache.** Memo and combined solved identical sets at both deadlines. On
  the 126 solved cases with logged probes, summed wall time rose from
  21,261 to 21,544 seconds. MC2023 156 was a useful exception. The cache
  hit 3,632,788 times in 3,643,339 probes and sweep CPU time dropped from
  29.95 to 11.37 seconds.
- **Backbone.** The 20,000-conflict cap gained three solves and lost eleven
  at two hours. All eleven losses reported zero backbone units with the cap
  and at least 729 with stock. None of the eight stock timeouts whose logs
  ended at a CaDiBack call were solved by the cap alone.
- **Coloring.** Adding the two coloring options to the capped configuration
  gained ten solves at one hour and six at two hours, with no losses. Eight
  and three of the respective gains had reference counts. The next comparison
  should enable those options on stock with the original backbone settings.

[Paired scores](deadlines.csv) exclude the five error pairs.
[Per-input measurements](by-input.csv) include all 400 inputs. The
`reference` flag indicates availability of a saved count. Each `*_vs_*`
column records the change in solved status at the indicated deadline in
seconds (+1 gain, -1 loss, 0 unchanged). Check the status columns for errors.
`bb` sums reported backbone units, `direct` denotes a completed direct
coloring count, and `vars`, `tw` and `dec` are the last logged variable
count, treewidth and decisions in thousands. The last memo sample on a
timeout can be incomplete. Missing log entries can leave totals at zero.
