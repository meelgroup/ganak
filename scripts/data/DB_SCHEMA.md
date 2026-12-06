# `data` table of build/data/data.sqlite3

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
| `hc_ran` / `hc_result` | `--hc`: hyper-cut ran / what came of it: `ok`, `size-limit`, `budget-at-top`, `flat-cut`, `nothing-cut`, or why it did not run: `td-guides`, `td-ran` |
| `hc_calls` / `hc_max_depth` / `hc_budget_depth` / `hc_time` | KaHyPar bisections / deepest depth that cut something / depth where the work budget ran out (-1 = never) / time |
| `hc_top_cut` / `hc_top_he` / `hc_vars_cut` / `hc_cut_per_depth` / `hc_weight` | Top bisection: cut vars / hyperedges; vars with an HC score, and per depth (`a,b,c`); HC weight used (0 = HC does not guide) |
| `br_hc_obeyed_pct` / `br_hc_flat_pct` / `br_hc_used_pct` / `br_share_hc` | Like the `br_td_*`: % decisions picking a var with the best HC score / % where all tied / % decisions with the HC score in use / avg HC share of the score. Before this, `br_share_td` included HC and `br_td_*` counted a TD that gave no score |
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

