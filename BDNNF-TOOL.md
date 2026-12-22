# bdnnf: queries on Ganak's d-DNNF circuits

`bdnnf` answers queries on the circuits `ganak --compile` writes, in the BDNNF
format ([spec-bdnnf.md](spec-bdnnf.md)). Its query set follows
[ddnnife](https://github.com/practical-kc/ddnnife) by Sundermann, Raab, Heß,
Thüm and Schaefer [[1]](#references); see the [comparison](#comparison-with-ddnnife)
below.

```shell
./ganak --compile out.bdnnf in.cnf
./bdnnf count out.bdnnf
./bdnnf sample out.bdnnf -n 100 --cnf in.cnf --assume 3,-5
```

## Usage

`bdnnf <command> <in.bdnnf> [options]`. Common options:

- `--cnf in.cnf`: literal weights (`c p weight`) for weighted queries (for
  `verify` it means something else, see below). The
  projection set is stored in the circuit; a CNF with a different one is refused.
  Commands that print models also check each one against the CNF's clauses.
- `--assume L1,L2,...`: condition the query on literals of projection variables.
- `--cache GB` (default 5): queries that make many passes (`batch`, `atomic`,
  `twise`, `sample`, `enum`, `stream`) keep the circuit in memory if the file is
  at most this many GB; `--cache 0` never does, and memory stays bounded.

Models are printed as DIMACS lines over the projection variables (`--full`:
all variables). Otherwise the tools stream the file, keeping a few values per node.

| Command | What it does |
|---|---|
| `count` | (weighted, projected) model count |
| `sample [-n N] [--seed S] [-o out]` | random models, by weight (uniform when unweighted) |
| `enum [-n N] [--start I] [-o out]` | models in a fixed order; `--start` resumes from model I |
| `lits` | for each literal, the count of the models containing it |
| `core` | literals true in every model (core; negated: dead) |
| `batch FILE [--sat]` | one count (or SAT/UNSAT) per line of literals in FILE |
| `atomic [--cross]` | sets of variables equal (with `--cross`: or opposite) in every model |
| `opt --obj FILE [-k K] [--min]` | the k best models under a sum of per-literal values (`literal value` lines) |
| `twise [-t T] [--seed S] [-o out]` | samples covering every satisfiable t-tuple of literals |
| `twise-check SAMPLES [-t T]` | check that samples (any tool's) cover every satisfiable t-tuple |
| `stream` | a stream of the queries above from stdin, one per line, the circuit opened once |
| `verify [--cnf F]... [--expect-count N] [-q]` | check the format and every property the file claims;  |
| `certify --cnf F [--proof P]` | prove that the circuit has exactly the models of F and print their number, and write the proof for the Lean checker (`lean/`); F unprojected, compiled with `ganak --arjun 0` |
| `verify-proof --cnf F [--circuit C]` | check each step of a proof: of `ganak --lrat`, or with its circuit C of `ganak --certify` and `certify --proof` |
| `trim-proof --cnf F OUT` | drop the steps of a proof that are not needed |
| `dump-proof [OUT]` | a binary proof as text, see [spec-proof.md](spec-proof.md) |
| `to-cpog --cnf F --proof P [OUT]` | the circuit and its proof P (`ganak --certify`, `certify --proof`) as a CPOG file, for [its checkers](https://github.com/rebryant/cpog) |
| `verify-cpog --cnf F` | check each step of a CPOG file, and print its model count |
| `compact OUT` | drop the nodes the root does not reach, merge structurally identical ones |
| `stats` | the circuit's shape as `key value` lines: node kinds, arcs, literals, depth, shared and dead nodes, definitions, frames |
| `dump`, `dot`, `to-d4` | text form, Graphviz rendering, d4 `.nnf` |


## Comparison with ddnnife

ddnnife [[1]](#references) is a d-DNNF reasoner for feature-model analysis; the
queries of `bdnnf` were modelled on it. The table maps ddnnife's CLI and stream
operations to `bdnnf`.

| ddnnife | bdnnf | Notes |
|---|---|---|
| `count -a A` | `count --assume A` | |
| `count` with literals | `lits --assume A` | all literals at once |
| `count-features` | `lits` | |
| `count-queries FILE` | `batch FILE` | ddnnife: threads; bdnnf: 64 per pass |
| `sat FILE` | `batch FILE --sat` | |
| `core` | `core` | |
| `atomic-sets [--cross]` | `atomic [--cross]` | ddnnife can restrict candidates |
| `anomalies` | `core`, `atomic` | |
| `urs -n N -s S` | `sample -n N --seed S` | |
| stream `enum` | `enum -n N --start I` | bdnnf resumes by index |
| `t-wise -t T` | `twise -t T` | different algorithms; ddnnife can restrict literals |
| `t-wise-check` | `twise-check SAMPLES` | |
| stream fitness, top-k | `opt --obj FILE -k K` | |
| `stream`, `stream-queries` | `stream` | different syntax; ddnnife recounts incrementally |
| stream `v` | partly | `lits`, `core` cover all variables |
| `mermaid` | `dot` | |
| `statistics` | — | |
| `to-cnf` | — | |
| `--save-ddnnf` (c2d) | `to-d4` (d4) | |
| input: c2d/d4 `.nnf`, CNF via d4 | input: BDNNF | |
| Rust, Python, Kotlin APIs | — | |


Differences in scope: Ganak's circuits can be weighted and projected, so
`bdnnf` takes literal weights and a projection set, and completes models over
the variables Ganak's preprocessing defined away (spec, section 1.1). ddnnife
works on smooth circuits and smooths d4 input when loading it; `bdnnf` smooths
while evaluating.

## References

[1] Chico Sundermann, Heiko Raab, Tobias Heß, Thomas Thüm and Ina Schaefer.
*Reusing d-DNNFs for Efficient Feature-Model Counting.* ACM Transactions on
Software Engineering and Methodology (TOSEM), 2024.
Preprint: [arXiv:2303.12383](https://arxiv.org/abs/2303.12383).
Tool: [github.com/practical-kc/ddnnife](https://github.com/practical-kc/ddnnife).
