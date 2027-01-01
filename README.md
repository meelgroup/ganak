[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
![build](https://github.com/meelgroup/ganak/workflows/build/badge.svg)

# Ganak, A High-Performance Versatile Model Counter
Ganak is a state-of-the art model counter that won _all_
available awards at the 2024 and 2025 Model Counting Competitions. It can count over _any_
field, including but not limited to integers, rationals, complex numbers,
integers modulo prime, and polynomials over a finite field.

It can run in probabilistic mode (default), non-probabilistic mode (`--prob 0`),
and approximate counting mode (`--appmct <timeout>`), where it switches to
[ApproxMC](https://github.com/meelgroup/approxmc/) after a predetermined timeout.

Ganak can also compile its search into a d-DNNF circuit (`--compile`), which
the bundled `bdnnf` tool queries for counts under assumptions, samples,
models and more; see [below](#compiling-to-a-d-dnnf-circuit).

To read more about Ganak-specific ideas, refer to [our newer
paper](https://www.msoos.org/wordpress/wp-content/uploads/2025/05/ganak2.pdf),
and our [older paper](https://www.ijcai.org/proceedings/2019/0163.pdf). You
can also check out our presentation
[PDF here](https://github.com/meelgroup/ganak-presentation/blob/main/ganak2-jul24-cav2025-zagreb.pdf).
Note that Ganak employs many ideas by many people. See AUTHORS for a list.

## Getting Ganak
You can use Ganak online, straight [from your
browser](https://meelgroup.github.io/ganak/)

Use of the [release binaries](https://github.com/meelgroup/ganak/releases) is
_strongly_ encouraged, as Ganak requires a specific set of libraries to be
installed. Each release archive (Linux, Mac, Windows) contains three ready-to-run
binaries: `ganak`, `bdnnf`, the query tool for circuits compiled with `ganak
--compile` (see [below](#querying-the-circuit-bdnnf)), and `ganak-model` (see
[below](#probabilistic-models-ganak-model)). They contain [KaHyPar](https://github.com/meelgroup/kahypar), so they
are under the GPLv3, while Ganak's source code is MIT. The second best thing to use is Nix. Simply [install
nix](https://nixos.org/download/) and then:
```bash
nix shell github:meelgroup/ganak#ganak
```

Then you will have `ganak` binary available and ready to use.

If this is somehow not what you want, you can also build it. See
[BUILDING.md](BUILDING.md) for all the ways to build Ganak (dynamic, static,
Python, WebAssembly), and the [GitHub
Action](https://github.com/meelgroup/ganak/actions/workflows/build.yml) for the
specific set of steps.

## Usage
Ganak takes a CNF in a special, DIMACS-like format as specified by the model
counting competition
[guidelines](https://mccompetition.org/assets/files/mccomp_format_24.pdf).
Basically, the format is as follows:
```plaintext
c t pwmc
p cnf 3 2
c p weight 1 0.3 0
c p weight -1 0.8 0
1 2 3 0
-1 2 0
c p show 1 2 0
```
The first line says it's a projected weighted model counting instance. The
second line says it has 3 variables and 2 clauses. The third and fourth lines
specify the weights of the variables 1. The weight of the literal 1 is 0.3 and
the weight of the literal -1 is 0.8. The weight of all unspecified variables is
1 for both positive and negative literals.

The last line says that the projection set of the counter is only variables 1
and 2. If no projection set is given, then the counter does an unprojected
count, i.e. all variables are assumed to be in the projection set.

### Accepted header directives

| Directive | Meaning |
|-----------|---------|
| `c t mc` | Unweighted, unprojected model counting (default) |
| `c t pmc` | Unweighted projected model counting |
| `c t wmc` | Weighted model counting |
| `c t wpmc` / `c t pwmc` | Weighted projected model counting (aliases) |
| `c p show v1 v2 ... 0` | Projection (sampling) set |
| `c p weight L W 0` | Weight `W` for literal `L` (positive or negative integer) |

`c t wmc` and `c t pwmc` require a weighted field generator (i.e. not
`--mode 0`); otherwise the parser will reject the file.

### Useful options
You can run the system with the `--fast` flag when you expect the counting
to take no more than 5 minutes. In these cases, `--fast` will terminate faster.

### Python package (pyganak)

Ganak is available as a Python package on [PyPI](https://pypi.org/project/pyganak/):

```bash
pip install pyganak
```

Pre-built wheels are available for Linux (x86-64, ARM64) and macOS (Apple Silicon, Intel).

#### Unweighted counting

```python
from pyganak import Counter

c = Counter()
c.add_clause([1, 2])      # x1 OR x2
c.add_clause([-1, 2])     # NOT x1 OR x2
print(c.count())          # → 2  (exact Python int, arbitrary precision)
```

#### Weighted counting

```python
from pyganak import WeightedCounter

c = WeightedCounter()
c.add_clause([1, 2])           # x1 OR x2

# Set weights for both polarities of each variable.
c.set_lit_weight( 1, 0.3)     # weight of  x1 = 0.3
c.set_lit_weight(-1, 0.7)     # weight of ¬x1 = 0.7
c.set_lit_weight( 2, 0.4)     # weight of  x2 = 0.4
c.set_lit_weight(-2, 0.6)     # weight of ¬x2 = 0.6

# Models: (T,T)=0.12  (T,F)=0.18  (F,T)=0.28  → total=0.58
print(c.count())               # → 0.58  (Python float)
```

Weights are supplied as Python `float` (double) values.  Internally,
`WeightedCounter` uses [MPFR](https://www.mpfr.org/) floating-point
arithmetic at configurable precision (default 128 bits, roughly 38 significant
decimal digits).  However, because floating-point arithmetic is **not
associative**, the result is a high-precision approximation rather than an
exact value — the order in which terms are accumulated can affect the last few
bits of the result.  For exact rational weighted counting use `--mode 1` from
the command line (or the C++ library with `FGenMpq`).

The `prec` constructor argument controls the MPFR precision in bits:

```python
c = WeightedCounter(prec=256)   # 256-bit internal precision
```

### Direct counting options

Besides the normal Arjun → d-DNNF search path, Ganak has counters that recognize
structure and count it directly. A counter that does not recognize its
structure, or runs out of budget, it stops, and counting continues normally.

These try the whole input before preprocessing, in this order (unw =
unweighted, w = weighted, proj = projected):

| Option | Input | Counts |
| --- | --- | --- |
| [`--hammingwork`](src/direct_count/project/project_hamming.hpp) | unw, w, proj | Projections confined to a certified Hamming-distance range |
| [`--thresholdwork`](src/direct_count/project/project_threshold.hpp) | unw, w, proj | Projections that reach the rest of the CNF through a few threshold outputs |
| [`--projectwork`](src/direct_count/project/project_enum.hpp) | unw, w, proj | At most 8192 projected models, by enumeration (off by default) |
| [`--comparisonwork`](src/direct_count/labels/README.md#signed-comparisons) | unw | Complementary four-literal clauses with verified reflections |
| [`--placementcnt`](src/direct_count/placement/placement_count.hpp) | unw | Labeled exact covers: Sudoku, Latin squares |
| [`--groupedsweep`](src/direct_count/frontier/grouped_sweep.hpp) | unw | Selector blocks, clause groups with equal scope |
| [`--relationwork`](src/direct_count/relations/README.md) | unw | Set-valued choices, label symmetries |
| [`--labelwork`](src/direct_count/labels/README.md) | unw | Label grids, Latin-square orbits, permutation orders, two-bit colorings |
| [`--finitework`](src/direct_count/finite_domain/README.md) | unw | Finite domains: colorings, small CSPs |
| [`--circuitwork`](src/direct_count/circuit/README.md) | unw, proj | Affine constraints, circuits |
| [`--polaritywork`, `--polaritylaterwork`, `--polaritydec`](src/direct_count/polarity/count.hpp) | unw, proj | Hidden variables that clauses force one way only: encodings of pseudo-Boolean constraints (knapsack, auctions). A short attempt before preprocessing; a long one if the search then passes `--polaritydec` decisions |
| [`--coveragework`](src/direct_count/coverage/README.md) | unw | Local models across crossing clauses |
| [`--composework`](src/direct_count/composition/README.md) | unw | Components, each by one of the other counters |
| [`--controlwork`](src/direct_count/control/README.md) | unw | Guarded clauses, feasible guard patterns |
| [`--elimwork`](src/direct_count/elimination/README.md) | unw | Variable elimination, circuits with narrow supports |
| [`--pricedwork`](src/direct_count/priced/README.md) | w, proj | Rational and complex weights |
| [`--conditionwork`](src/direct_count/control/README.md) | unw | Shared guards, SAT prefixes, ordered words, residual diagrams |


These count components during search:

| Option | Input | Counts |
| --- | --- | --- |
| [`--frontierstates`](src/direct_count/frontier/frontier.hpp) | unw, w | Small components, by tables |
| [`--groupedsweep`](src/direct_count/frontier/grouped_sweep.hpp) | unw, w | Components with over 64 clauses |
| [`--buddy`](src/buddy-2.4/) | unw, w | Small components, by BDDs (off by default) |


Exact weighted modes distinguish zero total weight from
unsatisfiability. On a zero result from the general solver with ambiguous
weights, a separate feasibility check can return `s UNKNOWN` if it reaches
its conflict or input limit. This status leaves the numerical result intact.

## Weights and fields
It is _highly_ encouraged to give both the positive and the negative literal's
weight, e.g. `1` and `-1`:
```plain
c p weight 1 0.3 0
c p weight -1 0.8 0
```

This is important because different counters have different defaults,
so in order to have consistent results, you must specify the weights of
both the positive and the negative literals.

There are many different ways you can specify the weights, the following are
all valid:
```plain
c p weight 1 1/4 0
c p weight -1 3e-5 0
c p weight 2 -9 0
c p weight -2 -3.4e5 0
```

Notice that in `--mode 1` Ganak will give exact rational counts, so you can
_always_ be sure that the count is exact. This is _very_ unlike all other
counters, which use floating point numbers to represent the weights, and
therefore you can only guess whether the value they show is correct or not.
While many claim to have "infinite precision", in reality, only their error
can be shown to be potentially infinite.

### Supported fields

| Mode | Field | Weight format example | Notes |
|------|-------|-----------------------|-------|
| 0 | Integer | _unweighted_ | Default; weights not supported. Supports `--appmct` |
| 1 | Rational (exact) | `c p weight 1 1/4 0` | No floating-point error |
| 2 | Complex rational | `c p weight 9 1/2+4i 0` | Must give both parts: `a+bi` or `a-bi` |
| 3 | Polynomial over rationals | `c p weight 9 1/2*x0+4*x1+2 0` | Requires `--npolyvars N` |
| 4 | Parity (mod 2) | `c p weight 1 1 0` | |
| 5 | Integer mod prime | `c p weight 1 3 0` | Requires `--prime X` |
| 6 | Complex float (MPFR) | `c p weight 9 1/2+4i 0` | Must give both parts: `a+bi` or `a-bi`; see `--mpfrprec` |
| 7 | Real float (MPFR) | `c p weight 1 0.3 0` | See `--mpfrprec` |
| 13 | Laurent polynomial over rationals | `c p weight 9 1/2*z0^2-3*z1^-1 0` | Requires `--npolyvars N`; exponents may be negative. See [LAURENT-POLYNOMIALS.md](LAURENT-POLYNOMIALS.md) |

You can also write your own field by implementing the `Field` and `FieldGen`
interfaces. Absolutely _any_ field will work, and it's as easy as implementing
`+,-,*` and `/` operators, and the `0` and `1` constants. It's a fun
exercise to do.

## Compiling to a d-DNNF circuit

Ganak can compile its search trace into a
[d-DNNF](https://en.wikipedia.org/wiki/Decision-DNNF) circuit, for reuse in
repeated queries, model enumeration, or functional synthesis. The circuit is
written in BDNNF, a compact binary format that is streamed to disk as Ganak
runs and can be queried without loading it into memory. See
[spec-bdnnf.md](spec-bdnnf.md) for the format.

Compiling still prints the count:

```bash
./ganak --compile out.bdnnf in.cnf
```

### Querying the circuit: `bdnnf`

`bdnnf` answers queries on the circuit. It is in every [release
archive](https://github.com/meelgroup/ganak/releases), next to `ganak`. Weights come from `--cnf`; the
projection set is stored in the circuit. Queries take `--assume L1,L2,...` to
condition on literals.

| Command | What it does |
|---|---|
| `count` | weighted, projected model count |
| `sample -n N` | weighted (or uniform) random models |
| `enum [-n N] [--start I]` | the models, in a fixed order; resumes from model I |
| `lits` | the count of the models containing each literal |
| `core` | literals true in every model (core; negated: dead) |
| `batch FILE [--sat]` | a count (or SAT) per line of literals, many per pass |
| `atomic [--cross]` | sets of vars equal (or opposite) in every model |
| `opt --obj F [-k K] [--min]` | the k best models under a sum of literal values |
| `twise -t T` | samples covering every satisfiable t-tuple of literals |
| `twise-check FILE` | check that samples cover every satisfiable t-tuple |
| `stream` | the queries above, one per stdin line, circuit held in memory |
| `verify` | check the format and every property the file claims |
| `compact OUT` | drop the nodes the root does not reach, merge identical ones |
| `dump`, `dot`, `to-d4` | text form, Graphviz rendering, d4 `.nnf` for legacy tools |

```bash
./bdnnf count out.bdnnf --cnf in.cnf --assume 3,-5
./bdnnf sample out.bdnnf -n 100 --cnf in.cnf
```

See [BDNNF-TOOL.md](BDNNF-TOOL.md) for all options, and its [comparison with
ddnnife](BDNNF-TOOL.md#comparison-with-ddnnife) for how the commands correspond
to those of [ddnnife](https://github.com/practical-kc/ddnnife).

### Certified counts: `certify`

Ganak can prove its count. A small checker, itself proven correct in
[Lean 4](https://lean-lang.org), verifies the proof, so you don't have to trust Ganak:

```bash
(cd lean && lake build)     # once: builds the checker
./ganak --compile out.bdnnf --uncompressed --certify out.proof in.cnf
lean/.lake/build/bin/certify in.cnf out.bdnnf out.proof out.proof.arjun
```

The checker prints `s CERTIFIED` and the count. Projected counts work, and so do weighted
ones, with `--mode 1` or `2`. The proof does not depend on the weights: change them in the
CNF, and the same proof still checks.

There are two proofs: `out.proof` shows that the circuit misses no model of the preprocessed
CNF ([format](spec-proof.md)), and `out.proof.arjun` that preprocessing kept the models of the
input ([format](https://github.com/meelgroup/arjun/blob/master/spec-certify.md)).

### One certificate: `--unicert`

For unweighted counts, projected or not, Ganak can also write one certificate of the count, that covers preprocessing, too:

```bash
./ganak --unicert out.cert in.cnf
check-arjun out.cert in.cnf        # PROVEN and the count
```

It is for [a generic checker](https://github.com/chris-ai1/model-counting-proof-language), that knows nothing about circuits or
preprocessing: a certificate calls functions of a library that is proven in Lean. The search is the same as with `--compile`,
but no circuit is written. If the name ends in `.gz`, the certificate is compressed with `gzip`; the checker reads that, too. It is
compressed when it is complete, so while Ganak runs, the temporary file `out.cert.gz.tmp` has the plain text.

The direct counters, which count some inputs without the search, still run. Their counts have two kinds of proof so far. The
first is by tables: the checker takes the variables out of the clauses one by one, as dynamic programming over a tree decomposition does.
This does not follow what the counter did, so it is there for all of them, but only if the tables stay small: no table with
more than `--unicertwidth` variables (default 22), and at most `--unicertcells` numbers in all tables together (default 2^30,
a few minutes for the checker). Then the certificate starts with `library tables`, and the checker is `check-tables`, which
also knows all of `check-arjun`:

```bash
head -c 14 out.cert                # library arjun, or library tables
check-tables out.cert in.cnf       # PROVEN and the count
```

The second is by decision diagrams, for projected inputs whose hidden variables are forced one way only, which the polarity
counter counts (PBLib-style encodings of pseudo-Boolean constraints). It is tried if there is no proof by tables. The
certificate has a diagram for each clause, joins them, takes each hidden variable out, and counts the last diagram. It has
every diagram and one step for each pair of nodes, at most `--unicertsteps` nodes and steps (default 2^27, a few GB and about
a minute for the checker, which holds the last diagram in memory). This certificate starts with `library ganak`, and the
checker is `check-ganak`.

If a direct counter counts and there is no such proof, `out.cert` is not written (a file of that name from an earlier run is
removed), and the output has the lines `c o [unicert] UNCERTIFIED: ...` and `c s certificate none`. With `--unicertstrict 1`,
a direct counter only runs if one of these proofs is there: otherwise the search counts, and the certificate is written.

## Probabilistic models: `ganak-model`

`ganak-model` turns a readable probabilistic model into a weighted projected
CNF, and with `--solve` computes its probabilities exactly with Ganak. Events
are independent, everything else is defined from them:

```
event eng1 "Engine 1 shuts down" 2e-5
event eng2 "Engine 2 shuts down" 2e-5
event dual "Both engines lost"   1e-7
eng1_out = eng1 | dual
eng2_out = eng2 | dual
no_thrust = eng1_out & eng2_out
query no_thrust
query dual given no_thrust
require no_thrust < 1e-8
```

```bash
./ganak-model --solve model.gm          # exact answers, requirements PASS/FAIL
./ganak-model model.gm -o model.cnf     # the CNF, for ganak --compile and bdnnf
```

Here the requirement fails: the common cause `dual` (1e-7) dominates both
engines failing independently (4e-10).

The language also has `choice` variables, `flip(p)`, `if-then-else`,
`atleast/atmost/exactly k of`, noisy-OR `rule`s and `constraint`s; see
[spec-ganak-model.md](spec-ganak-model.md) and the
[examples](examples/models/). The web page has an editor for it that draws the
model, conditions on evidence by clicking nodes, and shows how much each event moves
an outcome, all from the d-DNNF Ganak compiles.

## Counting modes

### Probabilistic counting
By default, Ganak uses a probabilistic caching of component counts, which means
that in extremely rare cases, often less than 1 case per billion (depending on the
problem), it can return incorrect count. The probability of the wrong count is displayed
at the end of solving with:
```plaintext
c s pac guarantees epsilon: 0 delta: 6.45757296e-10
```
which means that the probability of the wrong count is at most
`6.45757296e-10`, i.e. less than 1 in a billion.

If you must have a non-probabilistic count, you can use the `--prob 0` flag.

### Approximate counting
Ganak integrate ApproxMC and can switch to approximate counting after a timeout.
This is done by using the `--appmct` flag. For example, if you want to run
Ganak for 1000 seconds and then switch to approximate counting, you can do:
```plaintext
./ganak --appmct 1000 --mode 0 <file>
```

Note that this can _only_ be used with `--mode 0`, i.e. in unweighted
counting.

## Using as a Library
Ganak can be used as a library. The file `src/readme_examples/example.cpp` gives an example of
how to use Ganak as a library. Let's go through it step by step:
```cpp
  std::unique_ptr<CMSat::FieldGen> fg = std::make_unique<ArjunNS::FGenMpq>();
  ArjunNS::SimplifiedCNF cnf(fg);
  cnf.new_vars(10);
  vector<CMSat::Lit> cl;
  cl.push_back(mklit(1));
  cl.push_back(mklit(2));
  cnf.add_clause(cl);
  cnf.set_weighted(true);
  cnf.set_lit_weight(mklit(4), ArjunNS::FMpq(10));
  cnf.set_lit_weight(mklit(-4), ArjunNS::FMpq(1));
  cnf.set_sampl_vars(vector<uint32_t>{mklit(1).var(), mklit(2).var(), mklit(4).var()});

  run_arjun(cnf);
  conf.verb = 0;
  Ganak counter(conf, fg);
  setup_ganak(cnf, counter);

  auto cnt = cnf.get_multiplier_weight()->dup();
  if (!cnf.get_multiplier_weight()->is_zero()) *cnt *= *counter.count();
  cout << "count is: " << std::fixed << *cnt << endl;
```

Here, we first create the mathematical field we'll be counting over. In this
case, we use the field of rationals. Then we create a CNF with 10 variables and
the clause `(x1 v x2)`, with a projection set of `(x1,x2,x4)`. This CNF has a
count of 33, because over (x1,x2) there are 3 solutions, and for each solution,
x4 can be either true or false, with a combined weight of 11 (=10+1). This
makes it a total count of 3 * 11 = 33. We then push this CNF through Arjun's
simplification, and then through Ganak's counting, finally, we combine these
two systems' counts to get the final count.

## Fuzzing
We use the [SharpVelvet](https://github.com/meelgroup/SharpVelvet) model counter
fuzzer, developed by [Anna Latour](https://scholar.google.com/citations?user=nf5lfegAAAAJ&hl=nl)
to check correctness of Ganak.

Ganak is also checked continuously with
[count_fuzzer](https://github.com/meelgroup/count_fuzzer), which
cross-checks counts and compiled circuits over random option combinations.

## How to Cite
```
@inproceedings{SM2025,
title={Engineering an Efficient Probabilistic Exact Model Counter},
author={Soos, Mate and Meel, Kuldeep S.},
booktitle={Proceedings of the International Conference on Computer Aided Verification (CAV)}
year={2025}
}

@inproceedings{SRSM19,
title={GANAK: A Scalable Probabilistic Exact Model Counter},
author={Sharma, Shubham and  Roy, Subhajit and  Soos, Mate and  Meel, Kuldeep S.},
booktitle={Proceedings of International Joint Conference on Artificial Intelligence (IJCAI)},
year={2019}
}
```
