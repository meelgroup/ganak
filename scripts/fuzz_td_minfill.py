#!/usr/bin/env python3
"""Fuzz the min-fill tree decomposition (--tdminfill) against brute force.

Random CNFs made of a chain of blocks that share two vars with the next block, so they have
more than 20 vars (below that ganak builds no TD) and can still be counted exactly: brute force
per block, then a product along the chain. Unweighted, rational and complex weights, projected
and not. `--tdminfill -N` makes ganak branch along the min-fill TD even where FlowCutter's is
as narrow. A non-zero exit code of ganak counts as a failure.
usage: fuzz_td_minfill.py <ganak> [--num N] [--seed S]"""
import argparse, itertools, random, re, subprocess, sys, tempfile
from fractions import Fraction as Q
from pathlib import Path

# every direct counter off: the formula must reach the search that the TD orders
DIRECT_OFF = [x for o in ("groupedsweep", "frontierstates", "composework", "labelwork", "controlwork", "conditionwork",
                          "elimwork", "relationwork", "pricedwork", "finitework", "coveragework", "circuitwork",
                          "placementcnt") for x in ("--" + o, "0")]
ROUTES = (["--tdminfill", "0"], [], ["--tdminfillgain", "0"], ["--tdminfill", "-4"], ["--arjun", "0", "--tdminfill", "-1"],
          ["--arjun", "0", "--tdminfill", "-8", "--tdminfillwork", "3000"],
          ["--arjun", "0", "--tdminfill", "-3", "--restart", "1", "--rstfirst", "20"])


def mul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def case(rng, k):
    mode = k % 3
    blocks = rng.randrange(3, 6)
    own, bridges, n = [], [], 0
    for b in range(blocks):
        size = rng.randrange(5, 8)
        own.append(list(range(n + 1, n + size + 1)))
        n += size
        if b + 1 < blocks:
            bridges.append([n + 1, n + 2])
            n += 2
    variables = list(range(1, n + 1))
    show = None
    if rng.randrange(2):
        hidden = {v for vs in own for v in vs if rng.randrange(3) == 0}
        show = [v for v in variables if v not in hidden]
    rows, block_rows = [], []
    for b in range(blocks):
        scope = own[b] + (bridges[b - 1] if b else []) + (bridges[b] if b + 1 < blocks else [])
        mine = []
        for _ in range(rng.randrange(len(scope), 2 * len(scope) + 1)):
            clause = rng.sample(scope, rng.randrange(2, 4))
            mine.append([v * rng.choice((-1, 1)) for v in clause])
        block_rows.append(mine)
        rows += mine
    weights = {}
    if mode:
        i = mode - 1
        kind = rng.randrange(3)

        def num():
            if kind == 0:
                return Q(rng.randrange(-3, 4))
            if kind == 1:
                return Q(rng.randrange(1, 8), 8)
            return Q(rng.randrange(-6, 7), rng.randrange(1, 8))
        for v in show or variables:
            if rng.randrange(4) == 0:
                continue
            weights[v], weights[-v] = (num(), i * num()), (num(), i * num())
    rng.shuffle(rows)
    return mode, n, rows, show, weights, own, bridges, block_rows


def expected(n, show, weights, own, bridges, block_rows):
    visible = set(range(1, n + 1) if show is None else show)

    def weight(lit):
        return weights.get(lit, (Q(1), Q(0)))

    # per block: bridge assignment on both sides -> sum of weights of its visible own assignments
    tables = []
    for b, vs in enumerate(own):
        left = bridges[b - 1] if b else []
        right = bridges[b] if b < len(bridges) else []
        shown = [v for v in vs if v in visible]
        table = {}
        for outer in itertools.product((False, True), repeat=len(left) + len(right)):
            fixed = dict(zip(left + right, outer))
            models = set()
            for inner in itertools.product((False, True), repeat=len(vs)):
                val = dict(fixed)
                val.update(zip(vs, inner))
                if all(any(val[abs(x)] == (x > 0) for x in row) for row in block_rows[b]):
                    models.add(tuple(v if val[v] else -v for v in shown))
            total = (Q(0), Q(0))
            for model in models:
                w = (Q(1), Q(0))
                for lit in model:
                    w = mul(w, weight(lit))
                total = add(total, w)
            table[outer] = total
        tables.append((len(left), table))
    # chain: state = assignment of the bridge to the right
    state = {(): (Q(1), Q(0))}
    for b, (nleft, table) in enumerate(tables):
        nxt = {}
        for outer, value in table.items():
            l, r = outer[:nleft], outer[nleft:]
            if l not in state:
                continue
            w = mul(state[l], value)
            for v, bit in zip(bridges[b] if b < len(bridges) else [], r):
                w = mul(w, weight(v if bit else -v))
            nxt[r] = add(nxt.get(r, (Q(0), Q(0))), w)
        state = nxt
    return state[()]


def encode(n, rows, show, weights, mode):
    lines = [f"p cnf {n} {len(rows)}"]
    if show is not None:
        lines.append("c p show " + " ".join(map(str, show)) + " 0")
    for lit, (a, b) in weights.items():
        value = str(a) if mode == 1 else f"{a}{'+' if b >= 0 else ''}{b}i"
        lines.append(f"c p weight {lit} {value} 0")
    lines += [" ".join(map(str, row)) + " 0" for row in rows]
    return "\n".join(lines) + "\n"


def run(binary, mode, options, path):
    cmd = [binary, "--mode", str(mode), "--verb", "1", *DIRECT_OFF, *options, str(path)]
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    if p.returncode:
        raise RuntimeError(f"exit code {p.returncode}: {' '.join(cmd)}\n{p.stdout[-600:]}\n{p.stderr[-600:]}")
    total = re.findall(r"^c s exact arb (?:int|frac) (.*)$", p.stdout, re.M)[0]
    used = re.findall(r"\[td\] min-fill runs: \d+ work: \d+ tw \d+ -> \d+ used: (\d)", p.stdout)
    if mode != 2:
        return (Q(total), Q(0)), used
    real, imag = total.split(" + ")
    return (Q(real), Q(imag[:-1])), used


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binary")
    ap.add_argument("--num", type=int, default=150)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    runs = with_td = replaced = nonzero = projected = 0
    with tempfile.TemporaryDirectory() as d:
        for k in range(a.num):
            mode, n, rows, show, weights, own, bridges, block_rows = case(rng, k)
            path = Path(d) / f"case-{k}.cnf"
            path.write_text(encode(n, rows, show, weights, mode))
            want = expected(n, show, weights, own, bridges, block_rows)
            nonzero += want != (0, 0)
            projected += show is not None
            for options in ROUTES:
                got, used = run(a.binary, mode, options, path)
                if got != want:
                    Path(f"fail-tdminfill-{a.seed}-{k}.cnf").write_text(path.read_text())
                    raise RuntimeError(f"WRONG COUNT case {k} seed {a.seed} mode {mode} {options}: got {got} expected {want}")
                runs += 1
                with_td += bool(used)
                replaced += "1" in used
    print(f"Passed {runs} runs on {a.num} formulas ({nonzero} with a non-zero count, {projected} projected); "
          f"{with_td} runs built a TD with min-fill candidates, {replaced} branched along a min-fill TD.")


main()
