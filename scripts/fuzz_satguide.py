#!/usr/bin/env python3
"""Fuzz the SAT check of freshly opened branches (--satguide) against brute force.

Random CNFs made of a chain of dense blocks that share two vars with the next block, so they
have more than 20 vars (below that ganak does not search), many branches of the search have no
model, and they can still be counted exactly: brute force per block, then a product along the
chain. Unweighted, rational and complex weights, projected and not. The routes force the check on (`--satguide 2`), starve its conflict budget
so that it gives up, and make the adaptive switch (`--satguide 1`) flip every few decisions
and back off.
A non-zero exit code of ganak counts as a failure, and so does a run where no route ever made
a check.
usage: fuzz_satguide.py <ganak> [--num N] [--seed S]"""
import argparse, itertools, random, re, subprocess, sys, tempfile
from fractions import Fraction as Q
from pathlib import Path

# every direct counter off: the formula must reach the search
DIRECT_OFF = [x for o in ("groupedsweep", "frontierstates", "composework", "labelwork", "controlwork", "conditionwork",
                          "elimwork", "relationwork", "pricedwork", "finitework", "coveragework", "circuitwork",
                          "placementcnt") for x in ("--" + o, "0")]
ROUTES = (["--satguide", "0"],
          ["--arjun", "0", "--satguide", "2"],
          ["--satguide", "2"],
          ["--arjun", "0", "--satguide", "2", "--satguideconfl", "0"],
          ["--arjun", "0", "--satguide", "2", "--satguideconfl", "2"],
          ["--arjun", "0", "--satguide", "1", "--satguidewin", "1", "--satguidepct", "0"],
          ["--arjun", "0", "--satguide", "1", "--satguidewin", "3", "--satguidepct", "30"],
          ["--arjun", "0", "--satguide", "1", "--satguidewin", "2", "--satguidepct", "0", "--satguideconfl", "1"],
          ["--arjun", "0", "--satguide", "1", "--satguidewin", "2", "--satguidepct", "0", "--satguideunsat", "60",
           "--satguidemincalls", "1"],
          ["--arjun", "0", "--satguide", "1", "--satguidewin", "1", "--satguidepct", "0", "--satguideunsat", "101",
           "--satguidemincalls", "3", "--satguideconfl", "3"],
          ["--arjun", "0", "--satguide", "2", "--restart", "1", "--rstfirst", "20"],
          ["--arjun", "0", "--satguide", "2", "--cache", "0"],
          ["--arjun", "0", "--satguide", "2", "--satguideconfl", "1", "--polar", "1"])


def mul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def case(rng, k):
    mode = k % 3
    blocks = rng.randrange(3, 7)
    own, bridges, n = [], [], 0
    for b in range(blocks):
        size = rng.randrange(5, 9)
        own.append(list(range(n + 1, n + size + 1)))
        n += size
        if b + 1 < blocks:
            bridges.append([n + 1, n + 2])
            n += 2
    variables = list(range(1, n + 1))
    show = None
    if rng.randrange(4):
        hidden = {v for vs in own for v in vs if rng.randrange(5) < 3}
        show = [v for v in variables if v not in hidden]
    rows, block_rows = [], []
    for b in range(blocks):
        scope = own[b] + (bridges[b - 1] if b else []) + (bridges[b] if b + 1 < blocks else [])
        mine = []
        for _ in range(int(len(scope) * rng.uniform(1.2, 3.4))):
            clause = rng.sample(scope, rng.choice((2, 3, 3, 3, 4)))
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
    out = re.sub(r"\x1b\[[0-9;]*m", "", p.stdout)
    total = re.findall(r"^c s exact arb (?:int|frac) (.*)$", out, re.M)[0]
    stat = re.findall(r"guard call/sat/undef/confl/dec\s+(\d+) / (\d+) / (\d+)", out)
    back = re.findall(r"guard windows/on/switch/backoff\s*\d+ / \d+ / \d+ / (\d+)", out)
    calls = (tuple(map(int, stat[-1])) if stat else (0, 0, 0)) + (int(back[-1]) if back else 0,)
    if mode != 2:
        return (Q(total), Q(0)), calls
    real, imag = total.split(" + ")
    return (Q(real), Q(imag[:-1])), calls


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("binary")
    ap.add_argument("--num", type=int, default=300)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    out = Path("fuzz-satguide-out")
    bad, seen = 0, [0, 0, 0, 0]
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "f.cnf"
        for k in range(a.num):
            mode, n, rows, show, weights, own, bridges, block_rows = case(rng, k)
            want = expected(n, show, weights, own, bridges, block_rows)
            text = encode(n, rows, show, weights, mode)
            path.write_text(text)
            for options in ROUTES:
                try:
                    got, calls = run(a.binary, mode, options, path)
                    problem = None if got == want else f"got {got} want {want}"
                    seen = [x + y for x, y in zip(seen, calls)]
                except Exception as e:  # crash, assert, timeout, no count printed
                    problem = repr(e)
                if problem:
                    bad += 1
                    out.mkdir(exist_ok=True)
                    keep = out / f"seed{a.seed}-case{k}.cnf"
                    keep.write_text(text)
                    print(f"FAIL case {k} mode {mode} options {' '.join(options)}: {problem}\n  kept {keep}", flush=True)
            if (k + 1) % 50 == 0:
                print(f"{k + 1} cases, {bad} failures, checks {seen[0]} (model {seen[1]}, gave up {seen[2]}), back-offs {seen[3]}", flush=True)
    print(f"done: {a.num} cases, {bad} failures, checks {seen[0]} (model {seen[1]}, gave up {seen[2]}), back-offs {seen[3]}")
    if not seen[0] or not seen[1] or not seen[2] or not seen[3] or seen[0] == seen[1] + seen[2]:
        print("the checks were not exercised (need: some with a model, some without, some given up, some back-offs)")
        return 1
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
