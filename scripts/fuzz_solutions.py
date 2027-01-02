#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Fuzz the route that sums the weights of few solutions (`[solutions]` in
src/direct_count/root_count.cpp) through the CLI.

Random CNFs of parity constraints and clauses with no, few or many solutions,
mostly weighted and some with a projection, are counted by ganak (--mode 0 or
1) and by enumeration of all assignments. Failing inputs are kept in
fuzz-solutions-out/.
"""

import argparse
from fractions import Fraction as Q
import itertools
from pathlib import Path
import random
import re
import subprocess
import tempfile

WEIGHTS = [Q(0), Q(1), Q(1, 2), Q(1, 3), Q(2, 3), Q(2), Q(-1), Q(3, 7), Q(5, 4), Q(1, 10), Q(288, 1000)]


def oracle(n, rows, show, weights):
    """Sum of the weights of the distinct visible assignments with an extension."""
    seen = set()
    total = Q(0)
    for bits in itertools.product((False, True), repeat=n):
        if not all(any(bits[abs(x) - 1] == (x > 0) for x in row) for row in rows):
            continue
        key = tuple(bits[v - 1] for v in show)
        if key in seen:
            continue
        seen.add(key)
        term = Q(1)
        for v in show:
            term *= weights.get(v if bits[v - 1] else -v, Q(1))
        total += term
    return total


def parity(variables, odd):
    """The clauses of: an odd (or even) number of the variables is true."""
    rows = []
    for signs in itertools.product((1, -1), repeat=len(variables)):
        # a clause excludes the assignment that makes all its literals false
        if (sum(s > 0 for s in signs) % 2 == 1) == odd:
            continue
        rows.append([-s * v for s, v in zip(signs, variables)])
    return rows


def generate(rng):
    n = rng.randrange(1, 15)
    hidden = [rng.random() < 0.5 for _ in range(n)]
    rows = []
    # Constraints that the hidden assignment satisfies, so few solutions are left...
    for _ in range(rng.randrange(0, n + 3)):
        size = rng.randrange(3, 6) if rng.random() < 0.8 else rng.randrange(1, 4)
        variables = rng.sample(range(1, n + 1), min(n, size))
        rows += parity(variables, sum(hidden[v - 1] for v in variables) % 2 == 1)
    for _ in range(rng.randrange(0, n + 1)):
        row = [v if rng.random() < 0.5 else -v for v in rng.sample(range(1, n + 1), rng.randrange(1, min(n, 3) + 1))]
        if any(hidden[abs(x) - 1] == (x > 0) for x in row):
            rows.append(row)
    # ... and sometimes one that it does not.
    if rng.random() < 0.15:
        variables = rng.sample(range(1, n + 1), rng.randrange(1, min(n, 3) + 1))
        rows += parity(variables, sum(hidden[v - 1] for v in variables) % 2 == 0)
    projected = rng.random() < 0.4
    if rng.random() < 0.2:
        # Blocks of 4 or 2 solutions, none of them by flipping one variable: around the limit of 16
        blocks = rng.randrange(2, 5)
        n, rows = 3 * blocks, []
        for i in range(blocks):
            rows += parity([3 * i + 1, 3 * i + 2, 3 * i + 3], rng.random() < 0.5)
            if rng.random() < 0.4:
                rows.append([rng.choice((1, -1)) * (3 * i + rng.randrange(1, 4))])
        projected = projected and rng.random() < 0.5
    rng.shuffle(rows)
    show = [v for v in range(1, n + 1) if not projected or rng.random() < 0.6]
    weights = {}
    if rng.random() < 0.9:
        for v in show:
            if rng.random() < 0.6:
                weights[v] = rng.choice(WEIGHTS)
                weights[-v] = Q(1) if rng.random() < 0.3 else rng.choice(WEIGHTS)
    return n, rows, show, weights, projected


def encode(n, rows, show, weights, projected):
    kind = ("pwmc" if projected else "wmc") if weights else ("pmc" if projected else "mc")
    lines = [f"p cnf {n} {len(rows)}", f"c t {kind}"]
    if projected:
        lines.append("c p show " + " ".join(map(str, show)) + " 0")
    lines += [f"c p weight {x} {w} 0" for x, w in weights.items()]
    lines += [" ".join(map(str, row)) + " 0" for row in rows]
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", nargs="?", default="build/ganak", help="path to the Ganak executable")
    parser.add_argument("--num", type=int, default=500)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    counted = 0
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "case.cnf"
        for k in range(args.num):
            n, rows, show, weights, projected = generate(rng)
            path.write_text(encode(n, rows, show, weights, projected))
            expected = oracle(n, rows, show, weights)
            mode = "1" if weights or rng.random() < 0.2 else "0"
            process = subprocess.run([args.binary, "--mode", mode, "--verb", "2", "--factorwork", "0", str(path)],
                                     capture_output=True, text=True, timeout=120)
            totals = re.findall(r"^c s exact arb (?:int|frac) (.+)$", process.stdout, re.M)
            route = "[solutions] counted" in process.stdout
            counted += route
            satisfiable = len(re.findall(r"^s SATISFIABLE$", process.stdout, re.M)) == 1
            feasible = any(all(any(bits[abs(x) - 1] == (x > 0) for x in row) for row in rows)
                           for bits in itertools.product((False, True), repeat=n))
            if process.returncode or len(totals) != 1 or Q(totals[0]) != expected or satisfiable != feasible:
                out = Path("fuzz-solutions-out")
                out.mkdir(exist_ok=True)
                kept = out / f"seed{args.seed}-case{k}.cnf"
                kept.write_text(path.read_text())
                raise SystemExit(f"case {k} of seed {args.seed}: expected {expected} (satisfiable: {feasible}), got "
                                 f"{totals} (exit code {process.returncode}, solutions route: {route}), kept as {kept}")
    if counted * 4 < args.num:
        raise SystemExit(f"the solutions route counted only {counted} of {args.num} inputs")
    print(f"Passed {args.num} inputs, {counted} of them counted by the solutions route.")


if __name__ == "__main__":
    main()
