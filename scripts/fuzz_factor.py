#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Fuzz the factor route (src/direct_count/factor/) through the CLI.

Random weighted CNFs with private gate outputs, exactly-one groups, unit
clauses and a projection, with renamed and negated variables, are counted by
ganak --mode 1 and by enumeration of all assignments. Failing inputs are kept
in fuzz-factor-out/.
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


def generate(rng):
    base, gates = rng.randrange(1, 9), rng.randrange(1, 6)
    n = base + gates
    lit = lambda v: v if rng.random() < 0.5 else -v
    rows = []
    order = list(range(1, base + 1))
    rng.shuffle(order)
    at = 0
    while at + 2 <= len(order) and rng.random() < 0.7:
        group = [lit(v) for v in order[at:at + rng.randrange(2, 6)]]
        rows.append(group)
        rows += [[-a, -b] for a, b in itertools.combinations(group, 2)]
        at += len(group)
    for _ in range(rng.randrange(0, 4)):
        rows.append([lit(v) for v in rng.sample(range(1, base + 1), rng.randrange(1, min(base, 3) + 1))])
    for y in range(base + 1, n + 1):
        out = lit(y)
        inputs = [lit(v) for v in rng.sample(range(1, base + 1), rng.randrange(0, min(base, 4) + 1))]
        rows.append([out] + [-x for x in inputs])
        rows += [[-out, x] for x in inputs]
        if rng.random() < 0.1:
            rows.append([lit(y), lit(rng.randrange(1, base + 1))])  # not private
    projected = rng.random() < 0.4
    show, weights = [], {}
    for v in range(1, n + 1):
        gate = v > base
        if projected and rng.random() < (0.2 if gate else 0.35):
            continue
        show.append(v)
        if rng.random() < (0.85 if gate else 0.35):
            weights[v] = rng.choice(WEIGHTS)
            weights[-v] = Q(1) if rng.random() < 0.5 else rng.choice(WEIGHTS)
    # rename, negate about half of the variables, shuffle clauses and literals
    name = list(range(1, n + 1))
    rng.shuffle(name)
    flip = [rng.random() < 0.5 for _ in range(n)]
    new = lambda x: (-1 if (x < 0) != flip[abs(x) - 1] else 1) * name[abs(x) - 1]
    rows = [[new(x) for x in row] for row in rows]
    for row in rows:
        rng.shuffle(row)
    rng.shuffle(rows)
    return n, rows, sorted(abs(new(v)) for v in show), {new(x): w for x, w in weights.items()}, projected


def encode(n, rows, show, weights, projected):
    lines = [f"p cnf {n} {len(rows)}", "c t pwmc" if projected else "c t wmc"]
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
            process = subprocess.run([args.binary, "--mode", "1", "--verb", "2", str(path)],
                                     capture_output=True, text=True, timeout=120)
            totals = re.findall(r"^c s exact arb frac (.+)$", process.stdout, re.M)
            route = "[factor] counted" in process.stdout
            counted += route
            if process.returncode or len(totals) != 1 or Q(totals[0]) != expected:
                out = Path("fuzz-factor-out")
                out.mkdir(exist_ok=True)
                kept = out / f"seed{args.seed}-case{k}.cnf"
                kept.write_text(path.read_text())
                raise SystemExit(f"case {k} of seed {args.seed}: expected {expected}, got {totals} "
                                 f"(exit code {process.returncode}, factor route: {route}), kept as {kept}")
    if counted * 4 < args.num:
        raise SystemExit(f"the factor route counted only {counted} of {args.num} inputs")
    print(f"Passed {args.num} inputs, {counted} of them counted by the factor route.")


if __name__ == "__main__":
    main()
