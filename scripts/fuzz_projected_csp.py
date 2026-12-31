#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check binary CSP lifting, propagation and projection against Boolean brute force."""
from fractions import Fraction
from pathlib import Path
import random
import re
import subprocess
import sys
import tempfile


def instance(rng, index):
    k = (3, 4, 5)[index % 3]
    b = (k-1).bit_length()
    n = rng.randint(3, 16//b)
    bits = list(range(1, b*n+1))
    rng.shuffle(bits)
    words = [bits[i*b:(i+1)*b] for i in range(n)]
    clauses = []

    def forbid(i, a):
        return [-v if a & (1 << j) else v for j, v in enumerate(words[i])]

    for i in range(n):
        for a in range(k, 1 << b):
            clauses.append(forbid(i, a))
        if rng.random() < 0.3:
            clauses.append([rng.choice(words[i])*rng.choice([-1, 1])])
        for j in range(i):
            if i-j != 1 and (j, i) != (0, n-1) and rng.random() < 0.5:
                continue
            targets = list(range(k))
            rng.shuffle(targets)
            for a, t in enumerate(targets):
                clauses.append(forbid(i, a)+forbid(j, t))
    rng.shuffle(clauses)
    for c in clauses:
        rng.shuffle(c)
    show = rng.sample(bits, rng.randrange(1, len(bits)))
    mode = index % 2
    lines = [f"p cnf {len(bits)} {len(clauses)}", "c t "+("pwmc" if mode else "pmc"),
             "c p show "+" ".join(map(str, show))+" 0"]
    weights = {}
    if mode:
        for i in show:
            for v in (i, -i):
                price = rng.randrange(1, 9)/8
                lines.append(f"c p weight {v} {price} 0")
                weights[v] = Fraction(price)
    lines += [" ".join(map(str, c))+" 0" for c in clauses]
    masks = [(sum(1 << (abs(v)-1) for v in c),
              sum(1 << (-v-1) for v in c if v < 0)) for c in clauses]
    visible = sum(1 << (v-1) for v in show)
    models = {x & visible for x in range(1 << len(bits))
              if all(x & mask != value for mask, value in masks)}
    total = 0
    for x in models:
        term = 1
        for i in show:
            term *= weights.get(i if x & (1 << (i-1)) else -i, 1)
        total += term
    return "\n".join(lines)+"\n", mode, total


def main():
    rng = random.Random(127)
    count = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    with tempfile.TemporaryDirectory() as d:
        path = Path(d)/"sample.cnf"
        for index in range(count):
            cnf, mode, expect = instance(rng, index)
            path.write_text(cnf)
            output = subprocess.check_output(
                [sys.argv[1], "--mode", str(mode), "--td", str((index//2) % 2), "--guarded", "0",
                 "--threads", "1", "--prob", "0", "--seed", "0", "--verb", "1",
                 "--finitework", "0", "--circuitwork", "1", "--thresholdwork", "0", "--hammingwork", "0",
                 str(path)], text=True)
            match = re.search(r"^c s exact arb (?:int|frac) (\S+)", output, re.M)
            if "[projected CSP] nodes" not in output or not match or Fraction(match[1]) != expect:
                raise RuntimeError(f"Case {index} expected {expect}\n{cnf}\n{output}")
    print(f"Passed {count} projected CSP cases")


if __name__ == "__main__":
    main()
