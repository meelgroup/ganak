#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check exact projected and projected-weighted counts by truth tables."""
from fractions import Fraction
from itertools import combinations
from math import prod
from pathlib import Path
import random
import re
import subprocess
import sys


def truth(n, shown, clauses, weights):
    # Assignment i is represented by bit i. Arrange hidden variables in the
    # low positions, so existential projection is an OR over adjacent bits.
    hidden = n-shown
    full = (1 << (1 << n))-1
    masks = {}
    for v in range(1, n+1):
        half = 1 << (v-1+hidden if v <= shown else v-1-shown)
        masks[-v] = full // ((1 << half)+1)
        masks[v] = full ^ masks[-v]
    solutions = full
    for row in clauses:
        ok = 0
        for x in row:
            ok |= masks[x]
        solutions &= ok
    width = 1 << hidden
    block = (1 << width)-1
    total = Fraction(0)
    for i in range(1 << shown):
        if (solutions >> (width*i)) & block:
            total += prod(Fraction(weights.get(v if i & (1 << (v-1)) else -v, 1))
                          for v in range(1, shown+1))
    return total


def trial(exe, seed):
    rng = random.Random(seed)
    weighted = seed % 2
    shown = 9+int(seed % 5 == 0)
    n = shown+4
    rows = []

    def exactly_one(labels):
        rows.append(labels)
        rows.extend([-x, -y] for x, y in combinations(labels, 2))

    exactly_one([1, 2, 3])
    exactly_one([-4, 5, 6])
    exactly_one([7, -8, 9])
    if seed % 7 == 0:
        exactly_one([2, -4, 7])
    h, k, q, z = range(shown+1, n+1)
    if seed % 3 < 2:
        # Non-Horn even up to renaming. Some projected values have several
        # extensions, while choosing the wrong hidden branch can conflict.
        exactly_one([h, k, q])
        rows.extend([[-h, -3], [-k, 4], [-q, -9]])
    else:
        rows.extend([[-h, k, 1], [-k, q, 7], [-q, -6]])
    if seed % 11 < 2:
        # The four-clause contradiction need not propagate until a hidden
        # decision. Make it conditional on one visible value.
        rows.extend([[-1, x, y] for x in (h, -h) for y in (k, -k)])
    if seed % 4 == 2:
        rows.append([2])
    if seed % 13 < 2:
        rows.extend([[3, -3, z], [1, 1, -6, q], [1, 1, -6, q]])
    for _ in range(rng.randrange(18)):
        support = rng.sample(range(1, n), rng.randint(2, 5))
        rows.append([v*rng.choice([-1, 1]) for v in support])
    weights = {}
    if weighted:
        for i in range(1, shown+1):
            for x in (i, -i):
                weights[x] = rng.choice(['0', '0.125', '0.75', '1', '1.5', '2'])
    expected = truth(n, shown, rows, weights)
    perm = [0]+[v*rng.choice([-1, 1]) for v in rng.sample(range(1, n+1), n)]

    def rename(x):
        return perm[x] if x>0 else -perm[-x]

    lines = [f'p cnf {n} {len(rows)}',
             'c p show '+' '.join(str(abs(rename(x))) for x in range(1, shown+1))+' 0']
    for x, w in weights.items():
        lines.append(f'c p weight {rename(x)} {w} 0')
    for row in rng.sample(rows, len(rows)):
        lines.append(' '.join(str(rename(x)) for x in rng.sample(row, len(row)))+' 0')
    inp = ('\n'.join(lines)+'\n').encode()
    cmd = [exe, '--seed', '0', '--verb', '1', '--prob', '0', '--mode', str(weighted)]
    result = subprocess.run(cmd, input=inp, capture_output=True, timeout=12, check=True)
    out = result.stdout.decode()
    values = re.findall(r'^c s exact arb (?:int|frac) (\S+)', out, re.M)
    assert '[structural] counted projected domains' in out, (seed, out)
    assert len(values)==1 and Fraction(values[0])==expected, (seed, expected, values)
    return int('backdoor 0 ' not in out), int(expected != 0)


if __name__ == '__main__':
    exe = str(Path(sys.argv[1]).resolve())
    trials = int(sys.argv[2]) if len(sys.argv)>2 else 64
    difficult = positive = 0
    for seed in range(trials):
        hard, nonzero = trial(exe, seed)
        difficult += hard
        positive += nonzero
    print(f'{trials} signed projection checks passed including {difficult} '
          f'with hidden decisions and {positive} nonzero values')
