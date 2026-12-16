#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Cross-check signed gate networks against independent edge enumeration."""
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
import random
import re
import subprocess
import sys


def network(size, edges, positive, disconnected=False, ports=None):
    # A Boolean recurrence plus a certificate of progress. Build both
    # comparisons directly as disjunctions of first-difference terms.
    width = (size - 1).bit_length()
    top = size + len(edges)
    rows = []

    def fresh():
        nonlocal top
        top += 1
        return top

    def conjunction(args, out=None):
        out = out or fresh()
        rows.append([out] + [-x for x in args])
        rows.extend([-out, x] for x in args)
        return out

    def disjunction(args, out=None):
        return -conjunction([-x for x in args], -out if out else None)

    r = [fresh() for _ in range(size)]
    rank = [[fresh() for _ in range(width)] for _ in r]
    for i, x in enumerate(rank):
        seed = i + 1
        # No seeds in the first component. Its switches still contribute
        # multiplicity even though it cannot affect the reachability query.
        if disconnected and i<2:
            rows.append([-seed])
            support = []
        else:
            support = [seed]
        witness = []
        # A redundant copy tests orientation independently of wire numbers.
        conjunction([x[0]])
        for t in x:
            rows.extend([[-t, r[i]], [-t, -r[i], -seed]])
        for label, (a, b) in enumerate(edges, size + 1):
            if i not in (a, b):
                continue
            j = a + b - i
            y = rank[j]
            active = conjunction([r[j], label])
            support.append(active)
            same = []
            gt, succ = [], []
            for p in range(width):
                before = [active, x[p], -y[p]] + same
                gt.append(conjunction(before))
                if p + 1 == width:
                    succ.append(gt[-1])
                    break
                after = [-v for v in x[p+1:]] + y[p+1:]
                succ.append(conjunction(before + after))
                eq = disjunction([conjunction([x[p], y[p]]), conjunction([-x[p], -y[p]])])
                same.append(eq)
            up = disjunction(gt)
            step = disjunction(succ)
            rows.append([-up, step])
            witness.append(up)
        disjunction(support, r[i])
        rows.append([-r[i], seed] + witness)
    rows.append([r[-1] if positive else -r[-1]])
    if ports is not None:
        ports.extend([r, rank])
    return top, rows


def expected(size, edges, positive, observed, weights, disconnected):
    answers = set()
    for values in product([False, True], repeat=size + len(edges)):
        if disconnected and any(values[:2]):
            continue
        seen = {i for i in range(size) if values[i]}
        old = -1
        while old != len(seen):
            old = len(seen)
            for k, (i, j) in enumerate(edges, size):
                if values[k] and (i in seen or j in seen):
                    seen.update((i, j))
        if (size - 1 in seen) == positive:
            answers.add(tuple(v if values[v-1] else -v for v in observed))
    return sum(prod(Fraction(weights.get(x, 1)) for x in solution) for solution in answers)


def trial(exe, seed):
    rng = random.Random(seed)
    size = rng.randint(3, 5)
    edges = [(i, i+1) for i in range(size-1)]
    if seed % 3:
        edges.append((size-1, 0))
    positive = bool(seed & 1)
    disconnected = seed>=8 and size>=4 and seed%5==0
    if disconnected:
        edges = [(0,1)] + [(i,i+1) for i in range(2,size-1)]
    n, rows = network(size, edges, positive, disconnected)
    switches = list(range(1, size + len(edges) + 1))
    projected = bool(seed & 2)
    observed = rng.sample(switches, len(switches)//2) if projected else switches
    weighted = bool(seed & 4)
    weights = {}
    if weighted:
        for i in observed:
            for x in (i, -i):
                weights[x] = rng.choice(['0', '0.125', '0.75', '1', '1.5'])
    answer = expected(size, edges, positive, observed, weights, disconnected)
    perm = [0] + [v * rng.choice([-1, 1]) for v in rng.sample(range(1, n+1), n)]

    def rename(x):
        return perm[x] if x > 0 else -perm[-x]

    def solve(rows):
        lines = [f'p cnf {n} {len(rows)}']
        if projected:
            lines.append('c p show ' + ' '.join(str(abs(rename(x))) for x in observed) + ' 0')
        for x, w in weights.items():
            lines.append(f'c p weight {rename(x)} {w} 0')
        for c in rng.sample(rows, len(rows)):
            lines.append(' '.join(str(rename(x)) for x in rng.sample(c, len(c))) + ' 0')
        data = ('\n'.join(lines)+'\n').encode()
        cmd = [exe, '--seed', '0', '--verb', '1', '--prob', '0', '--mode', str(int(weighted))]
        output = subprocess.run(cmd, input=data, capture_output=True, timeout=12, check=True).stdout.decode()
        values = re.findall(r'^c s exact arb (?:int|frac) (\S+)', output, re.M)
        assert len(values)==1, output
        return Fraction(values[0]), '[structural] counted reachability' in output

    value, hit = solve(rows)
    assert hit and value == answer, (seed, hit, answer, value)
    if seed < 2:
        # A spurious restriction or extra freedom must not be ignored.
        for modified in (rows + [[-1, -2]], rows[:2] + rows[3:], rows + [[-1], [1]]):
            _, hit = solve(modified)
            assert not hit, seed


if __name__ == '__main__':
    exe = str(Path(sys.argv[1]).resolve())
    trials = int(sys.argv[2]) if len(sys.argv)>2 else 32
    for seed in range(trials):
        trial(exe, seed)
    print(f'{trials} signed reachability counts and rejection checks passed')
