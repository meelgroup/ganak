#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Compare exact counts with a reference build on small finite-domain controls."""
import argparse
from pathlib import Path
import random
import re
import statistics
import subprocess
import tempfile
import time

from fuzz_tight_domains import make


def write(target, n, rows, visible=None, priced=()):
    with target.open('w') as stream:
        print('p cnf', n, len(rows), file=stream)
        if priced:
            print('c t', 'wmc' if visible is None else 'pwmc', file=stream)
        if visible is not None:
            print('c p show', *visible, 0, file=stream)
        for v in priced:
            print('c p weight', v, '1/3 0', file=stream)
            print('c p weight', -v, '2/3 0', file=stream)
        for clause in rows:
            print(*clause, 0, file=stream)
    return target, int(bool(priced))


def coloring(folder, n, k, shown, full=False):
    rng = random.Random(44)
    width = (k - 1).bit_length()
    rows = []

    def miss(u, c):
        return [(-1 if (c >> j) & 1 else 1) * (1 + u * width + j) for j in range(width)]

    for u in range(n):
        rows.extend(miss(u, c) for c in range(k, 1 << width))
        for v in range(u):
            if (v % k) != (u % k) and (u - v <= 2 or rng.random() < 0.28):
                rows.extend(miss(u, c) + miss(v, c) for c in range(k))
    variables = list(range(1, n * width + 1))
    visible = variables if full else rng.sample(variables, shown)
    return write(folder / f'cycle_{n}_{k}_{shown}.cnf', n * width, rows,
                 None if full else visible, visible[:6])


def regular(folder, n, blocks, strip=False):
    rng = random.Random(4342)
    rows = set()
    while len(rows) < n * blocks:
        pattern = [0, 1, 2 + len(rows) // n] if strip else rng.sample(range(n), 3)
        orbit = {tuple(sorted(1 + (x + i) % n for x in pattern)) for i in range(n)}
        if len(orbit) == n and not rows.intersection(orbit):
            rows.update(orbit)
    signed = [[v * rng.choice([1, -1]) for v in row] for row in sorted(rows)]
    return write(folder / f'regular_{n}_{blocks}.cnf', n, signed, priced=range(1, n + 1))


def cases(folder):
    examples = Path(__file__).resolve().parents[1] / 'tests' / 'cnf-files'
    for name in ('grid_proj', 'wmc_rational', 'wpmc_rational', 'project_enum_witness',
                 'color_bits', 'color_precolored_prism', 'color_projection', 'flat_ternary'):
        yield examples / (name + '.cnf'), int(name not in ('grid_proj', 'color_bits', 'color_precolored_prism'))
    for spec in [(12, 3, 7), (14, 4, 8), (12, 4, 24, True)]:
        yield coloring(folder, *spec)
    for spec in ((24, 3), (36, 3), (48, 4), (92, 2, True)):
        yield regular(folder, *spec)
    for seed in [42, 68, 99]:
        n, rows, _ = make(random.Random(seed), 2)
        yield write(folder / f'tight_{seed}.cnf', n, rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', required=True)
    parser.add_argument('--ganak', default='build/ganak')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        for path, mode in cases(Path(temp)):
            counts = set()
            times = [[], []]
            for _ in range(3):
                for i, binary in enumerate((args.reference, args.ganak)):
                    cmd = [binary, '--mode', str(mode), '--threads', '1', '--seed', '0',
                           '--prob', '0', '--verb', '2', str(path)]
                    start = time.monotonic()
                    result = subprocess.check_output(cmd, text=True)
                    times[i].append(time.monotonic() - start)
                    answer, = re.findall(r'^c s exact arb .*$', result, re.M)
                    counts.add(answer)
            if len(counts) != 1:
                raise ValueError(f'{path.stem}: inconsistent counts {counts}')
            print(path.stem, *[round(statistics.median(t), 5) for t in times], flush=True)


if __name__ == '__main__':
    main()
