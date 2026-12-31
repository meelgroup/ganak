#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Brute-force the one-hot assignments of dense random binary CSPs."""
import argparse
from itertools import combinations
from pathlib import Path
import random
import re
import subprocess
import tempfile


def scramble(rng, n, rows):
    order = [x * rng.choice([-1, 1]) for x in range(1, n + 1)]
    rng.shuffle(order)
    clauses = [[order[abs(x) - 1] * (1 if x > 0 else -1) for x in row] for row in rows]
    rng.shuffle(clauses)
    for row in clauses:
        rng.shuffle(row)
    return clauses


def make(rng, index):
    # Every model picks exactly one bit in each group. Enumerate these
    # choices in order, discarding prefixes only on an explicit conflict.
    m = rng.randint(5, 7)
    high = index % 20 == 1
    if high:
        m = 5
    n, groups, rows = 0, [], []
    for _ in range(m):
        k = 32 if high else rng.randint(9, 12)
        group = list(range(n + 1, n + k + 1))
        n += k
        groups.append(group)
        rows.append(group)
        rows.extend([-x, -y] for x, y in combinations(group, 2))
    forbidden = set()
    for a, b in combinations(groups, 2):
        p = rng.uniform(0.7, 0.9) if high else rng.uniform(0.25, 0.82)
        for x in a:
            for y in b:
                if rng.random() < p:
                    forbidden.add((x, y))
                    rows.append([-x, -y])

    def brute(prefix):
        if len(prefix) == m:
            return 1
        return sum(brute(prefix + [y]) for y in groups[len(prefix)]
                   if all((x, y) not in forbidden for x in prefix))

    return n, rows, brute([])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ganak', default='build/ganak')
    parser.add_argument('--num', default=200, type=int)
    parser.add_argument('--seed', default=31, type=int)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    direct = runs = 0
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / 'sample.cnf'
        for i in range(args.num):
            n, rows, expected = make(rng, i)
            for shuffled in (False, True):
                clauses = scramble(rng, n, rows) if shuffled else rows
                with path.open('w') as stream:
                    print('p cnf', n, len(clauses), file=stream)
                    for row in clauses:
                        print(*row, 0, file=stream)
                budget = 1 if shuffled and i % 11 == 0 else 10**8
                # The normalized view would remove the at-least-one clauses
                # and leave a different table to the finite-domain counter.
                cmd = [args.ganak, '--mode', '0', '--threads', '1', '--prob', '0', '--verb', '1',
                       '--normalizework', '0', '--finitework', str(budget), str(path)]
                output = subprocess.check_output(cmd, text=True, timeout=30)
                (mass,) = re.findall(r'^c s exact arb int (\d+)$', output, re.M)
                ran = ' tight decisions ' in output
                if int(mass) != expected or (ran and budget == 1):
                    raise AssertionError(f'case {i}, {mass} vs {expected}\n{path.read_text()}')
                runs += 1
                direct += ran
    if direct < args.num:
        raise AssertionError(f'insufficient tight-table coverage, only {direct} runs')
    print(f'{runs} comparisons, {direct} tight counts, {runs - direct} other routes')


if __name__ == '__main__':
    main()
