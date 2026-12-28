#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Reproduce the alternate-order count checks for unprojected MC and WMC.

Given plain, one-clause-per-line DIMACS inputs, write fresh files with
permuted variable names, clauses, literal positions and matching weight
declarations. Use the same input order and seed to reproduce a batch.
"""
import argparse
from pathlib import Path
import random


def shuffle(source, target, rng):
    lines = source.read_text().splitlines()
    header, = [line for line in lines if line.startswith('p cnf ')]
    n, m = map(int, header.split()[2:])
    names = [0] + rng.sample(range(1, n + 1), n)

    def renamed(x):
        if not 1 <= abs(x) <= n:
            raise ValueError(f'bad variable {x}')
        return names[abs(x)] * (1 if x > 0 else -1)

    comments, rows = [], []
    for line in lines:
        if not line.strip() or line == header:
            continue
        if line.startswith('c'):
            fields = line.split()
            if fields[1:3] == ['p', 'weight']:
                fields[3] = str(renamed(int(fields[3])))
                line = ' '.join(fields)
            elif fields[1:2] in (['p'], ['ind']) or (fields[1:2] == ['t'] and fields[2] not in ('mc', 'wmc')):
                raise ValueError(f'unsupported directive {line}')
            comments.append(line)
            continue
        row = list(map(int, line.split()))
        if row.pop() != 0:
            raise ValueError('expected one complete DIMACS clause per line')
        rows.append([renamed(x) for x in row])
    if len(rows) != m:
        raise ValueError(f'expected {m} clauses, got {len(rows)}')
    rng.shuffle(rows)
    with target.open('x') as out:
        print(header, file=out)
        for line in comments:
            print(line, file=out)
        for row in rows:
            rng.shuffle(row)
            print(*row, 0, file=out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('inputs', type=Path, nargs='+')
    parser.add_argument('--seed', type=int, default=741947)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    stream = random.Random(args.seed)
    for path in args.inputs:
        shuffle(path, args.directory / path.name, stream)
