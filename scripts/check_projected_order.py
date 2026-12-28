#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check exact counts on renumbered and shuffled MCC inputs using a second order.

Run under prlimit --as=3758096384 to apply the benchmark memory cap.
Accepts one clause per line and an explicit c t task declaration.
"""
import argparse
import lzma
from pathlib import Path
import random
import re
import subprocess
import tempfile


def transform(source, target, rng, pairs=False):
    with (lzma.open if source.suffix == '.xz' else open)(source, 'rt') as stream:
        lines = [line.split() for line in stream if line.strip()]
    header, = [line for line in lines if line[0] == 'p']
    task, = [line[2] for line in lines if line[:2] == ['c', 't']]
    if task not in ('mc', 'pmc', 'wmc', 'pwmc') or header[:2] != ['p', 'cnf']:
        raise ValueError(f'Unsupported task or header in {source}')
    n, m = map(int, header[2:])
    names = list(range(1, n + 1))
    if pairs:
        for i in range(0, n - 1, 2):
            names[i], names[i + 1] = names[i + 1], names[i]
    else:
        rng.shuffle(names)

    def rename(raw):
        x = int(raw)
        if not 1 <= abs(x) <= n:
            raise ValueError(f'Literal out of range in {source}')
        return str(names[abs(x) - 1] * (1 if x > 0 else -1))

    metadata, clauses = [], []
    for row in lines:
        if row[:3] == ['c', 'p', 'show'] and row[-1] == '0':
            projection = list(map(rename, row[3:-1]))
            if pairs:
                rng.shuffle(projection)
            metadata.append(row[:3] + projection + ['0'])
        elif row[:3] == ['c', 'p', 'weight'] and len(row) == 6 and row[-1] == '0':
            metadata.append(row[:3] + [rename(row[3])] + row[4:])
        elif row[:2] == ['c', 'p']:
            raise ValueError(f'Unsupported metadata in {source}')
        elif row[0] in ('p', 'c'):
            metadata.append(row)
        else:
            if row[-1] != '0':
                raise ValueError(f'Expected one clause per line in {source}')
            clause = list(map(rename, row[:-1]))
            if not pairs:
                rng.shuffle(clause)
            clauses.append(clause + ['0'])
    if len(clauses) != m:
        raise ValueError(f'Clause count mismatch in {source}')
    rng.shuffle(clauses)
    if pairs:
        for i, row in enumerate(clauses):
            clause = row[:-1]
            rng.shuffle(clause)
            clauses[i] = clause + ['0']
    with target.open('w') as stream:
        for row in metadata + clauses:
            print(*row, file=stream)
    return int('w' in task)


def solve(binary, mode, cnf, extra=()):
    cmd = [binary, '--mode', str(mode), '--threads', '1', '--seed', '0',
           '--prob', '0', '--verb', '1', *extra, str(cnf)]
    output = subprocess.check_output(cmd, text=True)
    count, = re.findall(r'^c s exact arb (?:int|frac) (\S+)$', output, re.M)
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ganak', default='build/ganak')
    parser.add_argument('--seed', type=int, default=78, help='seed for permutations')
    parser.add_argument('--pairs', action='store_true', help='swap neighboring IDs and shuffle projection order')
    parser.add_argument('inputs', nargs='+', type=Path)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    with tempfile.TemporaryDirectory() as temp:
        shuffled = Path(temp) / 'shuffled.cnf'
        for path in args.inputs:
            mode = transform(path, shuffled, rng, args.pairs)
            original = path
            if path.suffix == '.xz':
                original = Path(temp) / 'original.cnf'
                with lzma.open(path) as stream:
                    original.write_bytes(stream.read())
            expected = solve(args.ganak, mode, original)
            actual = solve(args.ganak, mode, shuffled, ['--td', '0'])
            if expected != actual:
                raise ValueError(f'{path}: {expected} != {actual}')
            print(path, expected, flush=True)


if __name__ == '__main__':
    main()
