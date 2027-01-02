#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check unweighted projected MCC inputs with full, reproducible relabellings."""
import argparse
import lzma
from pathlib import Path
import random
import re
import subprocess
import tempfile


def generated(path):
    # Two prefix-AND chains model 32-bit operands. Require their last
    # bits to agree. Each operand has one all-true word and 2^32-1 others.
    # Copies keep the generated problem inside the large-CNF dispatch.
    width = 32
    shown = 2 * width
    n = 100001
    last = shown + 2 * (width - 1)
    clauses = 6 * (width - 1) + 2 + 2 * (n - last)
    with path.open('w') as f:
        print('p cnf', n, clauses, file=f)
        print('c t pmc', file=f)
        print('c p show', *range(1, shown + 1), 0, file=f)
        gate = shown
        ends = []
        for first in (1, width + 1):
            prefix = first
            for bit in range(first + 1, first + width):
                gate += 1
                print(-prefix, -bit, gate, 0, file=f)
                print(prefix, -gate, 0, file=f)
                print(bit, -gate, 0, file=f)
                prefix = gate
            ends.append(prefix)
        a, b = ends
        print(-a, b, 0, file=f)
        print(a, -b, 0, file=f)
        for i in range(last + 1, n + 1):
            bit = 1 + i % shown
            print(-bit, i, 0, file=f)
            print(bit, -i, 0, file=f)
    return str(1 + ((1 << width) - 1) ** 2)


def transform(source, dest, seed, mixed):
    rng = random.Random(seed)
    rows, show = [], []
    with source.open() as stream:
        for line in stream:
            if line.startswith('p cnf '):
                _, _, n, m = line.split()
            elif line.startswith('c p show '):
                show.extend(map(int, line.split()[3:-1]))
            elif line.startswith('c p weight'):
                raise ValueError('Only unweighted inputs are supported')
            elif line.strip() and not line.startswith('c'):
                rows.append(line.split())
    if not show or len(set(show)) != len(show) or len(rows) != int(m):
        raise ValueError('Expected one clause per line and a valid projection')
    permutation = list(range(1, int(n) + 1))
    rng.shuffle(permutation)
    if mixed:
        rng.shuffle(rows)
        permutation = [v if rng.getrandbits(1) else -v for v in permutation]
    mapping = {'0': '0'}
    for i, v in enumerate(permutation, 1):
        mapping[str(i)] = str(v)
        mapping[str(-i)] = str(-v)
    with dest.open('w') as out:
        print('p cnf', n, m, file=out)
        print('c t pmc', file=out)
        shown = sorted(abs(permutation[i-1]) for i in show)
        if mixed:
            rng.shuffle(shown)
        print('c p show', *shown, 0, file=out)
        for row in rows:
            if mixed:
                # The trailing DIMACS 0 stays last.
                data = row[:-1]
                rng.shuffle(data)
                row = data + ['0']
            print(' '.join(map(mapping.__getitem__, row)), file=out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('solver')
    parser.add_argument('inputs', type=Path, nargs='*')
    parser.add_argument('--verifier')
    parser.add_argument('--generate', action='store_true')
    args = parser.parse_args()
    if not args.inputs and not args.generate:
        parser.error('provide .cnf.xz inputs or --generate')
    with tempfile.TemporaryDirectory() as directory:
        original = Path(directory) / 'original.cnf'
        for source in args.inputs + ([None] if args.generate else []):
            if source:
                original.write_bytes(lzma.decompress(source.read_bytes()))
                expected = None
            else:
                expected = generated(original)
            for seed, mixed in [(0, False), (17, False), (83, False), (29, True)]:
                path = original
                if seed:
                    path = Path(directory) / 'variant.cnf'
                    transform(original, path, seed, mixed)
                out = subprocess.check_output([args.solver, '--mode', '0', '--threads', '1',
                    '--prob', '0', '--seed', '0', '--verb', '2', str(path)], text=True, timeout=180)
                match = re.search(r'^c s exact arb int (\d+)$', out, re.M)
                route = re.search(r'\[queued-projection\] counted .*work (\d+)', out)
                if not match or not route or (expected is not None and match[1] != expected):
                    raise RuntimeError(f'{source} seed={seed} mixed={mixed}\n{out[-2000:]}')
                expected = match[1]
                if args.verifier:
                    with path.open() as stream:
                        result = subprocess.check_output([args.verifier], stdin=stream, text=True, timeout=180)
                    if result.strip() != expected:
                        raise RuntimeError(f'Verifier mismatch for {source} seed={seed}')
                print(source.name if source else 'generated', seed, mixed, expected, route[1], flush=True)


if __name__ == '__main__':
    main()
