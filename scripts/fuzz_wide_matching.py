#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Compare projected partial matchings on six to eight labels with enumeration."""
import argparse
from fractions import Fraction
from itertools import product
from pathlib import Path
import random
import re
import subprocess
import tempfile


def instance(rng, trial):
    # At the boundary, restrict a 34-cycle to two labels. Its two alternating
    # assignments are distinct even after dropping the last four bits.
    wide = trial % 11 == 0
    n, width, k = (34, 2, 2) if wide else (3 + trial % 2, 3, 6 + trial % 3)
    visible = list(range(1, 65)) if wide else rng.sample(range(1, n * width + 1), rng.randrange(1, n * width))
    weighted = trial % 2
    rows, forbidden = [], []

    def mismatch(i, a):
        return [(i * width + b + 1) * (-1 if a >> b & 1 else 1) for b in range(width)]

    for u in range(n):
        for a in range(k, 1 << width):
            rows.append(mismatch(u, a))
        pair = list(range(k))
        if not wide:
            rng.shuffle(pair)
        forbidden.append(pair)
        for a, b in enumerate(pair):
            rows.append(mismatch(u, a) + mismatch((u + 1) % n, b))

    if wide:
        images = {(0,), (1,)}
    else:
        images = set()
        for word in product(range(k), repeat=n):
            if any(forbidden[u][a] == word[(u + 1) % n] for u, a in enumerate(word)):
                continue
            images.add(tuple(word[(x - 1) // width] >> ((x - 1) % width) & 1 for x in visible))
    mass = sum(Fraction(1, 3 if key[0] else 2) if weighted else 1 for key in images)
    lines = [f'p cnf {n * width} {len(rows)}', 'c t pwmc' if weighted else 'c t pmc',
             'c p show ' + ' '.join(map(str, visible)) + ' 0']
    if weighted:
        lines.extend([f'c p weight {visible[0]} 1/3 0', f'c p weight -{visible[0]} 1/2 0'])
    rng.shuffle(rows)
    for row in rows:
        rng.shuffle(row)
        lines.append(' '.join(map(str, row)) + ' 0')
    return '\n'.join(lines) + '\n', weighted, mass


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ganak', default='build/ganak')
    parser.add_argument('--num', default=100, type=int)
    args = parser.parse_args()
    rng = random.Random(799)
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp) / 'instance.cnf'
        for trial in range(args.num):
            data, mode, expected = instance(rng, trial)
            path.write_text(data)
            for seed in range(2):
                answers = []
                for td in range(2):
                    cmd = [args.ganak, '--mode', str(mode), '--guarded', '0', '--threads', '1', '--prob', '0',
                           '--verb', '2', '--seed', str(seed), '--td', str(td), '--finitework', '0',
                           '--circuitwork', '1', '--thresholdwork', '0', '--hammingwork', '0', str(path)]
                    out = subprocess.check_output(cmd, text=True)
                    hit = re.search(r'\[projected CSP\] nodes .*', out)
                    value = re.search(r'^c s exact arb (?:int|frac) (\S+)$', out, re.M)
                    if not hit or not value or Fraction(value[1]) != expected:
                        raise AssertionError((trial, expected, data, out[-1200:]))
                    answers.append(hit[0])
                if answers[0] != answers[1]:
                    raise AssertionError('TD mode changed the domain search')
    print(4 * args.num, 'partial matching counts checked')


if __name__ == '__main__':
    main()
