#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Brute-force the projected selector join, including signed selectors."""

import argparse
from pathlib import Path
import random
import re
import subprocess
import tempfile


def instance(rng):
    blocks = rng.choice([2, 2, 3])
    rows = rng.randint(2, 4 if blocks == 2 else 3)
    n = blocks * (rows + 2)
    variables = list(range(1, n + 1))
    rng.shuffle(variables)
    cells = [[variables.pop() * rng.choice([-1, 1]) for _ in range(blocks)]
             for _ in range(rows)]
    clauses = [row[:] for row in cells]
    for j in range(blocks):
        x, y = variables[2*j:2*j+2]
        clauses += [[x, y], [x, y]]
        for row in cells:
            clauses.append([-row[j], rng.choice([x, y])])
            clauses.append([-row[j], rng.choice([x, y, -x, -y])])
    show = rng.sample(range(1, n + 1), rng.randint(1, n - 1))
    return n, clauses, show


def brute(n, clauses, show):
    mask = sum(1 << (v-1) for v in show)
    rules = [(sum(1 << (x-1) for x in c if x > 0),
              sum(1 << (-x-1) for x in c if x < 0)) for c in clauses]
    return len({a & mask for a in range(1 << n)
                if all(a & yes or ~a & no for yes, no in rules)})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ganak', default='build/ganak')
    parser.add_argument('--num', default=100, type=int)
    parser.add_argument('--seed', default=0, type=int)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    hits = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / 'selectors.cnf'
        for i in range(args.num):
            n, clauses, show = instance(rng)
            expected = brute(n, clauses, show)
            for attempt in range(3 if i % 9 == 0 else 2):
                rng.shuffle(clauses)
                for row in clauses:
                    rng.shuffle(row)
                data = [f'p cnf {n} {len(clauses)}', 'c t pmc',
                        'c p show ' + ' '.join(map(str, show)) + ' 0']
                data += [' '.join(map(str, row)) + ' 0' for row in clauses]
                path.write_text('\n'.join(data) + '\n')
                cmd = [args.ganak, '--mode', '0', '--threads', '1', '--seed', '0',
                       '--prob', '0', '--verb', '1', '--hammingwork', '0',
                       '--thresholdwork', '0', '--circuitwork', '1']
                if attempt == 2:
                    cmd += ['--coveragework', '1']
                p = subprocess.run(cmd + [str(path)], text=True, timeout=30,
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                result = re.search(r'^c s exact arb int (\d+)', p.stdout, re.M)
                hit = '[projected-selectors] counted' in p.stdout
                if not result or int(result[1]) != expected or (attempt == 2 and hit):
                    raise AssertionError((expected, path.read_text(), p.stdout[-1800:]))
                hits += int(hit)
    print(f'{args.num} formulas passed, {hits} direct hits')
    if not hits:
        raise AssertionError('missing direct counts')


if __name__ == '__main__':
    main()
