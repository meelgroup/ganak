#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Compare Ganak's exclusion sweep to exhaustive Boolean enumeration."""
import argparse
from fractions import Fraction
import math
from pathlib import Path
import random
import re
import subprocess
import tempfile


def exhaustive(n, rows, prices, show):
    total = Fraction()
    seen = set()
    for assignment in range(1 << n):
        def true(v):
            return bool(assignment & (1 << (abs(v) - 1))) == (v > 0)
        if all(any(map(true, row)) for row in rows):
            visible = tuple(v for v in show if true(v))
            if visible not in seen:
                seen.add(visible)
                total += math.prod(prices[v] for v in prices if true(v))
    return total


def run(binary, path, n, rows, prices, show, budget=None):
    task = ('p' if len(show) < n else '') + ('wmc' if prices else 'mc')
    text = [f'p cnf {n} {len(rows)}', f'c t {task}']
    if len(show) < n:
        text.append('c p show ' + ' '.join(map(str, show)) + ' 0')
    text += [f'c p weight {v} {w} 0' for v, w in prices.items()]
    text += [' '.join(map(str, row)) + ' 0' for row in rows]
    path.write_text('\n'.join(text) + '\n')
    cmd = [binary, '--mode', str(int(bool(prices))), '--threads', '1',
           '--seed', '0', '--prob', '0', '--verb', '1']
    if budget is not None:
        cmd += ['--exclusionwork', str(budget)]
    p = subprocess.run(cmd + [str(path)], text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=30)
    value = re.search(r'^c s exact arb (?:int|frac) (\S+)', p.stdout, re.M)
    if not value:
        raise AssertionError((text, p.stdout[-2500:]))
    return Fraction(value[1]), '[exclusions] counted' in p.stdout


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ganak', default='build/ganak')
    parser.add_argument('--num', default=200, type=int)
    parser.add_argument('--seed', default=0, type=int)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    hits = [0, 0, 0, 0]
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / 'exclusions.cnf'
        for i in range(args.num):
            n = rng.randint(4, 12)
            variables = list(range(1, n + 1))
            rows = [[-x, -y] for x in variables for y in variables
                    if x < y and rng.random() < 0.22]
            rows += [rng.sample(variables, rng.randint(1, min(n, 6)))
                     for _ in range(rng.randint(1, 10))]
            if i % 7 == 0:
                rows.append(rng.choice(rows)[:])
            if i % 8 in (6, 7):
                # Three components and three mutually incompatible rows.
                n = 12
                variables = list(range(1, n + 1))
                rows = [variables[j:j + 3] for j in range(0, n, 3)]
                rows += [[-x, -y] for x in range(1, 10) for y in range(x + 3, 10, 3)]
                rows += [[-x, -x - 3] for x in range(7, 10) if rng.random() < 0.6]
            show = rng.sample(variables, rng.randint(1, n - 1)) if i % 4 >= 2 else variables
            prices = {}
            if i % 2:
                for v in show:
                    if rng.random() < 0.7:
                        for lit in (v, -v):
                            prices[lit] = Fraction(rng.randint(1, 19), rng.randint(1, 19))
                if not prices:
                    prices = {show[0]: Fraction(2), -show[0]: Fraction(3)}
            expected = exhaustive(n, rows, prices, show)
            if i % 4 == 0:
                # The earlier grouped sweep handles every tiny MC case.
                # A disjoint wide OR has an exact, independent multiplier.
                rows.append(list(range(n + 1, n + 21)))
                n += 20
                variables = show = list(range(1, n + 1))
                expected *= (1 << 20) - 1
            perm = variables[:]
            rng.shuffle(perm)
            def rename(lit):
                return perm[abs(lit) - 1] * (1 if lit > 0 else -1)
            other = [list(map(rename, r)) for r in rows]
            rng.shuffle(other)
            for row in other:
                rng.shuffle(row)
            copies = [(rows, prices, show, None),
                      (other, {rename(v): w for v, w in prices.items()}, list(map(rename, show)), None)]
            if i % 9 == 0:
                copies.append((rows, prices, show, 1))
            for formula, weights, visible, budget in copies:
                got, hit = run(args.ganak, path, n, formula, weights, visible, budget)
                if got != expected or (budget is not None and hit):
                    raise AssertionError((i, expected, got, hit, path.read_text()))
                hits[i % 4] += int(hit)
    print(f'{args.num} formulas passed, direct hits {hits} (mc, wmc, pmc, pwmc)')
    if args.num >= 10 and not all(hits):
        raise AssertionError('missing direct counts')


if __name__ == '__main__':
    main()
