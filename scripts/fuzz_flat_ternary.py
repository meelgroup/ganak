#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check bounded-width elimination inside DPLL by Boolean enumeration."""
import argparse
from fractions import Fraction
from pathlib import Path
import random
import tempfile

from fuzz_color_projection import oracle, run


def instance(rng, index):
    n = rng.randint(8, 14)
    show = list(range(1, n + 1))
    # Each cyclic orbit adds three occurrences to every variable.
    triples = set()
    for _ in range(rng.randint(2, 4)):
        while True:
            pattern = rng.sample(range(n), 3) if triples else [0, 1, 2]
            orbit = {tuple(sorted(1 + (a + i) % n for a in pattern)) for i in range(n)}
            if len(orbit) == n and not triples.intersection(orbit):
                triples.update(orbit)
                break
    rows = [[x * rng.choice([-1, 1]) for x in t] for t in sorted(triples)]
    prices = {lit: Fraction(rng.randint(1, 9), rng.randint(1, 7)) for x in show for lit in (x, -x)}
    if index % 20 == 0:
        rows.append(rows[0][:])
    if index % 20 == 5:
        prices[1] = -2
    if index % 20 == 10:
        hidden = show.pop()
        del prices[hidden], prices[-hidden]
    if index % 20 == 15:
        rows[0] = rows[0][:2]
    return n, rows, show, prices


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ganak', default='build/ganak')
    parser.add_argument('--num', default=200, type=int)
    parser.add_argument('--seed', default=423, type=int)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    counted = runs = 0
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / 'sample.cnf'
        for i in range(args.num):
            case = instance(rng, i)
            expected = oracle(*case)
            for shuffled in (False, True):
                budget = 1 if shuffled and i % 11 == 0 else 10**8
                result, direct = run(args.ganak, path, case, rng, shuffled, budget, '[flat-ternary] counted')
                runs += 1
                counted += direct
                if result != expected or direct != (i % 5 != 0 and budget > 1):
                    raise AssertionError(f'case {i}, {result} vs {expected}, direct={direct}\n{path.read_text()}')
    print(f'{runs} comparisons, {counted} direct counts, {runs - counted} fallbacks')


if __name__ == '__main__':
    main()
