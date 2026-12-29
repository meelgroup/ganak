#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Compare the TW checker with enumeration of positive rational weighted 3-CNF."""
import argparse
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
import random

from certify197 import tw


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend', type=Path, required=True)
    parser.add_argument('--num', type=int, default=200)
    parser.add_argument('--seed', type=int, default=741)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    backend = args.backend.resolve()
    for i in range(args.num):
        n = rng.randrange(3, 13)
        shown = set(range(1, n + 1))
        weights = {v * sign: Fraction(rng.randrange(1, 25), rng.randrange(1, 10))
                   for v in range(1, n + 1) for sign in (-1, 1)}
        rows = [[x * rng.choice((-1, 1)) for x in rng.sample(range(1, n + 1), 3)]
                for _ in range(rng.randrange(1, 6*n))]
        expected = 0
        for bits in product((-1, 1), repeat=n):
            if all(any(bits[abs(x)-1] * x > 0 for x in row) for row in rows):
                expected += prod(weights[bits[v-1]*v] for v in shown)
        actual, _ = tw(n, rows, shown, weights, 1 << 25, backend)
        if expected != actual:
            raise AssertionError((i, n, rows, weights, expected, actual))

    # Exercise the multi-component branch with more than 64 live variables.
    rows = [[i, i+1, i+2] for i in range(1, 96, 3)]
    result, _ = tw(96, rows, set(range(1, 97)), {}, 1 << 25, backend)
    if result != 7**32:
        raise AssertionError('component product')
    bad = [([[1, 2, 3]], {1, 2}, {}, 1000),
           ([[1, 2, 3]], {1, 2, 3}, {1: 0}, 1000),
           ([[1, -1, 3]], {1, 2, 3}, {}, 1000),
           ([[1, 2, 3]], {1, 2, 3}, {}, 1)]
    for case in bad:
        try:
            tw(3, *case, backend)
        except ValueError:
            continue
        raise AssertionError(('accepted invalid or incomplete proof', case))
    print(args.num, 'TW brute-force checks, component product and 4 rejections passed')


if __name__ == '__main__':
    main()
