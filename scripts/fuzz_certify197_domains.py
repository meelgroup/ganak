#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Compare the standalone DW/KW verifier with direct Boolean enumeration."""
import argparse
from fractions import Fraction
from itertools import combinations
import random

from certify197_domains import verify


def brute(n, clauses, shown, weights):
    images = set()
    for bits in range(1 << n):
        true = {x if bits >> (x - 1) & 1 else -x for x in range(1, n + 1)}
        if all(true.intersection(row) for row in clauses):
            images.add(frozenset(x for x in true if abs(x) in shown))
    total = 0
    for image in images:
        product = 1
        for x in image:
            product *= weights.get(x, 1)
        total += product
    return bool(images), total


def instance(rng, index):
    kind = ['KW', 'KW', 'DW'][index % 3]
    width = rng.randint(1, 3)
    count = min(rng.randint(1, 5), 11 // width)
    labels = [x * rng.choice([-1, 1]) for x in range(1, count * width + 1)]
    rng.shuffle(labels)
    groups = [labels[i:i + width] for i in range(0, len(labels), width)]
    rows = []
    if kind == 'DW':
        blocks = []
        for g in groups:
            blocks.append(len(rows))
            rows.append(g)
            for x, y in combinations(g, 2):
                rows.append([-x, -y])
        for a, b in combinations(groups, 2):
            for x in a:
                for y in b:
                    if rng.randrange(3) == 0:
                        rows.append([-x, -y])
    else:
        blocks = groups

        def exclude(i, c):
            return [-x if c >> j & 1 else x for j, x in enumerate(groups[i])]

        q = rng.randint(1, 1 << width) if width > 1 else 2
        codes = [rng.sample(range(1 << width), q) for _ in groups]
        for a in range(count):
            for c in set(range(1 << width)) - set(codes[a]):
                rows.append(exclude(a, c))
            if rng.randrange(5) == 0:
                rows.append([rng.choice(groups[a]) * rng.choice([-1, 1])])
            for b in range(a):
                if rng.randrange(3):
                    for c in range(q):
                        rows.append(exclude(a, codes[a][c]) + exclude(b, codes[b][c]))
        if index % 3 == 1 and count >= 2:
            # Mutate a colouring into a general CSP with partial words.
            for _ in range(2):
                a, b = rng.sample(groups, 2)
                rows.append([rng.choice(a), rng.choice(b)])
        rng.shuffle(rows)
    n = len(labels) + rng.randint(0, 1)
    show = {x for x in range(1, n + 1) if index % 4 == 0 or rng.randrange(2)}
    weights = {x * sign: Fraction(rng.randrange(-2, 4), rng.randint(1, 5))
               for x in show for sign in (-1, 1) if rng.randrange(3)}
    return kind, blocks, n, rows, show, weights


def mutations(backend):
    invalid = [
        ('DW', [-1], [[1]]),                 # Python negative index
        ('DW', [1], [[1]]),                  # past end
        ('DW', [0], [[1, 2]]),               # no exclusion
        ('DW', [0], [[1, 2], [-1, 2]]),      # wrong exclusion sign
        ('DW', [0, 0], [[1]]),               # duplicate row
        ('KW', [[1, -1]], [[1]]),            # alias
        ('KW', [[0]], []),                   # terminator as variable
        ('KW', [[4]], []),                   # out of range
        ('KW', [[1]], [[1, 2]]),             # missing support
        ('KW', [[1], [2], [3]], [[1, 2, 3]]),  # nonbinary
    ]
    for kind, blocks, clauses in invalid:
        try:
            verify(kind, blocks, 3, clauses, {1, 2, 3}, {}, 1000, backend)
        except ValueError:
            continue
        raise AssertionError((kind, blocks, clauses))
    try:
        verify('KW', [[1]], 1, [], {1}, {}, 0, backend)
    except ValueError as exc:
        if 'work limit' in str(exc):
            return
        raise
    raise AssertionError('accepted unfinished search')


def boundaries(backend):
    banned = [[x, y] for x in (-1, 1) for y in (-2, 2)]
    if verify('KW', [[1, 2]], 2, banned, {1}, {}, 10, backend)[:2] != (False, 0):
        raise AssertionError('fully excluded palette')
    # Exercise the top mask bits in the DW kernel and a high-valued
    # numerator. A 32-way choice adjacent to 63 compulsory singletons
    # may use only its final label.
    labels = list(range(1, 33))
    rows = [labels] + [[i] for i in range(33, 96)]
    rows += [[-x, -y] for x, y in combinations(labels, 2)]
    rows += [[-x, -33] for x in labels[:-1]] + [[-1, -y] for y in range(34, 96)]
    result = verify('DW', list(range(64)), 95, rows, {32}, {32: 1 << 100}, 500, backend)
    if result[:2] != (True, 1 << 100):
        raise AssertionError(result)
    # Wide graph spanning several vertex words. Two colourings, one
    # image when no variables are visible. A zero price still has a witness.
    groups = [[x] for x in range(1, 258)]
    rows = [[s * x, s * (x + 1)] for x in range(1, 257) for s in (-1, 1)]
    for shown, weights, answer in [(set(), {}, 1), (set(range(1, 258)), {}, 2),
                                   ({257}, {257: 0, -257: 0}, 0)]:
        result = verify('KW', groups, 257, rows, shown, weights, 500, backend)
        if result[:2] != (True, answer):
            raise AssertionError(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend', required=True)
    parser.add_argument('--num', type=int, default=200)
    parser.add_argument('--seed', type=int, default=243)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    mutations(args.backend)
    boundaries(args.backend)
    for i in range(args.num):
        case = instance(rng, i)
        expected = brute(*case[2:])
        actual = verify(*case, 1 << 25, args.backend)[:2]
        if expected != actual:
            raise AssertionError((i, case, expected, actual))
    print(args.num, 'Boolean comparisons, 5 boundary and 11 rejection checks passed')


if __name__ == '__main__':
    main()
