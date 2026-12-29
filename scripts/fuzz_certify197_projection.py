#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Brute-force differential checks of count 2 P, Q and X terminals."""
from fractions import Fraction
from itertools import product
from math import prod
from random import Random

from certify197_projection import verify


def brute(n, rows, shown, prices):
    tuples = set()
    for bits in product((False, True), repeat=n):
        assignment = {x if b else -x for x, b in enumerate(bits, 1)}
        if all(not assignment.isdisjoint(row) for row in rows):
            tuples.add(tuple(x if x in assignment else -x for x in sorted(shown)))
    return sum(prod(prices.get(x, 1) for x in t) for t in tuples)


def main():
    rng = Random(197)
    checked = 0

    def check(n, rows, shown, prices, kind, trace=()):
        nonlocal checked
        if kind == "Q":
            order = [i for i, row in enumerate(rows, 1) if min(row) > 0]
        else:
            order = sorted(shown)
        rng.shuffle(order)
        data = list(map(str, [*trace, *order, 0]))
        expected = brute(n, rows, shown, prices)
        result, work = verify(kind, data, n, rows, shown, prices, 10**8)
        if result != expected:
            raise AssertionError((expected, result, kind, data, rows, shown, prices))
        try:
            verify(kind, data, n, rows, shown, prices, work-1)
        except ValueError:
            pass
        else:
            raise AssertionError("checker ignored budget")
        checked += 1

    # A nonfunctional hidden witness, free priced input, cancelled trials,
    # and a two-step X proof whose second deletion needs the first one.
    q = Fraction(2, 7)
    check(4, [[1, 2]], {1, 3}, {1: q, -1: 1-q, 3: 0, -3: q}, "P")
    check(4, [[2, 3], [-2, 1], [-1, 4], [1]], {1}, {}, "X",
          [1, 3, 0, "X", 2, -2, 0, "P"])
    for case in range(600):
        n = rng.randint(2, 8)
        vs = list(range(1, n+1))
        rng.shuffle(vs)
        shown = set(vs if case % 5 == 0 else vs[:rng.randrange(n+1)])
        prices = {x: Fraction(rng.randrange(5), rng.randint(1, 5))
                  for v in shown for x in (v, -v)}
        if case % 3 == 0:
            rows = []
            for _ in range(rng.randrange(12)):
                if rng.randrange(2):
                    rows.append(rng.sample(vs, rng.randint(1, n)))
                else:
                    rows.append([-v for v in rng.sample(vs, 2)])
            check(n, rows, shown, prices, "Q")
        elif case % 3 == 1 and shown:
            # Functional hidden gates, possibly conflicting with side tests.
            rows, available = [], sorted(shown)
            for x in sorted(set(vs) - shown):
                a, b = [rng.choice(available)*rng.choice([-1, 1]) for _ in range(2)]
                rows.extend([[a, -x], [b, -x], [-a, -b, x]])
                available.append(x)
            for _ in range(rng.randrange(4)):
                rows.append([rng.choice(vs)*rng.choice([-1, 1]) for _ in range(3)])
            rng.shuffle(rows)
        else:
            rows = [[rng.choice(vs)*rng.choice([-1, 1]) for _ in range(rng.randrange(5))]
                    for _ in range(rng.randrange(10))]
        check(n, rows, shown, prices, "P")

    rows = [[1, 2], [-2, 3]]
    bad = [("X", "1 1 0 P 1 0"), ("X", "1 2 0 P 1 0"), ("X", "2 3 0 X 2 3 0 P 1 0"),
           ("X", "2 3 1 P 1 0"), ("P", "1 1 0"), ("P", "0"), ("Q", "1 0")]
    for kind, step in bad:
        try:
            verify(kind, step.split(), 3, rows, {1}, {}, 10**6)
        except ValueError:
            continue
        raise AssertionError(("accepted invalid certificate", kind, step))
    print("verified", checked, "P/Q/X counts,", len(bad), "invalid steps rejected")


if __name__ == "__main__":
    main()
