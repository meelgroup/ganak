#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Independently verify and price a row-major comparison encoding on stdin.

Requires one variable per unordered pair, numbered in lexicographic
order. Recreate every triangle. Delete maximal elements recursively,
using integers scaled by a common denominator for each comparison.
"""
import functools
import itertools
import math
import sys
from fractions import Fraction


def require(condition):
    if not condition:
        raise ValueError("not a supported complete comparison encoding")


def main():
    fixed, triples, weights = [], set(), {}
    rows = 0
    declared = None
    for line in sys.stdin:
        data = line.split()
        if not data or data == ["c", "t", "wmc"]:
            continue
        if data[:2] == ["p", "cnf"]:
            require(declared is None)
            variables, declared = map(int, data[2:])
        elif data[:3] == ["c", "p", "weight"]:
            require(len(data) == 6 and data[-1] == "0")
            var = int(data[3])
            require(var not in weights)
            weights[var] = Fraction(data[4])
        else:
            require(data[-1] == "0")
            row = tuple(sorted(map(int, data[:-1])))
            require(len(row) in (1, 3))
            if len(row) == 1:
                fixed.append(row[0])
            else:
                triples.add(row)
            rows += 1
    require(rows == declared and variables >= 3)
    q = (math.isqrt(8 * variables + 1) + 1) // 2
    pairs = list(itertools.combinations(range(q), 2))
    require(len(pairs) == variables)
    ids = {e: k for k, e in enumerate(pairs, 1)}
    required = set()
    for a, b, c in itertools.combinations(range(q), 3):
        for d in (-1, 1):
            required.add(tuple(sorted((d * ids[a,b], d * ids[b,c], -d * ids[a,c]))))
    require(triples == required)
    successors = [0] * q
    for literal in fixed:
        require(0 < abs(literal) <= variables)
        a, b = pairs[abs(literal) - 1]
        if literal < 0:
            a, b = b, a
        successors[a] |= 1 << b
    require(all(0 < abs(x) <= variables for x in weights))
    prices = [[] for _ in range(q)]
    divisor = 1
    for k, (a, b) in enumerate(pairs, 1):
        # Match Arjun's literal weights. An unpriced variable contributes
        # one either way. A single price implies its complement on the
        # opposite literal. Two explicit prices are independent.
        if k not in weights and -k not in weights:
            continue
        p = weights[k] if k in weights else 1 - weights[-k]
        r = weights[-k] if -k in weights else 1 - p
        if p == r == 1:
            continue
        scale = math.lcm(p.denominator, r.denominator)
        divisor *= scale
        prices[b].append((1 << a, int(p * scale)))
        prices[a].append((1 << b, int(r * scale)))

    @functools.cache
    def remove_last(vertices):
        if not vertices:
            return 1
        result = 0
        choices = vertices
        while choices:
            item = choices & -choices
            choices ^= item
            i = item.bit_length() - 1
            if vertices & successors[i]:
                continue
            term = remove_last(vertices ^ item)
            for neighbour, cost in prices[i]:
                if neighbour & vertices:
                    term *= cost
            result += term
        return result

    print(Fraction(remove_last((1 << q) - 1), divisor))
    print(remove_last.cache_info(), file=sys.stderr)


if __name__ == "__main__":
    main()
