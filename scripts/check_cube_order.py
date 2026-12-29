#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check an independent reduction of a DIMACS count to a Dedekind number.

Run on the uncompressed original, optionally with --map containing one signed
DIMACS variable for every subset in bit-mask order (starting at zero). The
default map is 1,2,...,n. Every bit assignment then describes a truth table.
Every cover implication is required, so all satisfying tables are monotone.
All other clauses must also be implications from a subset to a superset, so
every monotone table satisfies the formula. The bijection includes *every*
variable. Compare the resulting index with a published enumeration such as
https://oeis.org/A000372/list. This checker has no count table or solver code.
"""
import argparse
from pathlib import Path


def check(lines, mapping=None):
    n = None
    arcs = set()
    for line in lines:
        fields = line.split()
        if not fields:
            continue
        if fields[0] == 'c':
            if fields[1:2] == ['p'] or (fields[1:2] == ['t'] and fields[2:] != ['mc']):
                raise ValueError('only unweighted ordinary counts')
            continue
        if fields[:2] == ['p', 'cnf'] and n is None:
            n, left = map(int, fields[2:])
            if not 1 <= n <= (1 << 16) or n & (n-1) or left < 0:
                raise ValueError('invalid cube header')
            if mapping is None:
                mapping = list(range(1, n+1))
            if sorted(map(abs, mapping)) != list(range(1, n+1)):
                raise ValueError('map must be a signed bijection')
            point = {lit: i for i, lit in enumerate(mapping)}
            continue
        if n is None or len(fields) != 3 or fields[-1] != '0':
            raise ValueError('expected one binary clause per line')
        a, b = map(int, fields[:2])
        if a in point:
            a, b = b, a
        if -a not in point or b not in point:
            raise ValueError('not an implication')
        i, j = point[-a], point[b]
        if i & ~j:
            raise ValueError('implication outside subset order')
        arcs.add((i, j))
        left -= 1
    if n is None or left:
        raise ValueError('missing header or incorrect clause count')
    d = n.bit_length() - 1
    for i in range(n):
        for bit in range(d):
            j = i | (1 << bit)
            if i != j and (i, j) not in arcs:
                raise ValueError('missing cover implication')
    return d


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cnf', type=Path)
    parser.add_argument('--map', type=Path)
    args = parser.parse_args()
    perm = list(map(int, args.map.read_text().split())) if args.map else None
    with args.cnf.open() as source:
        print(f'Certified bijection to monotone Boolean functions. Count = A000372({check(source, perm)})')
