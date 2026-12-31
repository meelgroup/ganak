#!/usr/bin/env python3
"""Shuffle an unweighted projected CNF with one clause per line.

Usage: python3 permute_projected.py input.cnf > shuffled.cnf
"""
import random
import sys

rng = random.Random(0)
with open(sys.argv[1]) as source:
    header = next(source)
    print(header.strip())
    n = int(header.split()[2])
    names = list(range(1, n + 1))
    rng.shuffle(names)
    names.insert(0, 0)
    clauses = []
    for line in source:
        if line.startswith('c p show'):
            print('c p show', *[names[int(x)] for x in line.split()[3:]])
        elif line.startswith('c p weight'):
            raise ValueError('only unweighted inputs supported')
        elif not line.startswith('c') and line.strip():
            lits = [names[abs(x)] * (1 if x > 0 else -1) for x in map(int, line.split()[:-1])]
            rng.shuffle(lits)
            clauses.append(lits)
rng.shuffle(clauses)
for row in clauses:
    print(*row, 0)
