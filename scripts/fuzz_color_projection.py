#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Brute-force projected bit encodings, including mutations and renamings."""
import argparse
from fractions import Fraction
from itertools import product
from pathlib import Path
import random
import re
import subprocess
import tempfile


def instance(rng, index):
    k = rng.choice([3, 4, 5, 6, 7])
    pair = index % 10 == 3
    if pair:
        k = rng.choice([3, 4])
    width = (k - 1).bit_length()
    vertices = 3 if pair else rng.randint(3, 14 // width)
    large = index % 20 == 7
    if large:
        vertices = (210 // k if k <= 5 else 3) * k
    n = width * vertices
    # Change the codebook independently at each vertex.
    codes = [rng.sample(range(1 << width), k) for _ in range(vertices)]

    def exclude(v, code):
        return [(v * width + i + 1) * (-1 if code & (1 << i) else 1)
                for i in range(width)]

    clauses = []
    for v in range(vertices):
        for c in set(range(1 << width)) - set(codes[v]):
            clauses.append(exclude(v, c))
    for v in range(1, vertices):
        for u in range(v):
            if large:
                if min(v - u, vertices + u - v) >= k:
                    continue
            elif u + 1 != v and rng.random() >= 0.4:
                continue
            for c in range(k):
                clauses.append(exclude(u, codes[u][c]) + exclude(v, codes[v][c]))
    if large:
        # Exercise multiple mask words and large palettes while keeping
        # the number of unpinned Boolean variables small.
        for v in range(vertices - 3):
            clauses.extend([[-lit] for lit in exclude(v, codes[v][v % k])])
    else:
        for v in rng.sample(range(vertices), rng.randrange(4)):
            clauses.extend([[-lit] for lit in exclude(v, rng.choice(codes[v]))])
    if index % 5 == 0:
        row = rng.choice([r for r in clauses if len(r) == 2 * width])
        if rng.randrange(2):
            clauses.remove(row)
        else:
            row[0] *= -1
    show = rng.sample(range(1, n + 1), rng.randint(1, n - 1))
    if large:
        show = rng.sample(range(1, n + 1), min(n - 1, 230))
    if index % 4 == 1 and index % 3:
        show = list(range(1, n + 1))
    if pair:
        # A second component, fully visible or fully hidden, and two
        # isolated variables, one visible and one hidden.
        clauses += [[(x + n if x > 0 else x - n) for x in row] for row in clauses]
        if index % 20 == 3:
            show += list(range(n + 1, 2 * n + 1))
        n = 2 * n + 2
        show.append(n)
    prices = {}
    if index % 3:
        for x in rng.sample(show, rng.randint(1, len(show))):
            for lit in (x, -x):
                prices[lit] = Fraction(rng.randint(-2, 4), rng.randint(1, 5))
    return n, clauses, show, prices


def oracle(n, clauses, show, prices):
    seen = set()
    fixed = {abs(r[0]): r[0] > 0 for r in clauses if len(r) == 1}
    unknown = [x for x in range(1, n + 1) if x not in fixed]
    assignment = [fixed.get(x) for x in range(1, n + 1)]
    for values in product((False, True), repeat=len(unknown)):
        for x, bit in zip(unknown, values):
            assignment[x - 1] = bit
        if all(any(assignment[abs(x) - 1] == (x > 0) for x in row) for row in clauses):
            seen.add(tuple(x if assignment[x - 1] else -x for x in show))
    total = 0
    for model in seen:
        mass = 1
        for lit in model:
            mass *= prices.get(lit, 1)
        total += mass
    return bool(seen), total


def run(binary, path, case, rng, scramble, budget, route='[color-projection] counted'):
    n, clauses, show, prices = case
    rename = list(range(1, n + 1))
    if scramble:
        rng.shuffle(rename)
        rename = [x * rng.choice([-1, 1]) for x in rename]

    def image(lit):
        return rename[abs(lit) - 1] * (1 if lit > 0 else -1)

    rows = [[image(x) for x in row] for row in clauses]
    if scramble:
        for row in rows:
            rng.shuffle(row)
        rng.shuffle(rows)
    with path.open('w') as stream:
        print('p cnf', n, len(rows), file=stream)
        print('c t', 'pwmc' if prices else 'pmc', file=stream)
        print('c p show', *(abs(image(v)) for v in show), 0, file=stream)
        for lit, price in prices.items():
            print('c p weight', image(lit), price, 0, file=stream)
        for row in rows:
            print(*row, 0, file=stream)
    cmd = [binary, '--mode', str(int(bool(prices))), '--threads', '1', '--prob', '0',
           '--verb', '1', '--seed', str(int(scramble)), '--finitework', str(budget), str(path)]
    output = subprocess.check_output(cmd, text=True, timeout=30)
    (sat,) = re.findall(r'^s (\S+)$', output, re.M)
    (mass,) = re.findall(r'^c s exact arb (?:int|frac) (\S+)$', output, re.M)
    return (sat == 'SATISFIABLE', Fraction(mass)), route in output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ganak', default='build/ganak')
    parser.add_argument('--num', default=200, type=int)
    parser.add_argument('--seed', default=420, type=int)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    counted = runs = expected_direct = missed = 0
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / 'sample.cnf'
        for i in range(args.num):
            case = instance(rng, i)
            expected = oracle(*case)
            for shuffled in (False, True):
                budget = 1 if shuffled and i % 11 == 0 else 10**8
                result, direct = run(args.ganak, path, case, rng, shuffled, budget)
                runs += 1
                counted += direct
                if result != expected or (budget == 1 and direct):
                    raise AssertionError(f'case {i}, {result} vs {expected}, direct={direct}\n{path.read_text()}')
                if i % 5 and budget > 1:
                    expected_direct += 1
                    missed += not direct
    # Some generated cases legitimately exceed the route's gates, so require
    # the route on most eligible cases rather than on every one.
    if missed * 10 > expected_direct:
        raise AssertionError(f'route declined {missed} of {expected_direct} eligible cases')
    print(f'{runs} comparisons, {counted} direct counts, {runs - counted} fallbacks')


if __name__ == '__main__':
    main()
