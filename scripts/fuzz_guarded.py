#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check guarded projections against exhaustive, independent counts."""
import argparse
import itertools
from pathlib import Path
import random
import re
import subprocess
import tempfile


def instance(rng):
    # Two 2-bit words. 5 aliases one shown variable, 6 is fixed.
    # The disjunction of bit differences controls a residual literal.
    clauses = [[-5, 1], [5, -1], [6], [-6, -2, 1]]
    shown = [5, 2, 3, 4, 6]
    for a, b, x in [(1, 3, 7), (2, 4, 8)]:
        clauses += [[-a, -b, -x], [a, b, -x], [-a, b, x], [a, -b, x]]
    clauses += [[-9, 7, 8], [9, -7], [9, -8]]
    # Two unary guards give the two words different incidence.
    for a, b, x in [(1, 2, 10), (3, 4, 11)]:
        clauses += [[-x, a, b], [x, -a], [x, -b]]
    signed = lambda i: rng.choice([-i, i])
    for g in [9, 10, 11]:
        clauses.append([signed(g), signed(rng.choice([12, 13]))])
    clauses.append([signed(12), signed(13)])
    if rng.getrandbits(1):
        clauses.append([signed(1), signed(2), signed(12)])
    if rng.getrandbits(1):
        clauses.append([signed(rng.choice([1, 2])), signed(rng.choice([3, 4]))])
    return 13, shown, clauses


def brute(n, shown, clauses):
    seen = set()
    for b in itertools.product([False, True], repeat=n):
        if all(any(b[abs(lit) - 1] == (lit > 0) for lit in c) for c in clauses):
            seen.add(tuple(b[x - 1] for x in shown))
    return len(seen)


def network(rng, size):
    # A wider cut with a hard prefix and an independent suffix.
    # Enumerate visible words and all latent values. The Tseitin wires
    # are total functions and need no extra choices in this reference.
    shown = list(range(1, 2 * size + 1))
    latent = list(range(len(shown) + 1, len(shown) + 6))
    clauses = [latent[:], [-x for x in latent]]
    gates = []
    last = latent[-1]
    forbidden = []
    for i in range(size):
        for j in range(i, size):
            if i == j:
                a, b = 2 * i + 1, 2 * i + 2
            else:
                a, b = last + 1, last + 2
                last += 2
                for bit, x in enumerate([a, b], 1):
                    u, v = 2 * i + bit, 2 * j + bit
                    clauses.extend([[-u, -v, -x], [u, v, -x], [-u, v, x], [u, -v, x]])
                if i == 0 and j % 2:
                    clauses.append([a, b])
                    forbidden.append((i, j))
            last += 1
            clauses.extend([[-last, a, b], [last, -a], [last, -b]])
            # Shared signed consequences test interning and opposed queries.
            same = rng.choice([False, True])
            values = [rng.choice([0, 1]) for _ in latent]
            guard = last if same else -last
            for x, bit in zip(latent, values):
                clauses.append([guard, x if bit else -x])
            # Private implications are redundant in the reference count
            # and exercise all four 64-bit words of the assumption mask.
            if size == 5:
                for _ in range(13):
                    last += 1
                    clauses.append([guard, last])
                    clauses.append([-last, latent[0] if values[0] else -latent[0]])
            gates.append((i, j, same, tuple(values)))

    count = 0
    witnesses = [bits for bits in itertools.product(range(2), repeat=len(latent))
                 if any(bits) and not all(bits)]
    for words in itertools.product(range(4), repeat=size):
        if any(words[i] == words[j] for i, j in forbidden):
            continue
        required = {bits for i, j, same, bits in gates
                    if (words[i] == (words[j] if i != j else 0)) == same}
        count += any(required <= {bits} for bits in witnesses)
    return (last, shown, clauses), count


def pad(problem, projected, hidden):
    # The signed permutation in run() scatters these holes across
    # the variable numbering, including before the first active bit.
    n, shown, clauses = problem
    free = list(range(n + 1, n + 1 + projected))
    return n + projected + hidden, shown + free, clauses


def write_cnf(rng, path, n, shown, clauses, ordinary=False):
    ids = list(range(1, n + 1))
    rng.shuffle(ids)
    ids = [0] + [rng.choice([x, -x]) for x in ids]
    rows = []
    for c in clauses:
        row = [ids[abs(x)] * (1 if x > 0 else -1) for x in c]
        rng.shuffle(row)
        rows.append(row)
    rng.shuffle(rows)
    with path.open('w') as f:
        print('p cnf', n, len(rows), file=f)
        print('c t mc' if ordinary else 'c t pmc', file=f)
        for row in rows:
            print(*row, 0, file=f)
        if not ordinary:
            print('c p show', *(abs(ids[v]) for v in shown), 0, file=f)


def run(binary, rng, path, n, shown, clauses, reverse, marker='[guarded] words', ordinary=False):
    write_cnf(rng, path, n, shown, clauses, ordinary)
    # A count on the normalized view would come before the guarded route.
    r = subprocess.run([binary, '--mode', '0', '--normalizework', '0', '--threads', '1', '--prob', '0',
                        '--seed', '0', '--verb', '2', '--guardedreverse', str(reverse), str(path)],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    m = re.search(r'^c s exact arb int (\d+)$', r.stdout, re.M)
    if r.returncode or not m or marker not in r.stdout:
        raise AssertionError((path.read_text(), r.stdout))
    return int(m[1])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary')
    parser.add_argument('--seed', type=int, default=111)
    parser.add_argument('--cases', type=int, default=100)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / 'guarded.cnf'
        for i in range(args.cases):
            if i % 4:
                problem = instance(rng)
                expected = brute(*problem)
            else:
                problem, expected = network(rng, rng.randint(3, 5))
            if i % 3 == 0:
                free = rng.choice([0, 1, 2, 65, 193])
                problem = pad(problem, free, rng.randrange(1, 30))
                expected <<= free
            for reverse in [0, 1]:
                got = run(args.binary, rng, path, *problem, reverse)
                if got != expected:
                    raise AssertionError((i, got, expected, path.read_text()))
    print(f'{args.cases} formulas, both orders, all counts correct')
