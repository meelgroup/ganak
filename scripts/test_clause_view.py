#!/usr/bin/env python3
"""Compare Ganak's actual parser and normalized direct path with explicit truth tables."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
import random
import re
import subprocess
import tempfile


def truth(n, rows, shown, prices):
    seen = set()
    for bits in product((False, True), repeat=n):
        if all(any(bits[abs(x) - 1] == (x > 0) for x in c) for c in rows):
            seen.add(tuple(v if bits[v - 1] else -v for v in shown))
    return bool(seen), sum(prod(prices.get(l, 1) for l in a) for a in seen)


def cases(rng, size):
    # Replacing a zero literal price by a hard ban can remove the last
    # satisfying assignment. The mass is still zero but the CNF is SAT.
    yield 3, [[1], [-1, 3], [-2, 3], [-3, 1, 2]], [], {1: 0, -1: 1}
    yield 3, [[1], [-1], [-1, 3], [-2, 3], [-3, 1, 2]], [], {1: 0, -1: 1}
    yield 4, [[-3, 1, 2], [3, -1], [3, -2], [-4, 1, 2], [4, -1], [4, -2]], [], {3: -1, -3: 3}
    yield 8, [[1, 2, 3, 4, 5, 6, 7], [8, 1, 2, 3, 4, 5, 6]], [2, 4, 7, 8], {2: 2, -2: 3}
    for t in range(size):
        n = rng.randint(5, 9)
        order = rng.sample(range(1, n + 1), n)
        signed = [v * rng.choice((1, -1)) for v in order]
        rows = []
        for j in range(3, n):
            inputs = rng.sample(signed[:j], rng.randint(2, min(j, 4)))
            z = signed[j]
            rows.append([-z] + inputs)
            rows.extend([z, -x] for x in inputs)
        if t % 5 == 0:
            rows.pop()  # a one-way constraint is not a definition
        for _ in range(rng.randrange(6)):
            row = rng.sample(signed, rng.randint(1, 4))
            rows.append([x * rng.choice((1, -1)) for x in row])
        rng.shuffle(rows)
        shown = sorted(rng.sample(order, rng.randint(1, n-1))) if t % 2 else []
        prices = {}
        if t % 4 >= 2:
            priced = shown or order
            for v in rng.sample(priced, rng.randint(1, len(priced))):
                prices[v] = rng.randrange(4)
                prices[-v] = rng.randrange(4)
        yield n, rows, shown, prices


def run(binary, size):
    counts = Counter()
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / 'trial.cnf'
        for i, (n, rows, shown, prices) in enumerate(cases(random.Random(137), size)):
            kind = ('p' if shown else '') + ('w' if prices else '') + 'mc'
            expected = truth(n, rows, shown or list(range(1, n+1)), prices)
            with path.open('w') as stream:
                print('p cnf', n, len(rows), file=stream)
                print('c t', kind, file=stream)
                if shown:
                    print('c p show', *shown, 0, file=stream)
                for x, q in prices.items():
                    print('c p weight', x, q, 0, file=stream)
                for c in rows:
                    print(*c, 0, file=stream)
            # The view's own work pool must only ever decide where the
            # count comes from. Exhaust it at every stage on a few cases.
            limits = [(work, 1 << 24) for work in ([0, 1, 1 << 28] if i < 8 else [1 << 28])]
            if i % 7 == 0:
                limits += [(1 << 28, pool) for pool in (0, 1, 40, 400, 4000)]
            for work, pool in limits:
                args = [binary, '--mode', str(int(bool(prices))), '--threads', '1',
                        '--seed', '0', '--prob', '0', '--verb', '2',
                        '--normalizework', str(work), '--viewwork', str(pool), str(path)]
                result = subprocess.run(args, text=True, capture_output=True, timeout=30)
                answer = re.findall(r'^c s exact arb (?:int|frac) (.+)$', result.stdout, re.M)
                status = re.findall(r'^s (UNSATISFIABLE|SATISFIABLE)$', result.stdout, re.M)
                if (result.returncode not in (0, 10, 20) or len(answer) != 1 or len(status) != 1
                        or (status[0] == 'SATISFIABLE', Fraction(answer[0])) != expected):
                    raise RuntimeError((i, work, pool, expected, path.read_text(), result.stdout[-1600:], result.stderr))
                counts[kind] += 1
                if '[normalize] removed' in result.stdout:
                    counts['view'] += 1
                if i == 0 and work > 1 and '[normalize] retry original input' not in result.stdout:
                    raise RuntimeError("Zero total requires checking the original CNF")
        path.write_text('p cnf 3 3\nc t mc\nc MUST MULTIPLY BY 0 0\n1 2 -3 0\n-1 3 0\n-2 3 0\n')
        output = subprocess.check_output([binary, '--mode', '0', '--threads', '1', '--prob', '0', str(path)],
                                         text=True, timeout=30)
        if 's SATISFIABLE\n' not in output or 'c s exact arb int 0\n' not in output:
            raise RuntimeError("A zero multiplier must not change feasibility")
        counts['multiplier'] += 1
    if not counts['view']:
        raise RuntimeError("The normalization path never ran")
    print("Explicit SAT and mass comparisons passed", dict(counts))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('binary')
    parser.add_argument('--size', type=int, default=240)
    args = parser.parse_args()
    run(args.binary, args.size)
