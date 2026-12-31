#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Independently count related projected CNFs over a signed input box.

Requires python-sat. Each contiguous word in the show list is little-endian.
Supply one inclusive --range MIN MAX per word. For the counterSharp pair
use --range -500 499 --range -500 499 and the two original CNFs.

CaDiCaL excludes assignments outside the box. Within it, propagate one bit
per tuple. A hidden value is accepted only when forced in every lane by the
common clauses. The checker refuses incomplete proofs or conflicting pins.
"""
import argparse
from collections import defaultdict, deque
import itertools
import lzma
import sys
from pathlib import Path


def read(path):
    header = None
    show, clauses = [], set()
    count = 0
    with (lzma.open if path.suffix == '.xz' else open)(path, 'rt') as stream:
        for line in stream:
            fields = line.split()
            if not fields:
                continue
            if fields[:2] == ['p', 'cnf'] and header is None:
                header = tuple(map(int, fields[2:]))
            elif fields[:3] == ['c', 'p', 'show'] and fields[-1] == '0':
                show.extend(map(int, fields[3:-1]))
            elif fields[0] == 'c' and fields[:2] != ['c', 'p']:
                if fields[:2] == ['c', 't'] and fields[2:] != ['pmc']:
                    raise ValueError('Expected unweighted projected CNF')
            elif fields[0] not in ('c', 'p') and fields[-1] == '0':
                row = tuple(map(int, fields[:-1]))
                if not row or not header or any(not 1 <= abs(v) <= header[0] for v in row):
                    raise ValueError('Empty or invalid clause')
                clauses.add(row)
                count += 1
            else:
                raise ValueError(f'Unsupported input line in {path}')
    n, m = header
    if count != m or not show or len(set(show)) != len(show) or not all(1 <= v <= n for v in show):
        raise ValueError('Invalid clause count or projection')
    return n, show, clauses


def exclude_outside(clauses, words, ranges, n):
    from pysat.solvers import Solver

    # Proving UNSAT even on a subset suffices. Try nearby clauses and
    # short implications first to avoid solving unrelated large circuits.
    bound = 2 * max(itertools.chain.from_iterable(words))
    small = (row for row in clauses if len(row) <= 2 or max(map(abs, row)) <= bound)
    for subset in (small, clauses):
        with Solver(name='cadical195', bootstrap_with=subset) as sat:
            for j, (word, domain) in enumerate(zip(words, ranges)):
                guard = n + j + 1
                for x in domain:
                    sat.add_clause([guard] + [-v if x >> b & 1 else v for b, v in enumerate(word)])
                if sat.solve(assumptions=[-guard]) is not False:
                    break
            else:
                return
    raise ValueError('The common clauses do not imply the supplied ranges')


def initial(words, ranges):
    # Use negative integers to replicate the top lane indefinitely.
    # Bitwise inversion is then logical negation including the top lane.
    values = {}
    total = 1
    for domain in ranges:
        total *= len(domain)
    repeat = 1
    for word, domain in reversed(list(zip(words, ranges))):
        for j, v in enumerate(word):
            pattern = sum(((x >> j) & 1) << (k * repeat) for k, x in enumerate(domain))
            pattern *= (1 << repeat) - 1
            length = repeat * len(domain)
            tiled = pattern * (((1 << total) - 1) // ((1 << length) - 1))
            if tiled >> (total - 1):
                tiled -= 1 << total
            values[v] = tiled
        repeat *= len(domain)
    return values, repeat


def failed(row, values):
    mask = -1
    for l in row:
        mask &= ~values[l] if l > 0 else values[-l]
        if not mask:
            break
    return mask


def plan(clauses, values):
    # Sample values choose an evaluation order only. All implications
    # needed to justify that order are checked again on every full batch.
    use, pins, todo = defaultdict(list), defaultdict(int), deque()
    remaining, order = [], list(values)
    for k, row in enumerate(clauses):
        count = 0
        for l in row:
            if abs(l) not in values:
                use[abs(l)].append(k)
                count += 1
        remaining.append(count)
        if count == 1:
            todo.append(k)
    while todo:
        k = todo.popleft()
        if remaining[k] != 1:
            continue
        row = clauses[k]
        lit = next(l for l in row if abs(l) not in values)
        pins[lit] |= failed((l for l in row if l != lit), values)
        if pins[lit] | pins[-lit] != -1:
            continue
        v = abs(lit)
        values[v] = pins[v]
        order.append(v)
        for i in use[v]:
            remaining[i] -= 1
            if remaining[i] == 1:
                todo.append(i)
    if any(remaining):
        raise ValueError('Common clauses left unresolved')
    return order


def group_by_last(clauses, order, shown, tests):
    rank = {v: i for i, v in enumerate(order)}
    groups = {v: ([], []) for v in order}
    last = {v: v for v in order}
    for row in clauses:
        lit = max(row, key=lambda x: rank[abs(x)])
        v = abs(lit)
        args = tuple(l for l in row if l != lit)
        groups[v][lit < 0].append(args)
        for l in args:
            if rank[last[abs(l)]] < rank[v]:
                last[abs(l)] = v
    keep = {abs(l) for rows in tests for row in rows for l in row}
    drop = defaultdict(list)
    for v, end in last.items():
        if v not in keep:
            drop[end].append(v)
    return [(v, v in shown, groups[v], drop[v]) for v in order]


def evaluate(steps, tests, words, ranges):
    values, size = initial(words, ranges)
    for v, visible, groups, discard in steps:
        masks = []
        for rows in groups:
            mask = 0
            for args in rows:
                mask |= failed(args, values)
                if mask == -1:
                    break
            masks.append(mask)
        pos, neg = masks
        if visible:
            if (pos & ~values[v]) or (neg & values[v]):
                raise ValueError('Common clause excludes a visible assignment')
        elif pos != ~neg:
            raise ValueError(f'Missing or conflicting pin for {v}')
        else:
            values[v] = pos
        for dead in discard:
            del values[dead]
    accepted = []
    for rows in tests:
        mask = (1 << size) - 1
        for row in rows:
            mask &= ~failed(row, values)
        accepted.append(mask)
    return [mask.bit_count() for mask in accepted], (accepted[0] & accepted[1]).bit_count()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs', nargs=2, type=Path)
    parser.add_argument('--range', action='append', dest='bounds', nargs=2, type=int, required=True)
    parser.add_argument('--batch', type=int, default=100, help='values per batch on the first axis')
    args = parser.parse_args()
    n, show, left = read(args.inputs[0])
    other, projection, right = read(args.inputs[1])
    width, tail = divmod(len(show), len(args.bounds))
    if n != other or show != projection or tail or not width or args.batch < 1:
        raise ValueError('Incompatible projections or batch size')
    words = [show[i:i+width] for i in range(0, len(show), width)]
    ranges = [range(lo, hi+1) for lo, hi in args.bounds]
    limit = 1 << (width - 1)
    if any(not r or r.start < -limit or r.stop > limit for r in ranges):
        raise ValueError('Out of range for signed words')
    tests = [left - right, right - left]
    common = list(left & right)
    del left, right
    exclude_outside(common, words, ranges, n)
    print(len(common), 'common clauses, outside box UNSAT', flush=True)
    # Vary each input through its range while the others sample their
    # low, middle and high values. An unlucky plan can only decline.
    sample = {}
    for j in range(len(ranges)):
        grid = [r if k == j else [r[0], r[len(r)//2], r[-1]]
                for k, r in enumerate(ranges)]
        chunk, size = initial(words, grid)
        for v, bits in chunk.items():
            sample[v] = (sample[v] << size) | (bits & ((1 << size) - 1)) if v in sample else bits
    order = plan(common, sample)
    steps = group_by_last(common, order, set(show), tests)
    del common
    totals, overlap = [0, 0], 0
    for i in range(0, len(ranges[0]), args.batch):
        part = [ranges[0][i:i+args.batch]] + ranges[1:]
        counts, both = evaluate(steps, tests, words, part)
        totals = [a + b for a, b in zip(totals, counts)]
        overlap += both
        print('through', part[0][-1], 'totals', *totals, 'overlap', overlap, flush=True)


def self_test():
    # The hidden output is the XOR of the sign of x and the parity of y.
    # Check all nonempty signed intervals at small widths by plain iteration.
    checks = 0
    for width in range(1, 4):
        words = [list(range(1, width + 1)), list(range(width + 1, 2 * width + 1))]
        a, b, z = width, width + 1, 2 * width + 1
        clauses = [(a, b, -z), (-a, -b, -z), (-a, b, z), (a, -b, z)]
        tests = [[(z,)], [(-z,)]]
        bound = 1 << (width - 1)
        intervals = [range(i, j) for i in range(-bound, bound) for j in range(i + 1, bound + 1)]
        for xs, ys in itertools.product(intervals, repeat=2):
            values, size = initial(words, [xs, ys])
            shown = set(values)
            order = plan(clauses, values)
            steps = group_by_last(clauses, order, shown, tests)
            got, overlap = evaluate(steps, tests, words, [xs, ys])
            want = sum((x < 0) ^ (y & 1) for x in xs for y in ys)
            if got != [want, size - want] or overlap:
                raise ValueError(f'Projection mismatch for {xs}, {ys}')
            checks += 1
    print(checks, 'signed boxes matched enumeration')


if __name__ == '__main__':
    if sys.argv[1:] == ['--self-test']:
        self_test()
    else:
        main()
