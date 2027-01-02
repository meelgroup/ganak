#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Independent matching check for a saturated subclass of guarded choices.

Use on an ordinary DIMACS input (optionally .xz). Each model must be a
source-to-switch matching followed by a switch-to-terminal bijection.
Supports only disjoint complete bipartite source-to-switch blocks. Reject
unsupported shapes. No use of the solver's dynamic program or group order.
"""
import argparse
from collections import defaultdict
import lzma
from math import factorial, perm
from pathlib import Path
import random
import re
import subprocess
import tempfile


def matching(n, clauses):
    # Recover the disjoint signed cliques from all binary rows.
    neighbors = defaultdict(set)
    for row in clauses:
        if len(row) == 2:
            a, b = (-x for x in row)
            assert abs(a) != abs(b)
            neighbors[a].add(b)
            neighbors[b].add(a)
    assert sorted(map(abs, neighbors)) == list(range(1, n + 1))
    groups = {frozenset(ns | {v}) for v, ns in neighbors.items()}
    for group in groups:
        for v in group:
            assert neighbors[v] == group - {v}
    outputs = []
    inputs = {}
    for row in clauses:
        if len(row) == 2:
            continue
        assert len(row) > 2 and len(set(map(abs, row))) == len(row)
        trigger = [-x for x in row if x not in neighbors]
        if trigger:
            assert len(trigger) == 1 and trigger[0] not in inputs
            inputs[trigger[0]] = frozenset(row) - {-trigger[0]}
        else:
            outputs.append(set(row))
    sources = [g for g in groups if not g.intersection(inputs)]
    switches = [g for g in groups if g.intersection(inputs)]
    assert len(sources) == len(outputs) > 0
    assert switches and all(len(o) == len(switches) for o in outputs)

    # Every switch offers exactly one option per terminal, with an
    # identical input set. Each source option feeds just one switch.
    owner = {}
    for i, group in enumerate(switches):
        assert len(group) == len(outputs) and group <= inputs.keys()
        assert all(len(group & o) == 1 for o in outputs)
        assert len(set.union(*(o & group for o in outputs))) == len(outputs)
        feed, = {inputs[v] for v in group}
        for v in feed:
            assert v not in owner
            owner[v] = i
    assert set(owner) == set().union(*sources)

    # Complete blocks let us count injections by falling factorials.
    blocks = defaultdict(int)
    for group in sources:
        available = frozenset(owner[v] for v in group)
        assert len(available) == len(group)
        blocks[available] += 1
    assert sum(map(len, blocks)) == len(switches) == len(frozenset.union(*blocks))
    count = factorial(len(outputs))
    for block, size in blocks.items():
        count *= perm(len(block), size)
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--binary', help='also cross-check both orderings in Ganak')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('run without Python optimization')
    source = lzma.open if args.input.suffix == '.xz' else open
    clauses = []
    with source(args.input, 'rt') as f:
        for line in f:
            if line.startswith('p cnf'):
                n, m = map(int, line.split()[2:])
            elif line.strip() and not line.startswith('c'):
                row = list(map(int, line.split()))
                assert row.pop() == 0 and 0 not in row
                clauses.append(row)
    assert len(clauses) == m
    expected = matching(n, clauses)
    print('Independent matching count', expected)
    if not args.binary:
        return
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / 'test.cnf'
        for seed in range(2):
            if seed:
                rng = random.Random(175129)
                names = [0] + rng.sample(range(1, n + 1), n)
                names = [x * rng.choice([-1, 1]) for x in names]
                rng.shuffle(clauses)
                for row in clauses:
                    rng.shuffle(row)
                    row[:] = [names[abs(x)] * (1 if x > 0 else -1) for x in row]
                assert matching(n, clauses) == expected
            with path.open('w') as f:
                print('p cnf', n, len(clauses), file=f)
                for row in clauses:
                    print(*row, 0, file=f)
            cmd = [args.binary, '--groupedsweep', '0', '--seed', str(seed), '--threads', '1', '--prob', '0',
                   '--verb', '1', '--mode', '0'] + (['--td', '0'] if seed else [])
            proc = subprocess.run(cmd + [path], text=True, capture_output=True, timeout=60)
            route = re.search(r'\[activated\] counted .+', proc.stdout)
            value = re.search(r'^c s exact arb int (\d+)$', proc.stdout, re.M)
            assert route and value and int(value[1]) == expected, proc.stdout[-2000:] + proc.stderr[-1000:]
            print('Seed', seed, route[0])


if __name__ == '__main__':
    main()
