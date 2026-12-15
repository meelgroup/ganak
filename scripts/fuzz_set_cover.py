"""Differential checks of the set-valued labelling shortcut (src/set_cover*.hpp)
on ordinary signed and unsigned CNFs. Needs a ganak built with -DSET_COVER=ON.

Run 'python3 -B scripts/fuzz_set_cover.py build/ganak > fuzz-set-cover.jsonl'.
Each input is passed through stdin. The two independent oracles are small
column-wise coverage DP and direct assignment of a clique and pair gadgets.
No Petri source, project data, or stored answers are imported by the tests.
"""
from pathlib import Path
import argparse
import collections
import functools
import hashlib
import itertools
import json
import math
import random
import re
import subprocess
import sys
import time


def independent_columns(q, required, edges):
    """Enumerate independent sets per label. Track satisfied row ORs."""
    states = {0: 1}
    choices = [m for m in range(1 << len(required))
               if not any((m >> u) & (m >> v) & 1 for u, v in edges)]
    for j in range(q):
        eligible = sum(1 << u for u, x in enumerate(required) if (x >> j) & 1)
        nxt = collections.Counter()
        for m in choices:
            for s, z in states.items():
                nxt[s | (m & eligible)] += z
        states = nxt
    return states[(1 << len(required)) - 1]


def pairs_oracle(q, required, pairs):
    """Fix the clique's q! permutations and enumerate independent pair choices."""
    full = (1 << q) - 1

    @functools.lru_cache(maxsize=None)
    def factor(x, y, k, l):
        return sum(1 for u in range(1, full + 1)
                   if (u & required[x]) and not (u >> k) & 1
                   for v in range(1, full + 1)
                   if (v & required[y]) and not (v >> l) & 1 and not (u & v))

    total = 0
    for pi in itertools.permutations(range(q)):
        if any(not (required[i] >> pi[i]) & 1 for i in range(q)):
            continue
        total += math.prod(factor(x, y, pi[a], pi[c]) for x, y, a, c in pairs)
    return total


def dimacs(q, required, edges, shuffle=None):
    nv = q * len(required)
    cnf = [[q*i + j + 1 for j in range(q) if (m >> j) & 1]
           for i, m in enumerate(required)]
    cnf.extend([-q*u-j-1, -q*v-j-1] for u, v in edges for j in range(q))
    if shuffle is not None:
        order = list(range(1, nv + 1))
        shuffle.shuffle(order)
        sign = [shuffle.choice([1, -1]) for _ in order]
        cnf = [[order[abs(x)-1] * sign[abs(x)-1] * (1 if x > 0 else -1)
                for x in c] for c in cnf]
        shuffle.shuffle(cnf)
        for c in cnf:
            shuffle.shuffle(c)
    src = f'p cnf {nv} {len(cnf)}\n'
    src += ''.join(' '.join(map(str, c)) + ' 0\n' for c in cnf)
    return src.encode('ascii')


def cases():
    seed = 60644
    rng = random.Random(seed)
    for trial in range(540):
        q = rng.randrange(1, 7)
        n = rng.randrange(2, 8)
        edges = [(u, v) for u, v in itertools.combinations(range(n), 2)
                 if (trial % 3 == 0 and v < q) or rng.randrange(3) == 0 or v == u+1]
        req = [rng.randrange(1, 1 << q) for _ in range(n)]
        if trial % 4 == 0:
            slots = list(range(q))
            rng.shuffle(slots)
            req = [sum(1 << j for j in slots[:rng.randrange(1, q+1)]) for _ in range(n)]
        answer = independent_columns(q, req, edges)
        yield 'small', seed, trial, q, req, edges, answer, rng if trial % 2 == 1 else None
    # Exercise the top mask bit and the unsigned bounds of clique and transfer.
    q = 63
    for trial, req in enumerate(([1 << 62, (1 << 63)-1], [1 << 61, 1 << 61])):
        edges = [(0, 1)]
        answer = independent_columns(q, req, edges)
        yield 'boundary', seed, trial, q, req, edges, answer, None
    trial = 2
    for q in (63, 64):
        edges = list(itertools.combinations(range(q), 2))
        req = [(1 << q)-1] * q
        yield 'boundary', seed, trial, q, req, edges, math.factorial(q), None
        req = [1 << i for i in range(q)]
        yield 'boundary', seed, trial+1, q, req, edges, 1, None
        trial += 2
    # These connected graphs have many residual subsets but a small separator.
    seed = 60645
    rng = random.Random(seed)
    for trial in range(35):
        q = rng.randrange(5, 8)
        r = rng.randrange(5, 10)
        full = (1 << q)-1
        req = [full] * q
        edges = list(itertools.combinations(range(q), 2))
        pairs = []
        for i in range(r):
            x = q + 2*i
            y = x + 1
            a, c = rng.randrange(q), rng.randrange(q)
            pairs.append((x, y, a, c))
            edges.extend([(x, y), (a, x), (c, y)])
            req.extend([rng.randrange(1, full), rng.randrange(1, full)])
        if trial % 3 == 0:
            for i in range(q):
                req[i] = rng.randrange(1, full+1) | (1 << i)
        answer = pairs_oracle(q, req, pairs)
        yield 'pairs', seed, trial, q, req, edges, answer, None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('--timeout', type=float, default=8)
    parser.add_argument('--setcover', type=int, choices=[0, 1], default=1)
    args = parser.parse_args()
    command = [args.binary.resolve(), '--mode', '0', '--prob', '0', '--threads', '1',
               '--setcover', str(args.setcover), '--verb', '1']
    digest = hashlib.sha256(args.binary.read_bytes()).hexdigest()
    stats = collections.Counter()
    routes = collections.Counter()
    started = time.monotonic()
    for family, seed, trial, q, req, edges, expected, rng in cases():
        src = dimacs(q, req, edges, rng)
        nonnested = any((x & ~y) and (y & ~x) for x in req for y in req)
        row = dict(family=family, seed=seed, trial=trial, rows=len(req), slots=q,
                   signed=rng is not None, nonnested=nonnested, expected=str(expected),
                   sha256=hashlib.sha256(src).hexdigest())
        t = time.monotonic()
        try:
            p = subprocess.run(command, input=src, capture_output=True, timeout=args.timeout)
            out = p.stdout.decode(errors='replace')
            methods = re.findall(r'\[set-cover\] exact labelled count, method (\S+)', out)
            answers = re.findall(r'^c s exact arb int (\d+)', out, re.MULTILINE)
            ok = p.returncode == 0 and answers == [str(expected)]
            row.update(exit=p.returncode, answers=answers, ok=ok,
                       route=methods[-1] if methods else 'fallback')
            if not ok:
                row['diagnostic'] = (out + p.stderr.decode(errors='replace'))[-1000:]
        except subprocess.TimeoutExpired:
            row.update(ok=False, route='timeout')
        row['seconds'] = time.monotonic() - t
        stats['cases'] += 1
        stats['zero'] += expected == 0
        stats['signed'] += rng is not None
        stats['nonnested'] += nonnested
        stats['failed'] += not row['ok']
        routes[row['route']] += 1
        print(json.dumps(row), flush=True)
    total = dict(totals=stats, methods=routes, elapsed_s=time.monotonic()-started,
                 binary_sha256=digest, flags=command[1:])
    print(json.dumps(total), flush=True)
    print(json.dumps(total), file=sys.stderr)
    return 1 if stats['failed'] else 0


if __name__ == '__main__':
    sys.exit(main())
