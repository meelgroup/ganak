"""Cross-check the C++ decoder on CNFs, independently of any original variable order."""

import collections
import itertools
import json
import random
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from profiles import transfer

base = Path(sys.argv[1]).resolve()
rng = random.Random(921546)


def emit(path, n, C, randomize=False, signed=False):
    a = list(range(1, n + 1))
    if randomize:
        rng.shuffle(a)
    if signed:
        a = [x if rng.getrandbits(1) else -x for x in a]
    clauses = [[a[abs(v) - 1] * (1 if v > 0 else -1) for v in c] for c in C]
    if randomize:
        rng.shuffle(clauses)
        for c in clauses:
            rng.shuffle(c)
    with path.open("w") as f:
        print("p cnf", n, len(clauses), file=f)
        for c in clauses:
            print(*c, 0, file=f)
    return clauses


def brute(n, C):
    # Bit-parallel truth tables over all 2^n assignments, no semantic solver calls.
    allones = (1 << (1 << n)) - 1
    var = []
    for i in range(n):
        run = 1 << i
        var.append(((1 << run) - 1) * (allones // ((1 << (2 * run)) - 1)) << run)
    z = allones
    for c in C:
        acc = 0
        for v in c:
            acc |= var[abs(v) - 1] ^ (allones if v < 0 else 0)
        z &= acc
    return z.bit_count()


def one(path):
    t = time.perf_counter()
    a = subprocess.check_output([base, path], text=True, timeout=12).strip().split()
    return dict(
        count=a[0],
        iso=int(a[1]),
        branches=int(a[2]),
        terms=int(a[3]),
        states=int(a[4]),
        wall=time.perf_counter() - t,
        kernel_and_parse=float(a[5]),
    )


def randomized(tmp):
    start = time.monotonic()
    stats = collections.Counter()
    for trial in range(1200):
        k = rng.randint(2, 4)
        n = rng.randint(max(k, 3), min(17 // k, 7))
        G = [set() for _ in range(n)]
        for x, y in itertools.combinations(range(n), 2):
            if y < k or y == x + 1 or (x == 0 and y == n - 1) or rng.random() < 0.25:
                G[x].add(y)
                G[y].add(x)
        pref = [rng.randint(1, k) for _ in range(n)]
        nested = trial % 3 == 0
        if nested:
            pos = [list(range(k * i + 1, k * i + v + 1)) for i, v in enumerate(pref)]
        else:
            pos = [
                [i * k + j + 1 for j in range(k) if j == 0 or rng.getrandbits(1)]
                for i in range(n)
            ]
        neg = [
            [-x * k - c - 1, -y * k - c - 1]
            for x in range(n)
            for y in G[x]
            if y > x
            for c in range(k)
        ]
        changed = trial % 7 == 0
        if changed:
            neg.pop(rng.randrange(len(neg)))
        signed = bool(trial % 2)
        f = tmp / "temp.cnf"
        C = emit(f, k * n, pos + neg, True, signed)
        ans = brute(n * k, C)
        if nested and not changed:
            st = collections.Counter()
            z = transfer(G, k, pref, st)
            assert z == ans, (G, k, pref, z, ans)
            stats["frontier_brute"] += 1
        row = one(f)
        if row["count"] == "decline":
            assert changed, (trial, G, pos)
            stats["mutation_declined"] += 1
        else:
            assert int(row["count"]) == ans, (C, row, ans)
            stats["native_brute"] += 1
            if signed:
                stats["signed"] += 1
            if changed:
                stats["mutation_verified"] += 1
            if not nested:
                P = [{(x - 1) % k for x in c} for c in pos]
                stats["incomparable_eligibility"] += int(
                    any(not u <= v and not v <= u for u in P for v in P)
                )
    return dict(stats, seed=921546, wall=time.monotonic() - start)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as d:
        path = Path(d)
        print(json.dumps(randomized(path)), flush=True)
