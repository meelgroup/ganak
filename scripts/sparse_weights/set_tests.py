"""Brute-force weighted set counts including asymmetric, zero and non-normalized pairs."""

import json
import math
import pathlib
import random
import tempfile
import time
from collections import Counter

from condition import read
from set_core import Reject
from weighted_sets import Q, solve

rng = random.Random(137036)


def make(path, g, k, b, w):
    n = len(g)
    clauses = [list(range(k * i + 1, k * i + 1 + d)) for i, d in enumerate(b)]
    for i, neighbors in enumerate(g):
        for j in neighbors:
            if i >= j:
                continue
            clauses.extend([[-(k * i + h + 1), -(k * j + h + 1)] for h in range(k)])
    rng.shuffle(clauses)
    lines = ["c t wmc", f"p cnf {n * k} {len(clauses)}"]
    for c in clauses:
        rng.shuffle(c)
        lines.append(" ".join(map(str, c)) + " 0")
    for s, v in w.items():
        lines.append(f"c p weight {s} {v} 0")
    path.write_text("\n".join(lines) + "\n")


def brute(p):
    n, rows, w = read(p)
    pos, neg = [], []
    for row in rows:
        L = map(int, row.split()[:-1])
        a = b = 0
        for x in L:
            if x > 0:
                a |= 1 << (x - 1)
            else:
                b |= 1 << (-x - 1)
        if a:
            pos.append(a)
        if b:
            neg.append(b)
    ans = Q(0)
    for z in range(1 << n):
        if any(not (m & z) for m in pos) or any(m & z == m for m in neg):
            continue
        ans += math.prod(w[i if z & (1 << (i - 1)) else -i] for i in range(1, n + 1))
    return ans


def main():
    stats = Counter()
    t = time.monotonic()
    with tempfile.TemporaryDirectory() as td:
        p = pathlib.Path(td) / "ctrl.cnf"
        for it in range(380):
            k = rng.choice([1, 2, 2, 3])
            n = rng.randint(k, min(k + 3, 14 // k))
            g = [set() for _ in range(n)]
            for i in range(n):
                for j in range(i):
                    if i < k or rng.random() < 0.45:
                        g[i].add(j)
                        g[j].add(i)
            b = [rng.randint(1, k) for i in range(n)]
            if it % 3 == 0:
                b = [k] * n
            w = {}
            for i in range(1, n * k + 1):
                a, bb = rng.choice(
                    [
                        (1, 1),
                        (1, 1),
                        (3, 4),
                        (1, 7),
                        (2, 2),
                        (1, 3),
                        (0, 1),
                        (2, 0),
                        (1, 1),
                        (1, 1),
                    ]
                )
                if it % 4 == 0:
                    a, bb = 1, 1
                w[i] = Q(a, 5)
                w[-i] = Q(bb, 5)
            make(p, g, k, b, w)
            try:
                local = Counter()
                r = solve(p, local)
            except Reject:
                stats["declines"] += 1
                continue
            q = brute(p)
            assert q == r, (it, q, r, p.read_text())
            stats["equal"] += 1
            stats["positive"] += int(r > 0)
            stats["free_weighted"] += int(local["max_free"] > 0)
    stats["wall_s"] = time.monotonic() - t
    print(json.dumps(stats))


if __name__ == "__main__":
    main()
