"""Exact frontier transfer. Collapse numerical histories into truncated power moments."""

import functools
import hashlib
import json
import math
import resource
import sys
import time
from collections import Counter
from pathlib import Path

from anchored import Reject, need, read_cnf
from profiles import transfer as full


def solve(g, q, b, stats, limit=30000, order="frontier"):
    n = len(g)
    V = (1 << n) - 1
    H = [V ^ ((1 << v) | sum(1 << j for j in g[v])) for v in range(n)]
    need(0 < q <= 64 and n <= 500 and all(0 < u <= q for u in b), "dimensions")

    @functools.lru_cache(maxsize=500000)
    def cliques(m):
        if not m:
            return 1
        stats["clique_nodes"] += 1
        need(stats["clique_nodes"] < 1500000, "clique table")
        bit = m & -m
        return cliques(m ^ bit) + cliques(m & H[bit.bit_length() - 1])

    binom = [[math.comb(k, j) for j in range(k + 1)] for k in range(q + 1)]

    def emit(key, x, M, sign):
        # If E increases by x then (E+x)^k = sum_j choose(k,j) E^j x^(k-j).
        v = out.get(key)
        if v is None:
            v = out[key] = [0] * len(M)
        if not x:
            for j, m in enumerate(M):
                v[j] += sign * m
        else:
            for k, row in enumerate(binom[: len(M)]):
                z = 0
                for j, coef in enumerate(row):
                    z = z * x + coef * M[j]
                v[k] += sign * z
        if not any(v):
            del out[key]

    D = {((V, 1),): [1] + [0] * q}
    rem = V
    for t in range(q, 0, -1):
        pool = {i for i in range(n) if b[i] == t}
        while pool:
            if order == "frontier":
                # Favour equal neighborhoods of already eliminated vertices.
                def score(v):
                    r = rem ^ (1 << v)
                    future = {H[i] & r for i in range(n) if not ((r >> i) & 1)}
                    return len(future - {0}), (H[v] & r).bit_count(), v

                v = min(pool, key=score)
            elif order == "degree":
                v = min(pool, key=lambda i: (H[i].bit_count(), i))
            else:
                v = min(pool)
            pool.remove(v)
            bit = 1 << v
            rem ^= bit
            out = {}
            for prof, M in D.items():
                omit = {}
                add = {}
                for mask, z in prof:
                    m = mask & rem
                    omit[m] = omit.get(m, 0) + z
                    if mask & bit:
                        a = m & H[v]
                        add[a] = add.get(a, 0) + z
                E = omit.pop(0, 0)
                emit(tuple(sorted(omit.items())), E, M, -1)
                E += add.pop(0, 0)
                for m, z in add.items():
                    omit[m] = omit.get(m, 0) + z
                emit(tuple(sorted(omit.items())), E, M, 1)
            D = out
            stats["steps"] += 1
            stats["peak"] = max(stats["peak"], len(D))
            stats["entries"] += len(D)
            need(len(D) <= limit, "profile limit")
            need(stats["entries"] < 2000000, "levels")
        # Consume this column. Future dependence on E is now degree at most t-1.
        for prof, M in D.items():
            p = sum(mult * cliques(m) for m, mult in prof)
            D[prof] = [M[j + 1] + p * M[j] for j in range(t)]
    return sum(M[0] for M in D.values())


def run(p, order, limit):
    t = time.perf_counter()
    s = Counter()
    r = {"input": Path(p).name, "order": order, "cap": limit}
    try:
        g, q, b = read_cnf(p)
        if order == "full":
            a = full(g, q, b, s, limit)
        else:
            a = solve(g, q, b, s, limit, order)
        r.update(count=str(a), status="exact")
        digest = hashlib.sha256(str(a).encode()).hexdigest()
        r.update(sha256=digest)
    except Reject as e:
        r.update(status="decline", reason=str(e))
    r.update(
        stats=s,
        wall=time.perf_counter() - t,
        rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    return r


if __name__ == "__main__":
    for p in sys.argv[1:]:
        for order in ["full", "frontier", "degree", "linear"]:
            print(json.dumps(run(p, order, 30000)), flush=True)
