"""Brute-force the complete support on random ordinary projected formulas."""

import gc
import itertools
import json
import random
import time

from dag import calculate as dag
from projected import calculate


def oracle(n, P, C):
    out = set()
    for w in itertools.product([0, 1], repeat=n):
        if all(any(w[abs(x) - 1] == (x > 0) for x in c) for c in C):
            out.add(tuple(w[x - 1] for x in P))
    return out


def main():
    t = time.perf_counter()
    rng = random.Random(82716)
    tot = dict(
        seed=82716,
        cases=0,
        gated=0,
        cut=0,
        units=0,
        conflict=0,
        no_support_vars=0,
        full_projection=0,
    )

    for j in range(1200):
        gc.collect()
        n = rng.randrange(1, 10)
        P = rng.sample(range(1, n + 1), rng.randrange(n + 1))
        C = []
        for i in range(rng.randrange(0, 20)):
            w = rng.randrange(2, min(6, n) + 1) if n >= 2 else 1
            if i == 0 and j % 4 == 0:
                w = 1
            C.append(
                tuple(x * rng.choice([-1, 1]) for x in rng.sample(range(1, n + 1), w))
            )
        if n >= 3 and j % 3 == 0:
            a, b, z = rng.sample(range(1, n + 1), 3)
            if z in P:
                P.remove(z)
            C.extend([(-z, a), (-z, b), (z, -a, -b)])
        if j % 101 == 0:
            C.append(())
        if not P:
            tot["no_support_vars"] += 1
        if len(P) == n:
            tot["full_projection"] += 1
        expected = oracle(n, P, C)
        stats = {}
        order = rng.choice(["asc", "desc", "support", "occ"])
        actual = calculate(n, P, C, stats, order=order, truth=True)
        count = calculate(n, P, C, {}, order=order)
        kind = rng.choice(["asc", "desc", "support", "occ", "path", "rare", "dfs"])
        policy = rng.choice(["short", "neg", "pos", "auto"])
        support2 = dag(n, P, C, {}, order=kind, truth=True, policy=policy)
        count2 = dag(n, P, C, {}, order=kind, policy=policy)
        if support2 != expected or count2 != len(expected):
            raise AssertionError((j, P, C, support2, expected, count2))
        if actual != expected or count != len(expected):
            raise AssertionError((j, P, C, actual, expected, count))
        tot["cases"] += 1
        for k, key in [
            ("gated", "gates"),
            ("cut", "cut"),
            ("conflict", "conflict"),
            ("units", "units"),
        ]:
            tot[k] += int(bool(stats.get(key)))
    tot["wall_s"] = time.perf_counter() - t
    print(json.dumps(tot))


if __name__ == "__main__":
    main()
