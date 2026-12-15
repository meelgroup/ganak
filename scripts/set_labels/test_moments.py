import itertools
import json
import random
import time
from collections import Counter

from moments import full, solve


def brute(G, q, b):
    # Direct DP across independently selected columns. State tracks covered rows.
    n = len(G)
    N = (1 << n) - 1
    legal = [
        mask
        for mask in range(1 << n)
        if all(
            (mask >> u) & 1 == 0 or all((mask >> v) & 1 == 0 for v in G[u])
            for u in range(n)
        )
    ]
    a = {0: 1}
    for t in range(1, q + 1):
        need = sum(1 << i for i in range(n) if b[i] <= t)
        d = Counter()
        for mask, w in a.items():
            for new in legal:
                z = mask | new
                if z & need == need:
                    d[z] += w
        a = d
    return a.get(N, 0)


def trial(seed=773517):
    rng = random.Random(seed)
    started = time.monotonic()
    nrun = 0
    for _ in range(800):
        n = rng.randrange(1, 9)
        q = rng.randrange(1, 8)
        G = [set() for i in range(n)]
        prob = rng.random()
        for i, j in itertools.combinations(range(n), 2):
            if rng.random() < prob:
                G[i].add(j)
                G[j].add(i)
        b = [rng.randrange(1, q + 1) for i in G]
        expected = brute(G, q, b)
        assert full(G, q, b, Counter()) == expected
        for order in ["frontier", "degree", "linear"]:
            answer = solve(G, q, b, Counter(), order=order)
            assert expected == answer, (G, q, b, answer, expected)
        nrun += 1
    print(
        json.dumps(
            dict(
                seed=seed,
                trials=nrun,
                methods_per_trial=4,
                wall=time.monotonic() - started,
            )
        )
    )


if __name__ == "__main__":
    trial()
