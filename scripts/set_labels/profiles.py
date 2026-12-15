"""Clique-free counting by inclusion-exclusion and residual neighborhood aggregation.
Single unweighted graph, all slot eligibilities form a chain (including ties)."""

import functools

from anchored import need


def transfer(g, q, b, stats, limit=30000):
    # Rows are eligible for columns 1 .. b[v]. Sweep columns backwards.
    # H is the complement of the conflict graph. Each column selects a clique of H.
    n = len(g)
    allmask = (1 << n) - 1
    H = [allmask ^ ((1 << v) | sum(1 << j for j in g[v])) for v in range(n)]

    @functools.lru_cache(maxsize=500000)
    def cliques(m):
        if not m:
            return 1
        stats["clique_nodes"] += 1
        need(stats["clique_nodes"] <= 2000000, "clique cache limit")
        x = m & -m
        rem = m ^ x
        return cliques(rem) + cliques(rem & H[x.bit_length() - 1])

    stats["all_cliques"] = cliques(allmask)
    D = {((allmask, 1),): 1}
    r = allmask

    def accum(d, key, w):
        d[key] = d.get(key, 0) + w
        if d[key] == 0:
            del d[key]

    # Profile = count of cliques in past retained rows, grouped by the
    # intersection of their compatibility neighborhoods with the future rows.
    for t in range(q, 0, -1):
        for v in sorted(
            (i for i in range(n) if b[i] == t), key=lambda i: (len(H) - len(g[i]), i)
        ):
            bit = 1 << v
            r ^= bit
            out = {}
            for prof, w in D.items():
                omit = {}
                add = {}
                for mask, mult in prof:
                    m = mask & r
                    accum(omit, m, mult)
                    if mask & bit:
                        accum(add, m & H[v], mult)
                # Omitted means an inclusion-exclusion violation, hence sign -1.
                accum(out, tuple(sorted(omit.items())), -w)
                for m, z in add.items():
                    accum(omit, m, z)
                accum(out, tuple(sorted(omit.items())), w)
            D = out
            stats["steps"] += 1
            stats["peak"] = max(stats["peak"], len(D))
            stats["entries"] += len(D)
            need(len(D) <= limit, "profile limit")
            need(stats["entries"] < 2000000, "aggregate level limit")
        for prof in D:
            D[prof] *= sum(mult * cliques(m) for m, mult in prof)
    return sum(D.values())
