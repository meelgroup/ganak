#!/usr/bin/env python3
# Fuzz the finite-domain counter (--finitework) against normal counting.
# Usage: scripts/fuzz_finite.py [--num N] [--ganak build/ganak] [-j 16]
#
# Generators build CNFs with exactly-one groups, binary words, implication
# chains, symmetric cliques (label orbits) and graph colorings, add random
# cross clauses, free variables and units, then rename and complement all
# variables. Each input is counted once with the finite-domain counter, with
# a random budget so that some runs stop mid-search, and once without it.
if __package__:
    from .fuzz_direct import fuzz, scramble
else:
    from fuzz_direct import fuzz, scramble


def at_most_one(vs):
    return [[-vs[i], -vs[j]] for i in range(len(vs)) for j in range(i + 1, len(vs))]


def gen_csp(rng):
    """Small-domain CSP: groups, words and chains with random cross clauses."""
    nv, cls, groups, words = 0, [], [], []
    for _ in range(rng.randint(2, 9)):
        k = rng.randint(2, 7)
        vs = list(range(nv + 1, nv + k + 1))
        nv += k
        groups.append(vs)
        if rng.random() < 0.85:
            cls.append(list(vs))
        if rng.random() < 0.9:
            cls += at_most_one(vs)
    for _ in range(rng.randint(0, 3)):  # unconstrained binary words
        w = rng.randint(2, 4)
        words.append(list(range(nv + 1, nv + w + 1)))
        nv += w
    for _ in range(rng.randint(0, 2)):  # implication chains
        length = rng.randint(4, 8)
        vs = list(range(nv + 1, nv + length + 1))
        nv += length
        cls += [[-vs[i], vs[i + 1]] for i in range(length - 1)]
    allv = list(range(1, nv + 1))
    for _ in range(rng.randint(0, 3 * len(groups))):
        w = rng.choice([2, 2, 2, 3, 3, rng.randint(4, 7)])
        vs = rng.sample(allv, min(w, nv))
        if words and rng.random() < 0.4:
            vs = list(dict.fromkeys(rng.choice(words) + vs))
        cls.append([v if rng.random() < 0.5 else -v for v in vs])
    return nv, cls


def gen_orbit(rng):
    """A clique of interchangeable groups plus groups attached uniformly to it."""
    k, extra = rng.randint(3, 6), rng.randint(1, 3)
    m = rng.randint(2, min(k + 1, 5))
    groups = [list(range(i * k + 1, i * k + k + 1)) for i in range(m + extra)]
    cls = []
    for g in groups:
        cls += [list(g)] + at_most_one(g)
    perms = [rng.sample(range(k), k) for _ in groups]  # per-group label scramble
    lab = lambda g, c: groups[g][perms[g][c]]
    for a in range(m):
        for b in range(a + 1, m):
            cls += [[-lab(a, c), -lab(b, c)] for c in range(k)]
            if rng.random() < 0.15:  # sometimes break the symmetry
                c1, c2 = rng.sample(range(k), 2)
                cls.append([-lab(a, c1), -lab(b, c2)])
    for e in range(m, m + extra):
        rel = [(rng.randrange(k), rng.randrange(k)) for _ in range(rng.randint(1, 2 * k))]
        for a in range(m):
            cls += [[-lab(a, c), -groups[e][d]] for c, d in rel]
    if rng.random() < 0.3:
        cls.append([-lab(0, rng.randrange(k)), -lab(1, rng.randrange(k)), -groups[m][0]])
    return len(groups) * k, cls


def gen_coloring(rng):
    """One-hot k-coloring of a random graph, sometimes with list restrictions."""
    m, k = rng.randint(2, 30), rng.randint(3, 8)
    p = rng.uniform(0.03, 0.5)
    var = lambda v, c: v * k + c + 1
    cls = []
    for v in range(m):
        cls += [[var(v, c) for c in range(k)]] + at_most_one([var(v, c) for c in range(k)])
        if rng.random() < 0.1:  # list coloring: forbid one color here
            cls.append([-var(v, rng.randrange(k))])
    for v in range(m):
        for u in range(v):
            if rng.random() < p:
                cls += [[-var(u, c), -var(v, c)] for c in range(k)]
    return m * k, cls


GENERATORS = [gen_csp, gen_csp, gen_orbit, gen_coloring]


def generate(rng):
    nv, rows = scramble(rng, *rng.choice(GENERATORS)(rng), shuffle_literals=False)
    budget = rng.choice([300, 30000, 1500000, 100000000, 100000000])
    return nv, rows, ["--finitework", str(budget)], False


if __name__ == "__main__":
    fuzz("finite", generate)
