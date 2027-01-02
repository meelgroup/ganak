#!/usr/bin/env python3
"""Independent check for the original unweighted matrix-process DIMACS.

Read a plain CNF on stdin. Regenerate the complete clause set from each
canonical numbering convention and require equality. Then count histories
backwards, classifying the images of active rows and enumerating the
remaining graph by its nonempty sources. No solver code or trace is used.
"""
from functools import lru_cache
from itertools import combinations, product
from math import comb
import sys


def require(test):
    if not test:
        raise ValueError("input outside the checked encoding")


def parse():
    rows = []
    variables = expected = None
    for line in sys.stdin:
        x = line.split()
        if not x:
            continue
        if x[0] == "p":
            require(variables is None and x[1] == "cnf")
            variables, expected = map(int, x[2:])
        elif x[0] == "c":
            require(x[1:2] != ["p"] and (x[1:2] != ["t"] or x[2:] == ["mc"]))
        else:
            require(x[-1] == "0")
            rows.append(frozenset(map(int, x[:-1])))
    require(len(rows) == expected)
    initial, = [c for c in rows if len(c) >= 3 and min(c) > 0]
    n = len(initial)
    # Every transition adds n^2 choices, n buttons, n^2 guard
    # copies, 2n+1 new state bits, and 3n^2 + 2n conjunctions.
    steps, remainder = divmod(variables - (n * n + 2 * n + 1), 5 * n * n + 5 * n + 1)
    require(not remainder and 3 <= n <= 24 and steps >= 1)
    rows = set(rows)
    for terminal in (False, True):
        if generate(n, steps, terminal) == rows:
            return n, steps, terminal
    raise ValueError("regenerated clause set differs")


def generate(n, length, terminal, observe=None):
    rows = set()
    offset = 0

    def add(*clause):
        rows.add(frozenset(clause))

    def alloc(size):
        nonlocal offset
        offset += size
        return offset - size + 1

    def controls():
        buttons = alloc(n * length)
        arcs = alloc(n * n * length)
        return buttons, arcs

    if terminal:
        buttons, arcs = controls()
    # marks, memory, occupancy, and summary at time zero
    bases = [alloc(n * (n + 2)), alloc(n * n), alloc(n * (2 * n + 1)), alloc(n + 1)]
    # same roles at times 1..length, grouped by index then time
    strides = [n + 2, 1, 2 * n + 1, n + 1]
    widths = [n, n * n, n, 1]
    spans = [(length - 1) * d + 1 for d in strides]
    rest = [alloc(s * m) for s, m in zip(spans, widths)]
    if not terminal:
        buttons, arcs = controls()

    def at(role, i, t):
        if not t:
            return bases[role] + i * strides[role]
        return rest[role] + i * spans[role] + (t - 1) * strides[role]

    if observe:
        observe(at, buttons, arcs)

    def channel(x, body):
        for y in body:
            add(-x, y)
        add(x, *(-y for y in body))

    nodes = range(n)
    start = [at(2, i, 0) for i in nodes]
    add(*start)
    for a, b in combinations(start, 2):
        add(-a, -b)
    for i, j in product(nodes, repeat=2):
        if i != j:
            add(at(1, i * n + j, 0))
    if terminal:
        for i in nodes:
            add(at(0, i, length))
    for t in range(length):
        def edge(i, j):
            return arcs + (n * i + j) * length + t

        for i, j, k in product(nodes, repeat=3):
            if not i == j == k:
                add(-edge(i, j), -edge(j, k))
        old = [at(2, i, t) for i in nodes]
        new = [at(2, i, t + 1) for i in nodes]
        mark = [at(0, i, t) for i in nodes]
        later = [at(0, i, t + 1) for i in nodes]
        g, g2 = at(3, 0, t), at(3, 0, t + 1)
        add(-g, g2)
        add(g, -g2, *(g + 1 + i for i in nodes))
        for i in nodes:
            button = buttons + i * length + t
            channel(g + 1 + i, [old[i], button])
            channel(mark[i] + 1, [old[i], button])
            add(-old[i], -button, later[i])
            add(-old[i], -button, g2)
            add(-mark[i], later[i])
            add(mark[i], -later[i], *(mark[i] + 1 + j for j in range(n + 1)))
            add(-old[i], new[i], *(old[i] + 1 + j for j in nodes))
            add(old[i], -new[i], *(old[i] + n + 1 + j for j in nodes))
            for j in nodes:
                prev = at(1, n * i + j, t)
                nxt = at(1, n * i + j, t + 1)
                add(-prev, nxt)
                add(prev, -nxt)
                body = [old[i], edge(i, j), prev]
                channel(old[i] + 1 + j, body)
                channel(old[j] + n + 1 + i, body)
                channel(mark[j] + 2 + i, body)
                for effect in (-new[i], new[j], later[j]):
                    add(*(-x for x in body), effect)
    return rows


def count(n, length, terminal):
    cache = lru_cache(maxsize=None)

    @cache
    def images(a, d):
        # Ordered nonempty rows whose union is exactly the d columns.
        return ((1 << d) - 1) ** a - sum(comb(d, j) * images(a, j) for j in range(d))

    @cache
    def rest(u, targets):
        # For u inactive vertices choose the isolated loops and then
        # the nonempty nonloop sources. All remaining vertices are sinks.
        return sum(comb(u, loops) * comb(u - loops, src)
                   * ((1 << (targets + u - loops - src)) - 1) ** src
                   for loops in range(u + 1) for src in range(u - loops + 1))

    @cache
    def graph(active, p, q, anchor, new):
        # p and q active vertices stay occupied and are eligible to
        # receive arcs. The optional anchor cannot receive an arc.
        sources = active - p - q - bool(anchor)
        inactive = n - active - new
        total = 0
        for i in range(p + 1):
            for j in range(q + 1):
                hit = images(sources, new + i + j)
                if not hit:
                    continue
                # Of the retained vertices only unhit vertices with a
                # disabled self-transition may carry a silent loop.
                free = p - i + (anchor == 1)
                sinks = p + q + bool(anchor) + new
                total += (comb(p, i) * comb(q, j) * hit
                          * sum(comb(free, l) * rest(inactive, sinks - l)
                                for l in range(free + 1)))
        return total

    def restricted(r, h):
        # r vertices must receive no mark. h of the others have
        # disabled self-transitions. Evaluate future histories from
        # each possible initial class, using exact Python integers.
        k = n - r - h

        @cache
        def future(t, x, y, anchor):
            if not t:
                return 1
            total = 0
            active = x + y + bool(anchor)
            for p in range(x + 1):
                for q in range(y + 1):
                    for a in ((0, anchor) if anchor else (0,)):
                        for i in range(h - x + 1):
                            for j in range(k - y + 1):
                                ways = graph(active, p, q, a, i + j)
                                if ways:
                                    total += (comb(x, p) * comb(y, q) * comb(h - x, i)
                                              * comb(k - y, j) * ways * future(t - 1, p + i, q + j, a))
            return total << (n - bool(anchor))

        value = 0
        if h:
            value += h * future(length, 1, 0, 0)
        if k:
            value += k * future(length, 0, 1, 0)
        value <<= r
        if r:
            value += r * (future(length, 0, 0, 1) + future(length, 0, 0, 2)) << (r - 1)
        future.cache_clear()
        return value

    result = 0
    for r in range(n + 1 if terminal else 1):
        value = sum(comb(n - r, h) * restricted(r, h) for h in range(n - r + 1))
        result += (-1) ** r * comb(n, r) * value * (1 << (n - r + 1))
    return result


if __name__ == "__main__":
    print(count(*parse()))
