#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Verify the sorted original's path encoding and emit its graph.

Usage: python3 check_path_order.py < ordered.cnf | ./check_path
"""
import itertools
import math
import sys


def require(ok):
    if not ok:
        raise ValueError("invalid or unsupported ordered path encoding")


def main():
    clauses = set()
    rows = 0
    n = None
    for line in sys.stdin:
        if line.startswith("p cnf "):
            require(n is None)
            n, m = map(int, line.split()[2:])
            continue
        if not line.strip() or line.strip() == "c t mc":
            continue
        row = tuple(map(int, line.split()))
        require(row[-1] == 0 and all(0 < abs(x) <= n for x in row[:-1]))
        clauses.add(tuple(sorted(row[:-1])))
        rows += 1
    require(rows == m)
    # A fully pinned start and finish give 2q-3 comparison units.
    # Find the partition by testing candidate suffix lengths explicitly.
    for q in range(4, 64):
        e = n - math.comb(q, 2)
        if not 0 < e <= math.comb(q, 2) or 2 * e * (q - 2) > len(clauses):
            continue
        high = {r[0] for r in clauses if len(r) == 1 and abs(r[0]) > e}
        if len(high) != 2*q - 3:
            continue
        intervals = list(itertools.combinations(range(q), 2))
        lookup = {edge: e+i+1 for i,edge in enumerate(intervals)}

        def earlier(i,j):
            return lookup[i,j] if i < j else -lookup[j,i]

        start = [i for i in range(q) if all(earlier(i,j) in high for j in range(q) if j != i)]
        finish = [i for i in range(q) if all(earlier(j,i) in high for j in range(q) if j != i)]
        if len(start) == len(finish) == 1 and start != finish:
            break
    else:
        raise ValueError("no endpoints")
    source, target = start[0], finish[0]
    edges = {}
    for r in clauses:
        if len(r) == 3:
            x,y,z = sorted(map(abs,r))
            if x <= e < y:
                edge = tuple(sorted(set(intervals[y-e-1]) ^ set(intervals[z-e-1])))
                require(len(edge) == 2 and edges.setdefault(x,edge) == edge)
    require(len(edges) == len(set(edges.values())) == e)
    expected = set()

    def add(*row):
        expected.add(tuple(sorted(row)))

    stars = [[] for _ in range(q)]
    for x,(a,b) in edges.items():
        stars[a].append(x)
        stars[b].append(x)
        for k in range(q):
            if k not in (a,b):
                u,v = earlier(a,k), earlier(b,k)
                add(-x,-u,v)
                add(-x,u,-v)
    for i,scope in enumerate(stars):
        endpoint = i in (source,target)
        degree = 1 if endpoint else 2
        require(len(scope) >= degree)
        for subset in itertools.combinations(scope,degree+1):
            add(*(-x for x in subset))
        for subset in itertools.combinations(scope,len(scope)-degree+1):
            add(*subset)
        if i != source:
            add(earlier(source,i))
        if i != target:
            add(earlier(i,target))
    require(expected == clauses)
    print(q,e,source,target)
    for a,b in sorted(edges.values()):
        print(a,b)


if __name__ == "__main__":
    main()
