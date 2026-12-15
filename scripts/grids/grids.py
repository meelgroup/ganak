"""Portable recognizer and exact counter for direct Latin and box-grid model counts.

Takes ordinary CNF. Positive groups and pairwise exclusions may be mixed.
No use is made of file names, reference counts or variable ordering.
"""

import argparse
import hashlib
import itertools as it
import json
import math
import pathlib
import resource
import subprocess
import sys
import time
from collections import defaultdict

from dimacs import Unsupported, cnf


def require(cond, why):
    if not cond:
        raise Unsupported(why)


def partition(universe, lines):
    pools = defaultdict(list)
    for line in lines:
        for i in line:
            pools[i].append(line)

    def branch(left, chosen):
        if not left:
            yield chosen
            return
        for line in pools[min(left)]:
            if line <= left:
                yield from branch(left - line, chosen + [line])

    return branch(set(universe), [])


def connected(n, edges):
    # Return components on the 0-based domain.
    parent = list(range(n))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in edges:
        parent[root(i)] = root(j)
    comp = defaultdict(list)
    for i in range(n):
        comp[root(i)].append(i)
    return list(comp.values())


def groups(cells, band, stack):
    n = len(cells)
    rows = [[(r, c) for c in range(n)] for r in range(n)]
    cols = [[(r, c) for r in range(n)] for c in range(n)]
    blocks = [
        list(it.product(a, b)) for a in band for b in stack if len(a) > 1 and len(b) > 1
    ]
    return rows, cols, blocks


def grid_layouts(n, edges):
    neigh = [set() for i in range(n * n)]
    for i, j in edges:
        neigh[i].add(j)
        neigh[j].add(i)
    for neighbors in neigh:
        require(2 * n - 2 <= len(neighbors) <= 3 * (n - 1), "degree")

    def cliques(prefix, pool, more):
        if more == 0:
            yield frozenset(prefix)
            return
        if len(pool) < more:
            return
        while len(pool) >= more:
            i = pool.pop()
            yield from cliques(prefix + [i], pool & neigh[i], more - 1)

    lines = list(it.islice(cliques([], set(range(n * n)), n), 2001))
    require(len(lines) <= 2000, "clique search too large")
    attempts = 0
    for rows in partition(range(n * n), lines):
        transverse = [l for l in lines if all(len(l & r) == 1 for r in rows)]
        for cols in partition(range(n * n), transverse):
            attempts += 1
            require(attempts < 50000, "grid search too large")
            ij = {
                next(iter(row & col)): (r, c)
                for r, row in enumerate(rows)
                for c, col in enumerate(cols)
            }
            diag = set()
            for u, v in edges:
                r, c = ij[u]
                x, y = ij[v]
                if r != x and c != y:
                    diag.add((tuple(sorted((r, x))), tuple(sorted((c, y)))))
            a = connected(n, [x for x, y in diag])
            b = connected(n, [y for x, y in diag])
            if max(map(len, a)) * max(map(len, b)) > n:
                continue
            ga = {x: i for i, g in enumerate(a) for x in g}
            gb = {x: i for i, g in enumerate(b) for x in g}
            expected = set()
            for u, v in it.combinations(range(n * n), 2):
                r, c = ij[u]
                x, y = ij[v]
                if r == x or c == y or (ga[r] == ga[x] and gb[c] == gb[y]):
                    expected.add((u, v))
            if expected == edges:
                yield ij, a, b


def templates(v, a, b):
    # Each entry gives all at-least-one clauses and all at-most-one
    # clauses for that group. A short box has no coverage obligation.
    n = len(v)

    def one(content):
        return frozenset(content), {
            frozenset((-x, -y)) for x, y in it.combinations(content, 2)
        }

    pc = set()
    nc = set()
    for r, c in it.product(range(n), repeat=2):
        p, m = one(v[r][c])
        pc.add(p)
        nc |= m
    constraints = []
    for group in it.chain(*groups(v, a, b)):
        p = set()
        m = set()
        for k in range(n):
            pos, neg = one([v[r][c][k] for r, c in group])
            if len(group) == n:
                p.add(pos)
            m |= neg
        constraints.append((p, m))
    return pc, nc, constraints


def verify(raw, v, a, b):
    pc, nc, lines = templates(v, a, b)
    complete = pc | nc
    for pos, neg in lines:
        complete.update(pos, neg)
    require(raw <= complete, "foreign clauses")
    n = len(v)
    row = lines[:n]
    col = lines[n : 2 * n]
    coverage = any(all(p <= raw for p, m in groups) for groups in [row, col])
    exclusion = any(all(m <= raw for p, m in groups) for groups in [row, col])
    # Either coverage on the n x n cells or coverage in every symbol of a
    # whole line partition forces at least n^2 true literals. The analogous
    # exclusion bounds force at most n^2. Equality saturates the partition.
    require((pc <= raw or coverage) and (nc <= raw or exclusion), "no exact cell basis")
    require(pc <= raw or nc <= raw, "cells not certified")
    for pos, neg in lines:
        require(neg <= raw or (pos and pos <= raw), "missing line constraint")
    return dict(
        pos_cells=pc <= raw,
        neg_cells=nc <= raw,
        covered_lines=sum(bool(p and p <= raw) for p, m in lines),
        excluded_lines=sum(m <= raw for p, m in lines),
        distinct_lines=len(lines),
    )


def cell_candidates(n, positives, negatives):
    nv = n**3
    if len(negatives) == n * n * n * (n - 1) // 2:
        components = connected(nv, [(-a - 1, -b - 1) for a, b in negatives])
        if len(components) == n * n and all(len(c) == n for c in components):
            yield [frozenset(1 + x for x in c) for c in components]
    isolated = [
        x for x in positives if all(x == y or len(x & y) < 2 for y in positives)
    ]
    if len(isolated) == n * n and len(set().union(*isolated)) == nv:
        yield isolated
    # The variable co-occurrence graph of either supported encoding is
    # K_n Cartesian-product the cell-conflict graph. From a candidate
    # cell through vertex 1, propagate opposite endpoints of four-cycles.
    # This recovers cells even when all row/col cover clauses are present
    # or some blocks are too small to imply coverage.
    near = [set() for _ in range(nv + 1)]
    for x, y in it.chain(
        ((-x, -y) for x, y in negatives),
        it.chain.from_iterable(it.combinations(line, 2) for line in positives),
    ):
        near[x].add(y)
        near[y].add(x)

    def seeds(prefix, left, more):
        if not more:
            yield frozenset(prefix)
            return
        while len(left) >= more:
            x = left.pop()
            yield from seeds(prefix + [x], left & near[x], more - 1)

    for start in it.islice(seeds([1], near[1].copy(), n - 1), 100):
        queue = [start]
        seen = set(start)
        ok = True
        for line in queue:
            pivot = min(line)
            for y in near[pivot] - line:
                if y in seen:
                    continue
                other = {y}
                for x in line - {pivot}:
                    opp = (near[x] & near[y]) - line
                    if len(opp) != 1:
                        ok = False
                        break
                    other.update(opp)
                if not ok or len(other) != n or (other & seen):
                    ok = False
                    break
                seen.update(other)
                queue.append(frozenset(other))
            if not ok:
                break
        if ok and len(seen) == nv:
            yield queue


def decode(cells, positives, negatives, n):
    cells = sorted(tuple(sorted(g)) for g in cells)
    lookup = {x: i for i, row in enumerate(cells) for x in row}
    maps = [{} for _ in cells]
    edges = set()

    def link(x, y):
        i, j = lookup[x], lookup[y]
        if i == j:
            return
        maps[i].setdefault(j, {})[x] = y
        maps[j].setdefault(i, {})[y] = x
        edges.add(tuple(sorted((i, j))))

    for x, y in negatives:
        link(-x, -y)
    for line in positives:
        for x, y in it.combinations(line, 2):
            link(x, y)
    sym = [None] * len(cells)
    sym[0] = cells[0]
    queue = [0]
    for i in queue:
        for j, match in maps[i].items():
            require(
                set(match) == set(cells[i]) and set(match.values()) == set(cells[j]),
                "not a matching",
            )
            row = tuple(match[x] for x in sym[i])
            if sym[j] is None:
                sym[j] = row
                queue.append(j)
            require(row == sym[j], "inconsistent symbol map")
    require(len(queue) == len(cells), "disconnected")
    for ij, a, b in grid_layouts(n, edges):
        v = [[None] * n for _ in range(n)]
        for i, (r, c) in ij.items():
            v[r][c] = list(sym[i])
        try:
            proof = verify(positives | negatives, v, a, b)
        except Unsupported:
            continue
        return v, a, b, proof
    raise Unsupported("unrecognized grid")


def clue_ratio(v, a, b, units):
    n = len(v)
    index = {
        x: (r, c, k)
        for r, c in it.product(range(n), repeat=2)
        for k, x in enumerate(v[r][c])
    }
    allowed = {}
    for x in units:
        r, c, k = index[abs(x)]
        mask = allowed.setdefault((r, c), (1 << n) - 1)
        allowed[r, c] = mask & ((1 << k) if x > 0 else ~(1 << k))
    if not allowed:
        return 1, 1, []
    # Symbol symmetry is transitive on assignments of distinct labels,
    # even with mixed positive and negative restrictions. Arbitrary clues
    # spanning several nonadjacent cells must use another solver.
    cliques = list(it.chain(*groups(v, a, b)))
    if not any(set(allowed) <= set(g) for g in cliques):
        # If all clues are in one band, recover the full orientation of
        # that band instead. A transpose transfers stack clues similarly.
        for rows, cols, trans in [(a, b, False), (b, a, True)]:
            if len(rows) not in [2, 3] or max(map(len, rows)) > 4:
                continue
            for active in rows:
                if not all((c if trans else r) in active for r, c in allowed):
                    continue
                rg = [active] + sorted(
                    [g for g in rows if g != active], key=len, reverse=True
                )
                cg = sorted(cols, key=len, reverse=True)
                indices = list(it.chain.from_iterable(cg))
                entries = []
                for (u, w), mask in allowed.items():
                    r, c = (w, u) if trans else (u, w)
                    entries.append(f"{active.index(r)}.{indices.index(c)}.{mask}")
                return (
                    1,
                    1,
                    [
                        "oriented",
                        "".join(str(len(g)) for g in rg),
                        "".join(str(len(g)) for g in cg),
                        *entries,
                    ],
                )
        ah = {len(g) for g in a}
        bw = {len(g) for g in b}
        if len(ah) == len(bw) == 1:
            h = next(iter(ah))
            w = next(iter(bw))
            if 2 <= h <= 4 and 2 <= w <= 4 and h * w == n:
                rs = list(it.chain.from_iterable(a))
                cs = list(it.chain.from_iterable(b))
                entries = [
                    f"{rs.index(r)}.{cs.index(c)}.{mask}"
                    for (r, c), mask in allowed.items()
                ]
                return 1, 1, ["stripes", str(h), str(w), *entries]
        raise Unsupported("clues span too many bands")
    dp = {0: 1}
    for mask in allowed.values():
        nxt = defaultdict(int)
        for used, count in dp.items():
            left = mask & ~used
            while left:
                bit = left & -left
                left -= bit
                nxt[used | bit] += count
        dp = nxt
    return sum(dp.values()), math.perm(n, len(allowed)), []


def recognize(path):
    nv, raw = cnf(path)
    n = round(nv ** (1 / 3))
    require(2 <= n <= 9 and nv == n**3, "shape")
    signs = {}
    if n >= 3:
        for line in raw:
            if len(line) == n:
                for x in line:
                    require(
                        signs.setdefault(abs(x), 1 if x > 0 else -1)
                        == (1 if x > 0 else -1),
                        "orientation",
                    )
        require(len(signs) == nv, "uncovered variables")
    else:
        signs = {i: 1 for i in range(1, nv + 1)}
    clauses = {frozenset(x * signs[abs(x)] for x in s) for s in raw}
    pos = {q for q in clauses if len(q) == n and min(q) > 0}
    neg = {q for q in clauses if len(q) == 2 and max(q) < 0}
    units = {next(iter(q)) for q in clauses if len(q) == 1}
    require(len(pos) + len(neg) + len(units) == len(clauses), "other clauses")
    for cells in cell_candidates(n, pos, neg):
        try:
            v, a, b, proof = decode(cells, pos, neg, n)
            mult, den, orient = clue_ratio(v, a, b, units)
        except Unsupported:
            continue
        signed = [[[x * signs[x] for x in cell] for cell in row] for row in v]
        return dict(
            order=n,
            bands=a,
            stacks=b,
            variables_signed=signed,
            raw_clauses=len(raw),
            unique_clauses=len(clauses),
            unit_clues=len(units),
            clue_numerator=mult,
            clue_denominator=den,
            oriented_command=orient,
            verified_basis=proof,
        )
    raise Unsupported("grid or clue coverage")


def command(m):
    if m.get("oriented_command"):
        return m["oriented_command"]
    a = sorted(map(len, m["bands"]), reverse=True)
    b = sorted(map(len, m["stacks"]), reverse=True)
    if a[0] <= 2 and b[0] <= 2:
        return ["latin_core", str(m["order"]), str(a.count(2)), str(b.count(2))]
    for rows, cols in sorted([(a, b), (b, a)], key=lambda p: (len(p[0]), max(p[0]))):
        if 2 <= len(rows) <= 3 and max(rows) <= 4:
            return ["bands", "".join(map(str, rows)), "".join(map(str, cols))]
    raise Unsupported("unavailable band transfer")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cnf", type=pathlib.Path)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--receipt", type=pathlib.Path)
    parser.add_argument("--limit", type=float, default=3540)
    args = parser.parse_args()
    start = time.monotonic()
    try:
        m = recognize(args.cnf)
        cmd = command(m)
    except (ValueError, Unsupported) as x:
        print("unsupported", x, file=sys.stderr)
        return 2
    result = dict(
        input=args.cnf.name,
        sha256=hashlib.sha256(args.cnf.read_bytes()).hexdigest(),
        certificate=m,
        recognition_seconds=time.monotonic() - start,
        command=cmd,
    )
    print("engine", *cmd, "recognition", result["recognition_seconds"], flush=True)
    if not args.check_only:
        exe = pathlib.Path(__file__).resolve().with_name(cmd[0])
        try:
            p = subprocess.run(
                [exe, *cmd[1:]],
                stdout=subprocess.PIPE,
                text=True,
                check=True,
                timeout=max(0.001, args.limit - (time.monotonic() - start)),
            )
        except subprocess.TimeoutExpired:
            print("backend timeout", file=sys.stderr)
            return 124
        result["binary_sha256"] = hashlib.sha256(exe.read_bytes()).hexdigest()
        result["kernel"] = dict(row.split() for row in p.stdout.splitlines())
        count, rem = divmod(
            int(result["kernel"]["count"]) * m["clue_numerator"], m["clue_denominator"]
        )
        require(rem == 0, "non-integral clue weighting")
        result["count"] = str(count)
        result["count_sha256"] = hashlib.sha256(str(count).encode()).hexdigest()
        print("s mc", count)
    result["seconds_including_recognition"] = time.monotonic() - start
    result["wrapper_peak_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print("seconds_including_recognition", result["seconds_including_recognition"])
    if args.receipt:
        args.receipt.write_text(json.dumps(result, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
