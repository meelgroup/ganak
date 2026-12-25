#!/usr/bin/env python3
# Fuzz the label, control and elimination counters (--labelwork, --controlwork, --elimwork) against normal counting.
# Usage: scripts/fuzz_structure.py [--num N] [--family F] [--ganak build/ganak] [-j 16]
import argparse
from concurrent.futures import ThreadPoolExecutor
from math import factorial
from pathlib import Path
import random
import re

if __package__:
    from .fuzz_direct import ordinary_search, solve
else:
    from fuzz_direct import ordinary_search, solve

LATIN = [1, 1, 2, 12, 576, 161280, 812851200, 61479419904000, 108776032459082956800,
         5524751496156892842531225600]
SUDOKU = {(2, 2): 288, (2, 3): 28200960, (3, 3): 6670903752021072936960}


def scramble(rng, n, rows):
    perm = list(range(1, n + 1))
    rng.shuffle(perm)
    sign = [0] + [rng.choice((-1, 1)) for _ in range(n)]
    rows = [[(1 if l > 0 else -1) * sign[abs(l)] * perm[abs(l) - 1] for l in r] for r in rows]
    for r in rows:
        rng.shuffle(r)
    rng.shuffle(rows)
    return rows


def mutate(rng, n, rows):
    k = rng.randrange(5)
    if k == 0:
        del rows[rng.randrange(len(rows))]
    elif k == 1:
        r = rows[rng.randrange(len(rows))]
        r[rng.randrange(len(r))] *= -1
    elif k == 2:
        rows.append([rng.choice((-1, 1)) * rng.randint(1, n)])
    elif k == 3:
        rows.append(list(rows[rng.randrange(len(rows))]))
    else:
        rows.append([-rng.randint(1, n), -rng.randint(1, n)])


def coloring(q, nodes, edges, eligible, tight):
    """One positive list per node, same-label exclusions per edge, optional at-most-one."""
    cell = lambda i, j: 1 + i * q + j
    rows = []
    for i in range(nodes):
        rows.append([cell(i, j) for j in range(q) if eligible[i][j]])
        if tight[i]:
            rows += [[-cell(i, j), -cell(i, k)] for j in range(q) for k in range(j)]
    for i, k in edges:
        rows += [[-cell(i, j), -cell(k, j)] for j in range(q)]
    return nodes * q, rows


def alias(rng, n, rows):
    """Replace some occurrences of x by -y with fresh y = -x, certified by two binary clauses."""
    for _ in range(rng.randint(1, 3)):
        x, y = rng.randint(1, n), n + 1
        n += 1
        for r in rows:
            for i, l in enumerate(r):
                if abs(l) == x and rng.random() < 0.5:
                    r[i] = -y if l > 0 else y
        rows += [[x, y], [-x, -y]]
    return n, rows


def grid(rng):
    nodes, q = rng.randint(2, 10), rng.randint(2, 5)
    full = q >= 3 and rng.random() < 0.4
    eligible = [[full or rng.random() < 0.6 for _ in range(q)] for _ in range(nodes)]
    for e in eligible:
        if not any(e):
            e[rng.randrange(q)] = True
    tight = [rng.random() < 0.5 for _ in range(nodes)]
    p = rng.uniform(0.1, 0.7)
    edges = [(i, k) for i in range(nodes) for k in range(i) if rng.random() < p]
    n, rows = coloring(q, nodes, edges, eligible, tight)
    aliased = rng.random() < 0.25
    if aliased:
        n, rows = alias(rng, n, rows)
    return n, rows, "labels", full and not aliased, None


def two_bit(rng):
    nodes = rng.randint(3, 24)
    rows = []
    edges = [(i, i - 1) for i in range(1, nodes)]
    edges += [(i, k) for i in range(nodes) for k in range(i - 1) if rng.random() < 3 / nodes]
    for i, k in edges:
        for a in (-1, 1):
            for b in (-1, 1):
                rows.append([a * (i + 1), b * (i + 1 + nodes), a * (k + 1), b * (k + 1 + nodes)])
    return 2 * nodes, rows, "labels", True, None


def order(rng):
    q = rng.randint(3, 7)
    v = lambda i, j: 1 + i * q + j
    rows = []
    for i in range(q):
        rows.append([v(i, j) for j in range(q)])
        rows.append([v(j, i) for j in range(q)])
        for x in range(q):
            for y in range(x):
                rows += [[-v(i, x), -v(i, y)], [-v(x, i), -v(y, i)]]
    # Without a comparison no label order exists, and the decoder may decline.
    compared = False
    for i in range(q):
        for j in range(i):
            if rng.random() < 0.3:
                compared = True
                a, b = (i, j) if rng.random() < 0.5 else (j, i)
                rows += [[-v(a, x), -v(b, y)] for x in range(q) for y in range(x)]
    return q * q, rows, "labels", compared, None


def orbit(rng):
    """q*q cells, q labels: row and column cliques plus extra conflicts that depend only on
    the pair of rows and the pair of columns, so every label permutation is a symmetry."""
    q = rng.choice([3, 4, 5, 6, 6, 7, 7, 8, 8, 9, 9])
    known = None
    extra = {}
    kind = rng.randrange(4)
    if kind == 0:
        known = LATIN[q]
    elif kind == 1 and any(q == a * b for a, b in SUDOKU):
        a, b = next((a, b) for a, b in SUDOKU if a * b == q)
        if rng.random() < 0.5:
            a, b = b, a
        for r in range(q):
            for s in range(r):
                if r // a == s // a:
                    extra[r, s] = {(x, y) for x in range(q) for y in range(q) if x != y and x // b == y // b}
        known = SUDOKU[min(a, b), max(a, b)]
    else:
        density = rng.uniform(0.05, 0.5) if q <= 6 else rng.uniform(0.3, 0.8)
        for r in range(q):
            for s in range(r):
                if rng.random() < density:
                    cols = {(x, y) for x in range(q) for y in range(x) if rng.random() < density}
                    extra[r, s] = cols | {(y, x) for x, y in cols}
    edges = []
    for i in range(q * q):
        for k in range(i):
            r, x, s, y = i // q, i % q, k // q, k % q
            if r == s or x == y or (x, y) in extra.get((r, s), ()):
                edges.append((i, k))
    n, rows = coloring(q, q * q, edges, [[True] * q] * (q * q), [False] * (q * q))
    if known is not None:
        return n, rows, "labels", False, known
    # Each model colours row 0 with a permutation; fixing it to the identity divides by q!.
    fixed = rows + [[1 + j * q + j] for j in range(q)]
    return n, rows, "labels", False, (fixed, factorial(q))


def guarded(rng, distributed=False):
    """Words on a path must match where their control is true (tests/control_counts.cpp).
    Distributed: out = AND_j (a_j == b_j) without auxiliaries, so the comparisons must be folded."""
    edges, width = rng.randint(1, 6), rng.randint(1, 3 if distributed else 4)
    n = (edges + 1) * width + edges
    rows = []
    for i in range(edges):
        g, start = i + 1, edges + i * width + 1
        out = n = n + 1
        pairs = [(start + j, start + width + j) for j in range(width)]
        if distributed:
            for a, b in pairs:
                rows += [[-out, a, -b], [-out, -a, b]]
            for signs in range(1 << width):
                row = [out]
                for j, (a, b) in enumerate(pairs):
                    s = -1 if signs >> j & 1 else 1
                    row += [s * a, s * b]
                rows.append(row)
        else:
            back = [out]
            for a, b in pairs:
                x = n = n + 1
                for l in (a, -a):
                    for r in (b, -b):
                        rows.append([l, r, -x if (l < 0) == (r < 0) else x])
                rows.append([-out, -x])
                back.append(x)
            rows.append(back)
        if rng.random() < 0.3:
            aux = n = n + 1
            rows += [[-g, aux], [g, -aux]]
            g = aux
        rows += [[-g, out], [g, -out]]
    for _ in range(rng.randint(0, 2 * edges)):
        rows.append([rng.choice((-1, 1)) * rng.randint(1, n) for _ in range(rng.randint(1, 4))])
    return n, rows, "control", False, None


def comparisons(rng):
    return guarded(rng, distributed=True)


def shared(rng):
    """Many clauses share one wide guard disjunction G (tests/shared_guard.cpp)."""
    width, payload = rng.randint(3, 20), rng.randint(2, 12)
    guard = [v if rng.random() < 0.5 else -v for v in range(1, width + 1)]
    n = width + payload
    rows = []
    for i in range(width + 1, n + 1):
        rows.append(guard + [rng.choice((-1, 1)) * i])
        if i > width + 1 and rng.random() < 0.6:
            rows.append(guard + [i - 1, rng.choice((-1, 1)) * i])
    for _ in range(rng.randint(0, 3)):
        rows.append([rng.choice((-1, 1)) * v for v in rng.sample(range(1, n + 1), 2)])
    return n + rng.randint(0, 3), rows, "control", False, None


def narrow(rng):
    """Clauses inside a sliding window, sometimes with long clauses, for variable elimination."""
    n, w = rng.randint(10, 120), rng.randint(2, 10)
    rows = []
    for _ in range(rng.randint(n // 2, 3 * n)):
        lo = rng.randint(1, max(1, n - w))
        span = range(lo, min(n, lo + w) + 1)
        k = rng.randint(1, min(len(span), 4))
        rows.append([rng.choice((-1, 1)) * v for v in rng.sample(span, k)])
    for _ in range(rng.randint(0, 2)):
        rows.append([rng.choice((-1, 1)) * v for v in rng.sample(range(1, n + 1), rng.randint(9, min(n, 16)))])
    return n, rows, "elimination", False, None


FAMILIES = {"grid": grid, "twobit": two_bit, "order": order, "orbit": orbit,
            "guarded": guarded, "comparisons": comparisons, "shared": shared, "narrow": narrow}
OPTION = {"labels": "--labelwork", "control": "--controlwork", "elimination": "--elimwork"}
TAGS = {"labels": r"\[labels\]", "control": r"\[(control|conditioning)\]", "elimination": r"\[elimination\]"}


def write(path, n, rows):
    with path.open("w") as stream:
        print("p cnf", n, len(rows), file=stream)
        for row in rows:
            print(*row, 0, file=stream)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--num", type=int, default=500)
    parser.add_argument("--family", choices=sorted(FAMILIES), action="append")
    parser.add_argument("--ganak", default="build/ganak")
    parser.add_argument("--seed", type=int, default=random.randrange(1 << 30))
    parser.add_argument("-j", type=int, default=16)
    parser.add_argument("-t", type=float, default=30)
    args = parser.parse_args()
    families = args.family or sorted(FAMILIES)
    directory = Path("fuzz-structure-out")
    directory.mkdir(exist_ok=True)

    def one(seed):
        rng = random.Random(seed)
        family = rng.choice(families)
        n, rows, counter, must, reference = FAMILIES[family](rng)
        label = family
        if family == "orbit":  # n = q^3; k: checked against a published count
            label += f"{round(n ** (1 / 3))}{'k' if isinstance(reference, int) else ''}"
        mutated = rng.random() < 0.25
        if mutated:
            for _ in range(rng.randint(1, 2)):
                mutate(rng, n, rows)
        if mutated and reference is not None:
            reference = None
        rows = scramble(rng, n, rows)
        path = directory / f"{family}-{seed}.cnf"
        write(path, n, rows)
        common = ["--prob", "0", "--verb", "1"]
        candidate = common + ordinary_search([OPTION[counter]])
        cmd = f"{args.ganak} {' '.join(candidate)} {path}"
        try:
            got, output = solve(args.ganak, candidate, path, args.t)
            if isinstance(reference, int):
                ref = str(reference)
            elif reference is not None:
                fixed, factor = reference
                ref_path = directory / f"{family}-{seed}-fixed.cnf"
                write(ref_path, n, fixed)
                ref, _ = solve(args.ganak, common + ordinary_search(), ref_path, args.t)
                ref_path.unlink()
                ref = None if ref is None else str(int(ref) * factor)
            else:
                ref, _ = solve(args.ganak, common + ordinary_search(), path, args.t)
            routes = [m.group(0) for m in re.finditer(TAGS[counter] + ".*", output)]
            counted = any(" counted" in r for r in routes)
            if must and not mutated and got is not None and not counted:
                raise ValueError(f"unmutated {family} instance was not counted by {counter}")
            if got is not None and ref is not None and got != ref:
                raise ValueError(f"{family}: {counter} route gave {got}, reference {ref}")
        except ValueError as error:
            print(f"seed {seed}: {error}\n  {cmd}", flush=True)
            return label, "failed", False
        outcome = "timeout" if got is None or ref is None else "matched"
        if outcome == "timeout":
            print(f"seed {seed}: {family} timeout (candidate={got is None}, reference={ref is None})", flush=True)
        path.unlink()
        return label, outcome, counted

    with ThreadPoolExecutor(args.j) as pool:
        results = list(pool.map(one, range(args.seed, args.seed + args.num)))
    for family in sorted({r[0] for r in results}):
        mine = [r for r in results if r[0] == family]
        if mine:
            print(f"  {family:12} {len(mine):4} runs, {sum(r[2] for r in mine):4} counted directly, "
                  f"{sum(r[2] and r[1] == 'matched' for r in mine):4} of them checked, "
                  f"{sum(r[1] == 'timeout' for r in mine)} timeouts, {sum(r[1] == 'failed' for r in mine)} failures")
    outcomes = [r[1] for r in results]
    print(f"{args.num} runs, {outcomes.count('matched')} matched, {outcomes.count('timeout')} timeouts, "
          f"{outcomes.count('failed')} failures (base seed {args.seed})")
    raise SystemExit(int("failed" in outcomes))


if __name__ == "__main__":
    main()
