#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check an unweighted projection independently of the Ganak BDD code.

Input is MCC DIMACS, one clause per line. First remove hidden units and
variables whose positive/negative clause pairs all resolve to tautologies.
Then fully resolve the small residual and Shannon-expand the visible CNF.
Decline large residuals rather than silently dropping resolvents.
"""
import argparse
from collections import defaultdict, deque
from functools import lru_cache
import lzma
from pathlib import Path
import random


def read(path):
    n, m = 0, None
    rows, shown = [], []
    with (lzma.open if path.suffix == ".xz" else open)(path, "rt") as source:
        for line in source:
            words = line.split()
            if not words:
                continue
            if words[:2] == ["p", "cnf"] and m is None:
                n, m = map(int, words[2:])
            elif words[:3] == ["c", "p", "show"] and words[-1] == "0":
                shown.extend(map(int, words[3:-1]))
            elif words[0] == "c":
                if words[:2] == ["c", "p"] or (words[1:2] == ["t"] and words[2:] != ["pmc"]):
                    raise ValueError("Expected unweighted PMC")
            elif words[-1] == "0":
                row = set(map(int, words[:-1]))
                if any(not 1 <= abs(x) <= n for x in row):
                    raise ValueError("Invalid literal")
                rows.append(row)
            else:
                raise ValueError("Invalid DIMACS row")
    if len(rows) != m or not shown or len(shown) != len(set(shown)) or any(not 1 <= v <= n for v in shown):
        raise ValueError("Invalid clause count or projection")
    return rows, set(shown)


def simplify(rows, shown):
    """Destructively simplify hidden variables, rechecking only neighbours."""
    occ = defaultdict(set)
    for i, row in enumerate(rows):
        if any(-x in row for x in row):
            rows[i] = None
        else:
            for x in row:
                occ[x].add(i)
    pending = {abs(x) for x in occ} - shown
    queue = deque(sorted(pending, reverse=True))

    def notify(row):
        for x in row:
            v = abs(x)
            if v not in shown and v not in pending:
                queue.append(v)
                pending.add(v)

    def drop(i):
        notify(rows[i])
        for x in rows[i]:
            occ[x].remove(i)
        rows[i] = None

    while queue:
        v = queue.popleft()
        pending.remove(v)
        if not (occ[v] or occ[-v]):
            continue
        pin = next((x for x in (v, -v) if any(len(rows[i]) == 1 for i in occ[x])), None)
        if pin:
            for i in list(occ[pin]):
                drop(i)
            for i in list(occ[-pin]):
                occ[-pin].remove(i)
                rows[i].remove(-pin)
                if not rows[i]:
                    return [set()]
                notify(rows[i])
        elif all(any(x != v and -x in rows[j] for x in rows[i])
                 for i in occ[v] for j in occ[-v]):
            for i in occ[v] | occ[-v]:
                drop(i)
    return [row for row in rows if row is not None]


def project(rows, shown):
    active = {frozenset(c) for c in rows}
    while True:
        if len(active) > 20000:
            raise ValueError("Too many residual clauses")
        occ = defaultdict(list)
        for row in active:
            for x in row:
                if abs(x) not in shown:
                    occ[x].append(row)
        if not occ:
            return active
        v = min(set(map(abs, occ)), key=lambda x: (len(occ[x]) * len(occ[-x]), -x))
        left, right = occ[v], occ[-v]
        if len(left) * len(right) > 250000:
            raise ValueError("Too many possible resolvents")
        active.difference_update(left, right)
        for a in left:
            for b in right:
                r = (a | b) - {v, -v}
                if not any(-x in r for x in r):
                    active.add(r)


def count(rows, shown):
    @lru_cache(maxsize=50000)
    def visit(cs, n):
        if not cs:
            return 1 << n
        if frozenset() in cs:
            return 0
        v = max(abs(x) for row in cs for x in row)
        return sum(visit(frozenset(row - {-lit} for row in cs if lit not in row), n - 1)
                   for lit in (-v, v))

    return visit(frozenset(rows), len(shown))


def self_test():
    rng = random.Random(6089)
    for _ in range(300):
        n = rng.randint(1, 9)
        shown = set(rng.sample(range(1, n + 1), rng.randint(1, n)))
        rows = [{rng.choice((-1, 1)) * rng.randint(1, n) for _ in range(rng.randint(1, 5))}
                for _ in range(rng.randrange(22))]
        mask = sum(1 << (v - 1) for v in shown)
        models = {a & mask for a in range(1 << n)
                  if all(any(((a >> (abs(x) - 1)) & 1) == (x > 0) for x in c) for c in rows)}
        if count(project(simplify(rows, shown), shown), shown) != len(models):
            raise AssertionError("Mismatch with Boolean brute force")
    print("300 projection checks passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("files", nargs="*", type=Path)
    args = parser.parse_args()
    if args.self_test:
        self_test()
    if not args.self_test and not args.files:
        parser.error("Provide at least one input or --self-test")
    for path in args.files:
        rows, shown = read(path)
        residual = simplify(rows, shown)
        projected = project(residual, shown)
        print(path.name, "residual", len(residual), "projected", len(projected),
              "count", count(projected, shown))


if __name__ == "__main__":
    main()
