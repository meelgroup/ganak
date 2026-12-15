"""Check the complete non-unit clause family before interpreting any pins."""

import json
import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path

from closure import count_split
from poset import Unsupported, cnf


def closure_clauses(n):
    for a, b in combinations(range(1, n + 1), 2):
        if a | b != b:
            yield frozenset((-a, -b, a | b))


def pair_clauses(n):
    # Equal coordinate sums of two cube points are equivalent to equal
    # bitwise intersections and unions. The CNF forbids both orientations.
    groups = defaultdict(list)
    for a, b in combinations(range(n), 2):
        groups[a & b, a | b].append((a + 1, b + 1))
    for pairs in groups.values():
        for (a, b), (c, d) in combinations(pairs, 2):
            yield frozenset((-a, -b, c, d))
            yield frozenset((-c, -d, a, b))


def recognize(path):
    n, clauses = cnf(path)
    body = {frozenset(c) for c in clauses if len(c) != 1}
    pins = {next(iter(c)) for c in clauses if len(c) == 1}
    if n >= 3 and n <= 511 and not n & (n + 1):
        method = "union-closed"
        expected = closure_clauses(n)
    elif 4 <= n <= 256 and not n & (n - 1):
        method = "equal-pair-sums"
        expected = pair_clauses(n)
    else:
        raise Unsupported("dimensions")
    for clause in expected:
        if clause not in body:
            raise Unsupported("missing clause")
        body.remove(clause)
    if body:
        raise Unsupported("additional clause")
    d = (n + 1).bit_length() - 1
    result = dict(structure=method, dimension=d, pins=len(pins), status="recognized")
    if method == "union-closed" and d <= 5:
        yes = sum(1 << x for x in pins if x > 0)
        no = sum(1 << -x for x in pins if x < 0)
        result.update(status="exact", count=str(count_split(d, yes, no)))
    return result


if __name__ == "__main__":
    for name in sys.argv[1:]:
        try:
            result = recognize(Path(name))
        except (Unsupported, ValueError) as err:
            result = dict(status="decline", reason=str(err))
        print(json.dumps(dict(input=Path(name).name, **result)))
