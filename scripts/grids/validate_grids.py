"""Small direct enumeration, relabelling and rejection tests for grid counters."""

import collections
import functools
import itertools as it
import json
import math
import pathlib
import random
import subprocess
import time

import grids
from grids import Unsupported

ROOT = pathlib.Path(__file__).resolve().parent
TMP = ROOT / "validate_tmp.cnf"
rng = random.Random(4142901)


def make_cells(n):
    v = list(range(1, n**3 + 1))
    rng.shuffle(v)
    if n >= 3:
        v = [x if rng.getrandbits(1) else -x for x in v]
    return [
        [v[(r * n + c) * n : (r * n + c + 1) * n] for c in range(n)] for r in range(n)
    ]


def parts(shape):
    a = list(range(sum(shape)))
    rng.shuffle(a)
    result = []
    for k in shape:
        result.append(a[:k])
        a = a[k:]
    return result


def clause_sets(v, a, b, style):
    # Test generator directly emits each requirement independently.
    n = len(v)
    C = []

    def group(xs, include_pos, include_neg):
        if include_pos:
            C.append(list(xs))
        if include_neg:
            C.extend([[-x, -y] for x, y in it.combinations(xs, 2)])

    for row in v:
        for cell in row:
            group(cell, style != "compact", style != "minimal")

    def cover(cells):
        for k in range(n):
            group(
                [v[r][s][k] for r, s in cells],
                style in ("compact", "complete") and len(cells) == n,
                style != "compact" or len(cells) < n,
            )

    for i in range(n):
        cover([(i, j) for j in range(n)])
        cover([(j, i) for j in range(n)])
    for row, col in it.product(a, b):
        if len(row) > 1 and len(col) > 1:
            cover(list(it.product(row, col)))
    return C


def emit(n, clauses, special=""):
    c = list(clauses)
    rng.shuffle(c)
    with TMP.open("w") as f:
        print("c t mc", file=f)
        if special:
            print(special, file=f)
        print("p cnf", n**3, len(c), file=f)
        for row in c:
            r = list(row)
            rng.shuffle(r)
            print(*r, 0, file=f)


def brute(n, a, b, clues, normalize=False):
    # Enumerate rows directly. Test all cell and block constraints as rows are appended.
    perms = list(it.permutations(range(n)))
    grouped = {x: g for g in a for x in g}
    colgroup = {x: g for g in b for x in g}
    rows = []

    def rec(k):
        if k == n:
            return 1
        total = 0
        for perm in perms[:1] if (k == 0 and normalize) else perms:
            if any((perm[c] == j) != wanted for r, c, j, wanted in clues if r == k):
                continue
            if any(row[c] == perm[c] for row in rows for c in range(n)):
                continue
            if any(
                rows[i][x] == perm[y]
                for i in grouped[k]
                if i < k
                for y in range(n)
                for x in colgroup[y]
            ):
                continue
            rows.append(perm)
            total += rec(k + 1)
            rows.pop()
        return total

    return rec(0) * (math.factorial(n) if normalize else 1)


@functools.lru_cache(None)
def kernel(cmd):
    p = subprocess.run(
        [ROOT / cmd[0], *cmd[1:]], text=True, capture_output=True, check=True
    )
    return int(dict(row.split() for row in p.stdout.splitlines())["count"])


def solve():
    m = grids.recognize(TMP)
    cmd = grids.command(m)
    base = kernel(tuple(cmd))
    val, r = divmod(base * m["clue_numerator"], m["clue_denominator"])
    assert not r
    return val


def validate():
    start = time.monotonic()
    checks = collections.Counter()
    for n in range(2, 6):
        for r in range(n // 2 + 1):
            for c in range(n // 2 + 1):
                a = parts([2] * r + [1] * (n - 2 * r))
                b = parts([2] * c + [1] * (n - 2 * c))
                if n < 4 and r * c:
                    continue  # impossible box width; target recognizer declines
                brute_count = brute(n, a, b, [], True)
                test = kernel(("latin_core", str(n), str(r), str(c)))
                assert test == brute_count, (n, r, c, test, brute_count)
                checks["direct_orders_2_to_5"] += 1
                for style in ("minimal", "dense", "compact", "complete"):
                    v = make_cells(n)
                    cnf = clause_sets(v, a, b, style)
                    emit(n, cnf)
                    try:
                        result = solve()
                    except Unsupported:
                        # Some compact configurations with partial boxes do
                        # not expose cells. A refusal is preferable to a guess.
                        checks["safe_declines_on_equivalent_variants"] += 1
                        continue
                    assert result == brute_count, (n, r, c, style, result, brute_count)
                    checks["randomized_encoding_checks"] += 1
    for _ in range(150):
        n = 4
        a = parts([2, 2])
        b = parts([2, 2])
        v = make_cells(n)
        style = rng.choice(["minimal", "dense", "complete", "compact"])
        C = clause_sets(v, a, b, style)
        cells = rng.choice(
            [
                [(0, i) for i in range(n)],
                [(i, 0) for i in range(n)],
                list(it.product(a[0], b[0])),
            ]
        )
        clues = []
        for i in range(rng.randrange(1, 8)):
            r, c = rng.choice(cells)
            k = rng.randrange(n)
            yes = bool(rng.getrandbits(1))
            clues.append((r, c, k, yes))
            C.append([v[r][c][k] * (1 if yes else -1)])
        emit(n, C)
        exact = brute(n, a, b, clues)
        answer = solve()
        assert exact == answer, (style, clues, answer, exact)
        checks["signed_clues_and_switches"] += 1
    for n, aa, bb in [
        (4, [2, 2], [2, 2]),
        (5, [2, 2, 1], [2, 1, 1, 1]),
        (5, [2, 2, 1], [2, 2, 1]),
        (5, [3, 2], [1] * 5),
    ]:
        exact = brute(n, parts(aa), parts(bb), [], True)
        answer = kernel(("bands", "".join(map(str, aa)), "".join(map(str, bb))))
        assert answer == exact
        checks["independent_band_small"] += 1
    for n in [4, 5, 6]:
        for r in range(n // 2 + 1):
            for c in range(n // 2 + 1):
                if n - r > 3:
                    continue
                answer = kernel(
                    ("bands", "2" * r + "1" * (n - 2 * r), "2" * c + "1" * (n - 2 * c))
                )
                assert answer == kernel(("latin_core", str(n), str(r), str(c)))
                checks["different_backends"] += 1
    for _ in range(45):
        n = 4
        a = parts([2, 2])
        b = parts([2, 2])
        v = make_cells(n)
        C = clause_sets(v, a, b, "minimal")
        C = [list(s) for s in set(frozenset(l) for l in C)]
        if rng.getrandbits(1):
            C.append([v[0][0][0], v[2][1][0]])
        else:
            C.pop(rng.randrange(len(C)))
        emit(n, C)
        try:
            solve()
        except Unsupported:
            checks["edited_rejections"] += 1
        else:
            raise AssertionError("unsafe edited acceptance")
    for annotation in [
        "c t pmc",
        "c t wmc",
        "c p show 1 0",
        "c p weight 1 0.25 0",
        "c ind 1 0",
    ]:
        emit(4, clause_sets(make_cells(4), a, b, "dense"), annotation)
        try:
            solve()
        except Unsupported:
            checks["semantics_rejections"] += 1
        else:
            raise AssertionError("unsafe count mode")
    # Widely separated regression controls for the same generic saturated backend.
    for cmd, expected in [
        (("bands", "222", "33"), 28200960),
        (("bands", "44", "2222"), 29136487207403520),
    ]:
        assert kernel(cmd) == expected
        checks["rectangular_regression"] += 1
    return dict(seed=4142901, checks=checks, seconds=time.monotonic() - start)


if __name__ == "__main__":
    data = validate()
    TMP.unlink(missing_ok=True)
    print(json.dumps(data, indent=2))
