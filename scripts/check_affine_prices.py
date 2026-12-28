#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Cross-check exact complex outputs for parity systems with small covers or narrow tables.

This independent checker accepts the MCC format with complete pairs of complex
weights. It recognizes full forbidden parity classes directly, solves in descending
variable order, then uses vertex-cover conditioning or narrow factor tables.
It does not use any Ganak library or its factor tables.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import lcm, prod
from pathlib import Path
import random
import re
import sys


def parse(path):
    weights = {}
    groups = defaultdict(set)
    n = None
    with path.open() as stream:
        for line in stream:
            fields = line.split()
            if fields[:2] == ["p", "cnf"]:
                n = int(fields[2])
            elif fields[:3] == ["c", "p", "weight"]:
                assert len(fields) == 6 and fields[5] == "0" and fields[4].endswith("i")
                z = fields[4][:-1].replace("+-", "-")
                match = re.search(r"(?<![eE])[+-]", z[1:])
                j = match.start() + 1
                weights[int(fields[3])] = (Fraction(z[:j]), Fraction(z[j:]))
            elif fields[:3] == ["c", "p", "show"]:
                raise ValueError("projection unsupported")
            elif fields and fields[0] != "c":
                assert fields[-1] == "0"
                row = sorted(set(map(int, fields[:-1])), key=abs)
                key = tuple(map(abs, row))
                if len(set(key)) == len(key):
                    groups[key].add(tuple(x < 0 for x in row))
    return n, groups, weights


def coordinates(n, groups):
    pivots = {}
    for key, patterns in groups.items():
        parity = {sum(pattern) % 2 for pattern in patterns}
        assert key and len(patterns) == 2 ** (len(key) - 1) and len(parity) == 1
        row = set(key)
        if parity.pop() == 0:
            row.add(0)
        while row:
            v = max(row)
            assert v != 0, "inconsistent system"
            if v not in pivots:
                pivots[v] = row - {v}
                break
            row.remove(v)
            row ^= pivots[v]
    free = set(range(1, n + 1)) - pivots.keys()
    form = {0: {0}}
    for v in range(1, n + 1):
        if v in free:
            form[v] = {v}
        else:
            acc = set()
            for u in pivots[v]:
                acc ^= form[u]
            form[v] = acc
    return free, form


def multiply(x, y):
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c


def combine(values):
    while len(values) > 1:
        values = [multiply(x, y) for x, y in zip(values[::2], values[1::2])] + (
            values[-1:] if len(values) % 2 else [])
    return values[0] if values else (1, 0)


def sparse_buckets(free, factors):
    """Compute the sum by direct tables if the vertex cover is large."""
    # Use a second coordinate order. Sweep the lightest columns first and
    # change all improving targets at once. A column operation reindexes
    # assignments, never the positions of the factor values.
    rows = list(map(set, factors))
    columns = {v: {r for r, s in enumerate(rows) if v in s} for v in free}
    for _ in range(10):
        changed = False
        for v in sorted(free, key=lambda x: (len(columns[x]), -x)):
            src = columns[v]
            if len(src) < 2:
                continue
            for u, shared in Counter(x for i in src for x in rows[i]).items():
                if u != v and len(columns[u]) >= len(src) and 2 * shared > len(src):
                    columns[u] ^= src
                    for i in src:
                        rows[i] ^= {u}
                    changed = True
        if not changed:
            break

    tables = []
    for row, pair in zip(rows, factors.values()):
        assert len(row) <= 8
        tables.append((sorted(row), [pair[bin(b).count("1") % 2] for b in range(1 << len(row))]))
    neighbors = {v: set() for v in free}
    for scope, _ in tables:
        for v in scope:
            neighbors[v].update(scope)
    largest = 0
    while neighbors:
        v = min(neighbors, key=lambda x: (len(neighbors[x]), -x))
        active = sorted(neighbors.pop(v) - {v})
        largest = max(largest, len(active))
        assert len(active) <= 12, "wide table"
        for x in active:
            neighbors[x].discard(v)
            neighbors[x].update(active)
        slots = {x: j for j, x in enumerate([v] + active)}
        here = [([slots[x] for x in scope], t) for scope, t in tables if v in scope]
        tables = [(s, t) for s, t in tables if v not in s]
        out = []
        for a in range(1 << len(active)):
            re_sum, im_sum = 0, 0
            for b in (2 * a, 2 * a + 1):
                terms = []
                for indices, values in here:
                    index = sum(((b >> j) & 1) << p for p, j in enumerate(indices))
                    terms.append(values[index])
                x, y = combine(terms)
                re_sum += x
                im_sum += y
            out.append((re_sum, im_sum))
        tables.append((active, out))
    return combine([t[0] for _, t in tables]), largest


def alternate(path):
    n, groups, weights = parse(path)
    free, forms = coordinates(n, groups)
    terms = defaultdict(lambda: [[], []])
    divisors = []
    for v in {abs(i) for i in weights}:
        pair = (weights[-v], weights[v])
        d = lcm(*(x.denominator for p in pair for x in p))
        divisors.append(d)
        support = frozenset(forms[v] - {0})
        for b in (0, 1):
            p = pair[b ^ (0 in forms[v])]
            terms[support][b].append(tuple(x.numerator * (d // x.denominator) for x in p))
    factors = {s: [combine(xs) for xs in pair] for s, pair in terms.items()}
    cover = []
    while True:
        freq = Counter(v for s in factors if len(s - set(cover)) > 1 for v in s - set(cover))
        if not freq:
            break
        cover.append(max(freq, key=freq.get))
        if len(cover) > 8:
            (real, imag), width = sparse_buckets(free, factors)
            den = prod(divisors)
            return Fraction(real, den), Fraction(imag, den), f"bucket width {width}"
    leaves = free - set(cover)
    real, imag = 0, 0
    for assignment in product((False, True), repeat=len(cover)):
        true = {v for v, bit in zip(cover, assignment) if bit}
        fixed = []
        choices = {v: [[], []] for v in leaves}
        for s, values in factors.items():
            b = len(s & true) % 2
            left = s & leaves
            if left:
                (v,) = left
                choices[v][0].append(values[b])
                choices[v][1].append(values[1 - b])
            else:
                fixed.append(values[b])
        for low, high in choices.values():
            a, b = combine(low)
            c, d = combine(high)
            fixed.append((a + c, b + d))
        a, b = combine(fixed)
        real += a
        imag += b
    den = prod(divisors)
    return Fraction(real, den), Fraction(imag, den), f"cover {len(cover)}"


def controls():
    """Dense equality CNFs with and without a residual disjunction."""
    for size in (48, 256):
        rows = [f"{i} -{j} 0" for i in range(1, size + 1) for j in range(1, size + 1) if i != j]
        weights = [f"c p weight {i} 1/2+1/3i 0" for i in range(1, size + 1)]
        weights += [f"c p weight -{i} 1/2-1/3i 0" for i in range(1, size + 1)]
        for residual in (False, True):
            clauses = rows + (["1 2 3 0"] if residual else [])
            lines = [f"p cnf {size} {len(clauses)}", "c t wmc", *weights, *clauses]
            name = f"equal-{size}" + ("-residual" if residual else "")
            yield name, "\n".join(lines) + "\n"


def shuffle(cnf, destination):
    """Permute an unprojected MCC CNF with one complete clause per line."""
    rng = random.Random(964892)
    header, clauses, weights = [], [], []
    with cnf.open() as stream:
        raw = stream.read().splitlines()
    n = int(next(line.split()[2] for line in raw if line.startswith("p cnf ")))
    order = list(range(1, n + 1))
    rng.shuffle(order)

    def renamed(x):
        lit = int(x)
        assert 1 <= abs(lit) <= n
        return str((1 if lit > 0 else -1) * order[abs(lit) - 1])

    for line in raw:
        if line.startswith("c p show"):
            raise ValueError("projection unsupported")
        if line.startswith("c p weight"):
            fields = line.split()
            fields[3] = renamed(fields[3])
            weights.append(" ".join(fields))
        elif line.startswith(("p", "c")):
            header.append(line.strip())
        elif line.strip():
            fields = line.split()
            assert fields[-1] == "0"
            row = list(map(renamed, fields[:-1]))
            rng.shuffle(row)
            clauses.append(" ".join(row + ["0"]))
    rng.shuffle(clauses)
    rng.shuffle(weights)
    with destination.open("x") as stream:
        stream.write("\n".join(header + clauses + weights) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cnf", type=Path, nargs="?")
    parser.add_argument("log", type=Path, nargs="?", help="Ganak log, or new CNF path with --shuffle")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--shuffle", action="store_true", help="write the renumbered input for a second run")
    mode.add_argument("--controls", type=Path, help="write dense equality CNFs to a new directory")
    args = parser.parse_args()
    if args.controls:
        args.controls.mkdir()
        for name, body in controls():
            (args.controls / (name + ".cnf")).write_text(body)
        return
    if not args.cnf or not args.log:
        parser.error("please give both a CNF and a log or output path")
    if args.shuffle:
        shuffle(args.cnf, args.log)
        return
    real, imag, cover = alternate(args.cnf)
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    expected = f"c s exact arb frac {real} + {imag}i"
    with args.log.open() as stream:
        assert [line.rstrip() for line in stream if line.startswith(("s ", "c s exact "))] == [
            "s SATISFIABLE", expected]
    print(args.cnf.stem, cover, "exact match")


if __name__ == "__main__":
    main()
