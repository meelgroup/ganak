#!/usr/bin/env python3
"""Independent exact MCC DIMACS checker for modest induced widths.

Usage: python3 verify_elimination.py file.cnf[.xz] --expect 17/32
Exit 0 for a count or match, 1 for disagreement, 2 for decline or bad input.
Shown literals default to unit weights. Require both polarities if weighted.
Counts are mathematical rationals, so decimal expectations must be exact.
"""

import argparse
from fractions import Fraction
from heapq import heapify, heappop, heappush
import lzma
from math import gcd
import sys


class Decline(Exception):
    pass


def rational(token):
    # Bound exponent expansion before constructing a Fraction.
    if len(token) > 1024 or abs(int(token.lower().partition('e')[2] or 0)) > 1024:
        raise Decline("large rational")
    return Fraction(token)


def parse(lines):
    header = None
    clauses, pending = [], []
    weights = {}
    shown = None
    for line in lines:
        fields = line.split()
        if not fields:
            continue
        if fields[0] == 'c':
            if fields[1:2] in (['ind'], ['show'], ['weight']):
                raise Decline('unsupported legacy directive')
            if fields[1:2] != ['p']:
                continue
            if fields[2:3] == ['show'] and fields[-1] == '0':
                if shown is None:
                    shown = set()
                shown.update(map(int, fields[3:-1]))
            elif len(fields) == 6 and fields[2] == 'weight' and fields[-1] == '0':
                lit = int(fields[3])
                if lit in weights:
                    raise ValueError("duplicate weight")
                weights[lit] = rational(fields[4])
            else:
                raise Decline("unsupported c p directive")
        elif fields[0] == 'p':
            if header or len(fields) != 4 or fields[1] != 'cnf':
                raise ValueError("bad header")
            header = tuple(map(int, fields[2:]))
        else:
            if not header:
                raise ValueError("missing header")
            for lit in map(int, fields):
                if abs(lit) > header[0]:
                    raise ValueError("literal out of range")
                if lit:
                    pending.append(lit)
                else:
                    clauses.append(pending)
                    pending = []
    if not header or header[0] < 0 or header[1] != len(clauses) or pending:
        raise ValueError("invalid DIMACS or truncated input")
    n = header[0]
    if shown is not None and any(v < 1 or v > n for v in shown):
        raise ValueError("invalid projection")
    return n, clauses, shown, weights


def count(problem, limit=50_000_000, memory=256 << 20):
    n, clauses, shown, weights = problem
    if n > limit:
        raise Decline("variable budget")
    if shown is None:
        shown = set(range(1, n + 1))
    if any(abs(lit) not in shown or -lit not in weights for lit in weights):
        raise Decline("hidden or incomplete weights")

    # Each shown variable contributes its denominator exactly once. Intermediate
    # magnitudes are bounded by products of the sums of absolute coefficients.
    coeff = {}
    bits = 1
    denominator = 1
    for v in shown:
        a, b = weights.get(-v, Fraction(1)), weights.get(v, Fraction(1))
        d = a.denominator // gcd(a.denominator, b.denominator) * b.denominator
        lo, hi = int(a*d), int(b*d)
        bits += (abs(lo) + abs(hi)).bit_length()
        denominator *= d
        coeff[v] = lo, hi

    # Propagate units before building the elimination plan. Removing a forced
    # shown variable folds its coefficient into the scalar exactly once.
    active = {}
    incidence = {v: set() for v in range(1, n + 1)}
    units = []
    work = n
    for key, clause in enumerate(clauses):
        lits = set(clause)
        if any(-lit in lits for lit in lits):
            continue
        if not lits:
            return Fraction(0), work
        if len(lits) == 1:
            units.extend(lits)
        active[key] = lits
        for lit in lits:
            incidence[abs(lit)].add(key)
    result = 1
    while units:
        lit = units.pop()
        v = abs(lit)
        if v not in incidence:
            continue  # Any conflicting unit would already have become empty.
        if v in shown:
            result *= coeff[v][lit > 0]
        for key in incidence[v]:
            clause = active[key]
            work += len(clause)
            if work > limit:
                raise Decline("propagation budget")
            if lit in clause:
                for x in clause:
                    if abs(x) != v:
                        incidence[abs(x)].remove(key)
                del active[key]
            else:
                clause.remove(-lit)
                if not clause:
                    return Fraction(0), work
                if len(clause) == 1:
                    units.extend(clause)
        del incidence[v]

    # A clause is a sparse factor with just one forbidden local assignment.
    # A message instead stores all entries. Local bit i names scope[i].
    factors = {}
    for key, lits in active.items():
        scope = tuple(sorted(map(abs, lits)))
        if len(scope) > limit.bit_length():
            raise Decline("clause exceeds row budget")
        bad = sum(1 << i for i, v in enumerate(scope) if -v in lits)
        factors[key] = (scope, bad, None)
    del active

    # Plan all eliminations first. Minimize active factor count within a
    # quantifier block. Charge incidence scans and local bit extractions.
    steps = []
    cells = 0
    for visible in (False, True):
        todo = [(len(edges), v) for v, edges in incidence.items()
                if (v in shown) == visible]
        heapify(todo)
        while todo:
            degree, v = heappop(todo)
            if v not in incidence or degree != len(incidence[v]):
                continue
            inputs = sorted(incidence.pop(v))
            neighbors = set()
            cost = 1
            for key in inputs:
                scope = factors[key][0]
                cost += len(scope)
                neighbors.update(scope)
            neighbors.discard(v)
            tail = tuple(sorted(neighbors))
            width = len(tail)
            work += cost << (width + 1)
            cells += 1 << width
            # Estimate message storage including Python integer and list overhead.
            # Use an external address-space cap for the input and graph as well.
            if work > limit or cells * (48 + (bits+6)//7) > memory:
                size = str(work) if work.bit_length() <= 64 else f">= 2^{work.bit_length()-1}"
                raise Decline(f"width {width}, at least 2^{width} cells, planned work {size}")
            out = len(clauses) + len(steps)
            factors[out] = (tail, None, None)
            for x in tail:
                incidence[x].difference_update(inputs)
                incidence[x].add(out)
                if (x in shown) == visible:
                    heappush(todo, (len(incidence[x]), x))
            steps.append((v, inputs, out))

    for v, inputs, out in steps:
        tail = factors[out][0]
        positions = {x: i for i, x in enumerate((v,) + tail)}
        lookups = []
        for key in inputs:
            scope, bad, table = factors.pop(key)
            lookups.append(([positions[x] for x in scope], bad, table))

        def product(row):
            value = 1
            for offsets, bad, table in lookups:
                index = sum(((row >> bit) & 1) << i for i, bit in enumerate(offsets))
                if table is None:
                    if index == bad:
                        return 0
                else:
                    value *= table[index]
                    if not value:
                        return 0
            return value

        message = []
        for row in range(0, 2 << len(tail), 2):
            lo, hi = product(row), product(row + 1)
            if v in shown:
                a, b = coeff[v]
                message.append(a * lo + b * hi)
            else:
                # Hidden variables go first, so all their inputs are Boolean.
                message.append(lo | hi)
        if tail:
            factors[out] = (tail, None, message)
        else:
            result *= message[0]
    return Fraction(result, denominator), work


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cnf")
    parser.add_argument("--expect", help="exact rational")
    parser.add_argument("--work", type=int, default=50_000_000)
    args = parser.parse_args()
    try:
        opener = lzma.open if args.cnf.endswith(".xz") else open
        with opener(args.cnf, "rt") as source:
            answer, work = count(parse(source), args.work)
        if hasattr(sys, "set_int_max_str_digits"):
            sys.set_int_max_str_digits(0)
        print(f"count={answer} work={work}")
        if args.expect is not None and answer != rational(args.expect):
            print("count mismatch", file=sys.stderr)
            return 1
        return 0
    except (OSError, EOFError, lzma.LZMAError, ValueError, ZeroDivisionError,
            MemoryError, Decline) as error:
        print(f"declined: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
