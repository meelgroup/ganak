#!/usr/bin/env python3
"""Independent verifier for the canonical planning input encoding.

Read a plain CNF on stdin. The original matrix must occupy the final
square of variable IDs in row order. Every edge exclusion and the local
witness channel are checked explicitly. Only positive weights of equal
sum per arc and absent arc prices in {1,3} after scaling are handled.
Specify either both polarities of a variable or neither.
"""
import itertools
import math
import sys
from fractions import Fraction


def need(ok):
    if not ok:
        raise ValueError("unrecognized encoding")


def read():
    rows, weights = [], {}
    n = m = None
    for line in sys.stdin:
        x = line.split()
        if not x:
            continue
        if x[0] == "p":
            need(x[1] == "cnf" and n is None)
            n, m = map(int, x[2:])
        elif x[0] == "c":
            if x[1:3] == ["p", "weight"]:
                need(int(x[3]) not in weights and x[5:] == ["0"])
                weights[int(x[3])] = Fraction(x[4])
            elif x[1:2] == ["t"]:
                need(x[2] in ("mc", "wmc"))
            else:
                need(x[1:2] != ["p"])
        else:
            need(x[-1] == "0")
            rows.append(frozenset(map(int, x[:-1])))
    need(len(rows) == m and all(0 < abs(x) <= n for row in rows for x in row))
    # An omitted polarity on a priced variable would be the complement,
    # not a unit price. Accept only complete signed pairs here.
    need(all(0 < abs(x) <= n and -x in weights for x in weights))
    denominator = 1
    price = {}
    for i in range(1, n + 1):
        a, b = weights.get(i, Fraction(1)), weights.get(-i, Fraction(1))
        d = math.lcm(a.denominator, b.denominator)
        denominator *= d
        price[i], price[-i] = int(a * d), int(b * d)
    return n, set(rows), denominator, price


def simplify(rows, chosen):
    fixed = set(chosen)
    while True:
        absent = {-x for x in fixed}
        need(not (absent & fixed))
        rows = {r - absent for r in rows if not r & fixed}
        need(frozenset() not in rows)
        units = {next(iter(r)) for r in rows if len(r) == 1}
        if not units:
            return rows, fixed
        fixed |= units


def tables(rows, scope, chosen, exposed, price):
    """Enumerate truth tables of connected components after fixing the channel."""
    rows, fixed = simplify(rows, chosen)
    value = math.prod(price[x] for x in fixed)
    left = scope - set(map(abs, fixed))
    need(exposed <= left)
    pairs = {}
    while left:
        group = {min(left)}
        part = set()
        while True:
            incident = {r for r in rows if any(abs(x) in group for x in r)}
            if not incident:
                break
            part.update(incident)
            rows -= incident
            group.update(abs(x) for r in incident for x in r)
        need(group <= left and len(group) <= 16 and len(group & exposed) <= 1)
        left -= group
        arc = next(iter(group & exposed), 0)
        z = [0, 0]
        for values in itertools.product(*((i, -i) for i in group)):
            v = set(values)
            if all(v & row for row in part):
                z[int(arc in v)] += math.prod(price[x] for x in v)
        if arc:
            pairs[arc] = z
        else:
            value *= z[0]
    need(not rows)
    return value, pairs


def local(rows, scope, loop, arcs, price):
    no_out, _ = tables(rows, scope, {-loop} | {-x for x in arcs}, set(), price)
    self_only, _ = tables(rows, scope, {loop} | {-x for x in arcs}, set(), price)
    # When the loop is absent, establish the exact OR-channel relation
    # syntactically. In the nonempty case a witness in the long clause
    # is automatic and its remaining literal has to be false.
    sub, fixed = simplify(rows, {-loop})
    bridge = max(sub, key=len)
    candidates = set(bridge)
    for x in arcs:
        target = next(y for y in candidates
                      if frozenset((-x, y)) in sub and frozenset((x, -y)) in sub)
        candidates.remove(target)
    need(len(candidates) == 1)
    h = next(iter(candidates))
    need(all(frozenset((-x, -h)) in sub for x in arcs))
    coefficient, pairs = tables(sub - {bridge}, scope, fixed | {-h}, arcs, price)
    return no_out, self_only, coefficient, pairs


def evaluate(rows, scope, loop, off, matrix, price):
    empty, alone, c, pairs = local(rows, scope, loop, set(off), price)
    n = len(matrix) - 1
    columns = []
    # Transpose the calculation. Designate vertices with zero incoming
    # arcs, instead of zero outgoing arcs. The root is listed last.
    base = {price[x] + price[-x] for row in matrix for x in row}
    need(len(base) == 1)
    base = base.pop()
    for j in range(n + 1):
        cells = [matrix[i][j] for i in range(n) if i != j]
        need(all(price[-x] in (1, 3) for x in cells))
        triple = sum(1 << i for i in range(n)
                     if i != j and price[-matrix[i][j]] == 3)
        absent = 3 ** triple.bit_count()
        if j == n:
            root_mask, root_absent = triple, absent
            continue
        diag = matrix[j][j]
        a, b = pairs[off[j]]
        inactive = absent * price[-diag]
        columns.append((1 << j, triple, absent, inactive, absent * price[diag], price[-diag], a, b))
    zero = c * math.prod(pairs[x][0] for x in off)
    total = 0
    powers = [base ** i for i in range(n + 1)]
    threes = [3 ** i for i in range(n + 1)]
    for s in range(1 << n):
        choices = powers[s.bit_count()]
        fixed_product = mixed_product = 1
        for bit, mask, d, inactive, loop_cost, no_loop, a, b in columns:
            if s & bit:
                f, g = inactive, 0
            else:
                # A nonempty incoming set, or an isolated loop. g is
                # the case where the incoming edge from the root is used.
                v = choices * threes[(mask & ~s).bit_count()]
                f = loop_cost + no_loop * (v - d)
                g = no_loop * v
            fixed_product *= f
            mixed_product *= a * f + b * g
        root = choices * threes[(root_mask & ~s).bit_count()]
        # For an empty root star use 'empty' once, removing its
        # provisional nonempty-channel contribution 'zero'.
        total += ((alone - zero) * root_absent + empty * root) * fixed_product
        total += c * root_absent * mixed_product
    return total


def check():
    n, rows, denominator, price = read()
    roots = [r for r in rows if len(r) > 2 and
             all(frozenset((-x, -y)) in rows for x, y in itertools.combinations(r, 2))]
    need(len(roots) == 1)
    root = roots[0]
    size = len(root)
    need(3 <= size <= 24 and size * size <= n)
    start = n - size * size + 1
    arc = [[start + i * size + j for j in range(size)] for i in range(size)]
    edges = {frozenset((-arc[i][j], -arc[j][k]))
             for i, j, k in itertools.product(range(size), repeat=3) if not i == j == k}
    need(edges <= rows)
    cache = {}
    result = 0
    for x in sorted(root):
        sub, fixed = simplify(rows - edges, {x})
        need(all(abs(v) < start for v in fixed))
        touched = {abs(v) for r in sub for v in r if abs(v) >= start}
        idx = next(i for i, row in enumerate(arc) if set(row) == touched)
        order = [i for i in range(size) if i != idx] + [idx]
        matrix = [[arc[i][j] for j in order] for i in order]
        scope = set(range(1, start)) | touched
        scope -= set(map(abs, fixed))
        args = local(sub, scope, matrix[-1][-1], set(matrix[-1][:-1]), price)
        key = (*args[:3], tuple(tuple(args[3][a]) for a in matrix[-1][:-1]),
               tuple((price[a], price[-a]) for row in matrix for a in row))
        if key not in cache:
            cache[key] = evaluate(sub, scope, matrix[-1][-1], matrix[-1][:-1], matrix, price)
        result += cache[key] * math.prod(price[v] for v in fixed)
        print("verified row", idx, file=sys.stderr, flush=True)
    print(Fraction(result, denominator))


if __name__ == "__main__":
    check()
