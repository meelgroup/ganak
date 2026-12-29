# SPDX-License-Identifier: MIT
"""Trusted front end for DW and KW. Reconstruct every table from DIMACS.

No solver data structures or recognition code are used. A certificate supplies
only a partition. First prove it covers the support and is a valid encoding,
then send the derived binary CSP, literal products and projected labels to
the independent search kernel. Disjoint components have disjoint images.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import gcd
import subprocess


def require(test, error):
    if not test:
        raise ValueError(error)


def _onehot(blocks, rows):
    require(all(0 <= i < len(rows) for i in blocks), 'bad DW row index')
    groups = [rows[i] for i in blocks]
    require(all(1 <= len(g) <= 32 for g in groups), 'bad DW width')
    return groups


def _dw(blocks, rows, groups, owner):
    # A named clause requires one of its signed literals. Check *all*
    # internal exclusions before discarding the other Boolean patterns.
    named = set(blocks)
    index = {x: j for g in groups for j, x in enumerate(g)}
    internal = set()
    edges = defaultdict(set)
    for i, row in enumerate(rows):
        if i in named:
            continue
        require(len(row) == 2 and all(-x in index for x in row),
                'expected DW binary exclusion')
        x, y = (-z for z in row)
        require(x != y, 'repeated DW literal')
        u, v = owner[abs(x)], owner[abs(y)]
        if u == v:
            internal.add(tuple(sorted((x, y))))
        elif u < v:
            edges[u, v].add((index[x], index[y]))
        else:
            edges[v, u].add((index[y], index[x]))
    for g in groups:
        require(all(pair in internal for pair in combinations(sorted(g), 2)),
                'DW missing internal exclusion')
    return [[1 << j for j in range(len(g))] for g in groups], edges, []


def _kw(rows, groups, owner):
    # Signed little-endian bit groups. For each clause enumerate the
    # local words falsifying its literals in each touched group. The
    # forbidden tuples are exactly the Cartesian product of these sets.
    # Pins remain separate so they do not obscure a colouring symmetry.
    positions = {abs(x): (1 << j, x > 0) for g in groups for j, x in enumerate(g)}
    allowed = [set(range(1 << len(g))) for g in groups]
    pins = [set() for _ in groups]
    edges = defaultdict(set)
    for row in rows:
        if len(row) == 1:
            pins[owner[abs(row[0])]].add(row[0])
            continue
        bad = {}
        for x in row:
            i = owner[abs(x)]
            bit, pos = positions[abs(x)]
            bad[i] = {code for code in bad.get(i, allowed[i])
                      if bool(code & bit) != (pos == (x > 0))}
        require(1 <= len(bad) <= 2, 'KW clause outside two domains')
        if len(bad) == 1:
            v, codes = bad.popitem()
            allowed[v].difference_update(codes)
        else:
            u, v = sorted(bad)
            edges[u, v].update((x, y) for x in bad[u] for y in bad[v])
    for (u, v), pairs in list(edges.items()):
        valid = {(x, y) for x, y in pairs if x in allowed[u] and y in allowed[v]}
        if valid:
            edges[u, v] = valid
        else:
            del edges[u, v]
    return [sorted(a) for a in allowed], edges, pins


def _components(values, edges, colour):
    adj = [[] for _ in values]
    for (u, v), pairs in edges.items():
        adj[u].append((v, pairs))
        adj[v].append((u, pairs))
    seen = set()
    for root in range(len(values)):
        if root in seen:
            continue
        seen.add(root)
        matching = colour
        component = [root]
        tables = []
        for u in component:
            for v, pairs in adj[u]:
                if matching:
                    matching = (len(pairs) == len(values[u]) == len(values[v])
                                == len({x for x, _ in pairs}) == len({y for _, y in pairs}))
                if matching:
                    # Having labelled u, there is exactly one possible
                    # colour order at v. Test cycle edges too.
                    decode = dict(pairs) if u < v else {y: x for x, y in pairs}
                    order = [decode[x] for x in values[u]]
                    if v in seen:
                        matching = order == values[v]
                    else:
                        values[v] = order
                if v not in seen:
                    seen.add(v)
                    component.append(v)
                if u < v:
                    tables.append((u, v, pairs))
        if colour and not matching:
            # General pair constraints use the same search as DW. Convert
            # raw words into indices only after the final order is known.
            tables = [(u, v, {(values[u].index(x), values[v].index(y)) for x, y in pairs})
                      for u, v, pairs in tables]
        yield component, tables, matching


def _run(component, tables, colour, values, groups, pins, shown, weights, limit, backend):
    require(len(component) <= (1024 if colour else 64), 'component too large')
    full = all(abs(x) in shown for i in component for x in groups[i])
    data = [f'{int(colour)} {int(full)} {len(component)} {len(tables)} {limit}']
    denominator = 1
    for i in component:
        products, codes, mask = [], [], 0
        for j, word in enumerate(values[i]):
            assignment = {x if word & (1 << b) else -x for b, x in enumerate(groups[i])}
            if not pins or pins[i] <= assignment:
                mask |= 1 << j
            price = Fraction(1)
            for x in assignment:
                if abs(x) in shown:
                    price *= weights.get(x, 1)
            products.append(price)
            codes.append(tuple(x in assignment for x in groups[i] if abs(x) in shown))
        # Clearing denominators per vertex gives exact integral arithmetic
        # and a common divisor for every projected tuple, even with zeros.
        scale = 1
        for p in products:
            scale *= p.denominator // gcd(scale, p.denominator)
        denominator *= scale
        data.append(f'{len(codes)} {mask}')
        data.append(' '.join(f'{codes.index(c)} {int(p * scale)}' for c, p in zip(codes, products)))
    ids = {v: i for i, v in enumerate(component)}
    for u, v, pairs in tables:
        data.append(f'{ids[u]} {ids[v]}')
        if not colour:
            data.append(str(len(pairs)))
            data.extend(f'{x} {y}' for x, y in sorted(pairs))
    result = subprocess.run([str(backend)], input='\n'.join(data) + '\n',
                            text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    require(result.returncode == 0, 'domain search failed: ' + result.stderr.strip())
    sat, numerator, work = map(int, result.stdout.split())
    require(sat in (0, 1) and 0 <= work <= limit, 'bad search result')
    return bool(sat), Fraction(numerator, denominator), work


def verify(kind, blocks, n, clauses, shown, weights, limit, backend):
    """Check a terminal domain step. Inputs have validated DIMACS ranges."""
    require(kind in ('KW', 'DW') and blocks, 'expected KW or DW domains')
    colour = kind == 'KW'
    groups = blocks if colour else _onehot(blocks, clauses)
    if colour:
        require(all(1 <= len(g) <= 3 for g in groups), 'bad KW width')
    owner = {abs(x): i for i, g in enumerate(groups) for x in g}
    require(len(owner) == sum(map(len, groups)) and all(1 <= x <= n for x in owner),
            'duplicate or invalid variable in domain partition')
    require(all(abs(x) in owner for row in clauses for x in row),
            'domain partition misses a clause variable')
    if colour:
        values, edges, pins = _kw(clauses, groups, owner)
        if not all(values):
            # The original unary clauses alone forbid every local word.
            return False, Fraction(0), 0
    else:
        values, edges, pins = _dw(blocks, clauses, groups, owner)
    sat, mass, work = True, Fraction(1), 0
    shown = set(shown)
    for component, tables, matching in _components(values, edges, colour):
        witness, price, cost = _run(component, tables, matching, values, groups, pins,
                                    shown, weights, limit - work, backend)
        sat &= witness
        mass *= price
        work += cost
    for x in shown - owner.keys():
        mass *= weights.get(x, 1) + weights.get(-x, 1)
    return sat, mass, work
