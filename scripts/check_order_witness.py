#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check an order-witness certificate against a projected CNF with rational
prices. Uses Z3, Python integer arithmetic and a meet-in-the-middle bound.
"""
import math
import sys
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product

from check_project_cover import require, unsat


def impossible(width, depth):
    # A monotone wire has costs (fewest ones making it true,
    # fewest zeros making it false). AND of wires takes at most the sum
    # of true costs, exactly the smaller false cost. OR is dual.
    def bounds(a, b):
        return ((max(1, min(a[0], b[0])), min(width, a[1]+b[1])),
                (min(width, a[0]+b[0]), min(a[1], b[1])))

    def reaches(u, need):
        return u[0] >= need[0] and u[1] >= need[1]

    # Upper bounds on individual cost pairs, independently generated
    # forward over all possible formulas rather than by a log inequality.
    domains = [{(1, 1)}]
    for _ in range(depth):
        possible = {out for a, b in product(domains[-1], repeat=2) for out in bounds(a, b)}
        domains.append({(x, y) for a, b in possible
                        for x in range(1, a+1) for y in range(1, b+1) if x+y <= width+1})

    @lru_cache(None)
    def prefix(state):
        if not state:
            return {()}
        out = {tuple(sorted((state[0],) + tail)) for tail in prefix(state[1:])}
        for j in range(1, len(state)):
            pair = bounds(state[0], state[j])
            out.update(tuple(sorted(pair + tail))
                       for tail in prefix(state[1:j]+state[j+1:]))
        return out

    cut = min(2, depth)
    fronts = {((1, 1),) * width}
    for _ in range(cut):
        fronts = {new for state in fronts for new in prefix(state)}

    @lru_cache(None)
    def previous(d, hi, lo):
        # If both outputs are forced opposite on two consecutive input
        # weights, the incoming functions already satisfy the requirements
        # in some order. They cannot change orientation on this connected
        # part of the Boolean lattice. The idle choices cover this case.
        if len(range(width + 1 - hi[1], lo[0])) >= 2:
            return set()
        # Try all pairs of costs directly. Keep the weakest sufficient
        # requirements, since stronger ones cannot help a prefix.
        trials = set()
        for a, b in product(domains[d], repeat=2):
            upper, lower = bounds(a, b)
            if reaches(upper, hi) and reaches(lower, lo):
                trials.add(tuple(sorted((a, b))))
        minimal = []
        for a, b in sorted(trials, key=lambda pair: sum(map(sum, pair))):
            if not any((reaches(a, c) and reaches(b, e)) or (reaches(b, c) and reaches(a, e))
                       for c, e in minimal):
                minimal.append((a, b))
        return set(minimal)

    @lru_cache(None)
    def suffix(d, demands):
        if not demands:
            return {()}
        x, *rest = demands
        out = set()
        if x in domains[d]:
            out.update(tuple(sorted((x,)+tail)) for tail in suffix(d, tuple(rest)))
        for j, y in enumerate(rest):
            pairs = previous(d, x, y) | previous(d, y, x)
            if pairs:
                tails = suffix(d, tuple(rest[:j]+rest[j+1:]))
                out.update(tuple(sorted(p+tail)) for p, tail in product(pairs, tails))
        return out

    back = {tuple((x, width+1-x) for x in range(1, width+1))}
    for d in reversed(range(cut, depth)):
        back = {new for state in back for new in suffix(d, state)}

    @lru_cache(None)
    def matches(front, end):
        return not end or any(reaches(a, end[0]) and matches(front[:i]+front[i+1:], end[1:])
                              for i, a in enumerate(front))

    require(not any(matches(a, b) for a, b in product(fronts, back)))
    print("disjoint at layer", cut, "with", len(fronts), "prefixes and", len(back), "suffix bounds")


def check(cnf, proof):
    rows, show, prices = [], set(), {}
    for line in open(cnf):
        f = line.split()
        if not f:
            continue
        if f[:2] == ["p", "cnf"]:
            n, m = map(int, f[2:])
        elif f[:3] == ["c", "p", "show"]:
            show.update(map(int, f[3:-1]))
        elif f[:3] == ["c", "p", "weight"]:
            require(int(f[3]) not in prices)
            prices[int(f[3])] = Fraction(f[4])
        elif f[0] != "c":
            require(f[-1] == "0")
            rows.append(list(map(int, f[:-1])))
    require(len(rows) == m and all(0 < v <= n for v in show))
    require(all(abs(v) in show and -v in prices for v in prices))
    records = defaultdict(list)
    for line in open(proof):
        tag, *fields = line.split()
        records[tag].append(list(map(int, fields)))
    wires = records["wire"]
    width, depth = len(wires[0]), len(wires)-1
    require(all(len(row) == width for row in wires) and 2 <= width <= 64)
    impossible(width, depth)
    smt = ["(set-logic QF_UF)"]

    def decl(name):
        smt.append(f"(declare-const {name} Bool)")
        return name

    def named(name, term):
        decl(name)
        smt.append(f"(assert (= {name} {term}))")
        return name

    def neg(term):
        return f"(not {term})"

    def signed(l, term):
        return term if l > 0 else neg(term)

    def any_of(terms):
        return "(or false " + " ".join(terms) + ")"

    variables = {v: decl(f"x{v}") for v in show}

    def guard(l):
        require(abs(l) in show)
        return signed(l, variables[abs(l)])

    def bind(table, l, term):
        require(0 < abs(l) <= n and abs(l) not in show and abs(l) not in table)
        table[abs(l)] = signed(l, term)

    off, on = {}, {}
    conditions = []
    for y, *c in records["bad"]:
        condition = "(and true " + " ".join(map(guard, c)) + ")"
        bind(off, y, condition)
        conditions.append(condition)
    legal = named("legal", neg(any_of(conditions)))

    # Simulate the schedule with independent Boolean inputs, evaluating
    # every conditional exchange by AND and OR. A collision, or any
    # clause falsified by this proposed extension, disproves the proof.
    layers = [[] for _ in range(depth)]
    for t, i, j, g, *aliases in records["edge"]:
        require(0 <= t < depth and 0 <= i < width and 0 <= j < width and i != j)
        layers[t].append((i, j, guard(g), aliases))
    state = [decl(f"in{i}") for i in range(width)]
    collisions = []
    for t, row in enumerate(wires):
        for l, value in zip(row, state):
            bind(on, l, value)
        if t == depth:
            break
        outgoing = state.copy()
        active = [[] for _ in state]
        for i, j, control, aliases in layers[t]:
            a, b = state[i], state[j]
            for k, op in [(i, "and"), (j, "or")]:
                collisions.extend(f"(and {control} {g})" for g in active[k])
                active[k].append(control)
                outgoing[k] = f"(ite {control} ({op} {a} {b}) {outgoing[k]})"
            for l in aliases:
                bind(on, l, f"(and {control} {a} (not {b}))")
        state = [named(f"b{t}_{i}", x) for i, x in enumerate(outgoing)]
    inv, = records["inv"]
    require(len(inv) == width-1)
    wrong = []
    for l, a, b in zip(inv, state, state[1:]):
        term = f"(and {a} (not {b}))"
        wrong.append(term)
        bind(on, l, term)
    for tag, table in [("off", off), ("fixed", on)]:
        defaults, = records[tag]
        require(len(defaults) == n+1)
        for v in range(1, n+1):
            require(abs(defaults[v]) == v)
            table.setdefault(v, "true" if defaults[v] > 0 else "false")
    for v in range(1, n+1):
        if v not in show:
            variables[v] = named(f"x{v}", f"(ite legal {on[v]} {off[v]})")
    bad = [neg(any_of(signed(l, variables[abs(l)]) for l in row)) for row in rows]
    smt.append(f"(assert (or (and legal {any_of(collisions)}) "
               f"(and (or (not legal) {any_of(wrong)}) {any_of(bad)})))")
    smt.append("(check-sat)")
    unsat("\n".join(smt))
    print("verified all projections", 1 << len(show))
    print("mass", math.prod(prices.get(v, 1) + prices.get(-v, 1) for v in show))


if __name__ == "__main__":
    check(*sys.argv[1:])
