#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Validate a bank of ordered preferences with Z3.

Each line gives hidden bits in evaluation order. Keep the indicated
preference unless a clause whose other variables are already evaluated
would be falsified. Independently evaluate every original clause on the
completed assignments by grouping clauses at their last hidden index.
The solver seeks a projection missed by all strategies.
"""
from collections import defaultdict
import sys
from check_project_cover import require, unsat
from check_project_horn import literals


def verify(cnf, proof):
    rows, show = [], set()
    for line in open(cnf):
        f = line.split()
        if not f:
            continue
        if f[:2] == ["p", "cnf"]:
            n, m = map(int, f[2:])
        elif f[:3] == ["c", "p", "show"]:
            show.update(literals(f[3:]))
        elif f[0] == "c":
            require(f[:3] != ["c", "p", "weight"])
        else:
            rows.append(literals(f))
    require(len(rows) == m and all(0 < x <= n for x in show))
    used = {abs(l) for row in rows for l in row}
    require(all(v <= n for v in used))
    records = [literals(line.split()) for line in open(proof)]
    require(records)
    order = list(map(abs, records[0]))
    require(set(order) == used - show)
    require(all(list(map(abs, r)) == order for r in records))
    k = len(records)
    rank = {v: i+1 for i, v in enumerate(order)}
    tails = defaultdict(list)
    for row in rows:
        require(any(abs(l) in rank for l in row))
        pivot = max(row, key=lambda l: rank.get(abs(l), 0))
        tails[pivot].append([x for x in row if x != pivot])

    # Signed names for Boolean subexpressions, with 1 denoting true.
    # Hash-consing avoids expanding a separate CNF copy per strategy.
    nodes = {}
    smt = ["(set-logic QF_UF)"]
    for v in show:
        smt.append(f"(declare-const x{v+1} Bool)")

    def name(l):
        if abs(l) == 1:
            return "true" if l > 0 else "false"
        return f"x{l}" if l > 0 else f"(not x{-l})"

    def either(terms):
        ts = set(terms)
        ts.discard(-1)
        if not ts:
            return -1
        if len(ts) == 1:
            return next(iter(ts))
        if 1 in ts or any(-l in ts for l in ts):
            return 1
        key = tuple(sorted(ts))
        if key not in nodes:
            v = n+2+len(nodes)
            nodes[key] = v
            smt.append(f"(declare-const x{v} Bool)")
            smt.append(f"(assert (= x{v} (or {' '.join(map(name, key))})))")
        return nodes[key]

    values = {v: v+1 for v in show}

    def satisfied(row):
        return either(values[l] if l > 0 else -values[-l] for l in row)

    for record in records:
        # The clauses whose last signed preference is p conjoin to
        # (p OR A) AND (NOT p OR B), where A and B conjoin their tails.
        # Choosing p = B makes this expression exactly A OR B.
        missed = []
        for l in record:
            a = -either(-satisfied(c) for c in tails[l])
            b = -either(-satisfied(c) for c in tails[-l])
            values[abs(l)] = b if l > 0 else -b
            missed.append(-either((a, b)))
        bad = either(missed)
        smt.append(f"(assert {name(bad)})")
    smt.append("(check-sat)")
    print("evaluating",len(nodes),"distinct expressions",flush=True)
    unsat("\n".join(smt))
    print(k, "verified strategies, all", 1 << len(show), "projections")


if __name__ == "__main__":
    verify(*sys.argv[1:])
