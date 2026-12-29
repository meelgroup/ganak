#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Validate a bank of ordered preferences with Z3.

Each line gives hidden bits in evaluation order. Keep the indicated
preference unless a clause whose other variables are already evaluated
would be falsified. Independently evaluate every original clause on the
completed assignments, with one bit-vector position for each strategy.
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
    zero, ones = "#b" + "0"*k, "#b" + "1"*k
    smt = ["(set-logic QF_BV)"]

    def bind(v, term):
        smt.append(f"(define-fun y{v} () (_ BitVec {k}) {term})")

    def combine(op, terms):
        if not terms:
            return zero if op == "bvor" else ones
        if len(terms) == 1:
            return terms[0]
        return f"({op} {' '.join(terms)})"

    def value(l):
        return f"y{l}" if l > 0 else f"(bvnot y{-l})"

    def satisfied(row):
        return combine("bvor", [value(l) for l in row])

    incident = defaultdict(list)
    for row in rows:
        for l in row:
            incident[l].append([x for x in row if x != l])
    known = set(show)
    for v in show:
        smt.append(f"(declare-const x{v} Bool)")
        bind(v, f"(ite x{v} {ones} {zero})")
    for i, v in enumerate(order):
        def may_ignore(l):
            return combine("bvand", [
                satisfied(c) for c in incident[l] if all(abs(x) in known for x in c)
            ])
        pref = "#b" + "".join("1" if r[i] > 0 else "0" for r in records)
        keep = f"(bvand {pref} {may_ignore(-v)})"
        flip = f"(bvand (bvnot {pref}) (bvnot {may_ignore(v)}))"
        bind(v, f"(bvor {keep} {flip})")
        known.add(v)
    all_rows = combine("bvand", [satisfied(row) for row in rows])
    smt.append(f"(assert (= {all_rows} {zero}))")
    smt.append("(check-sat)")
    unsat("\n".join(smt))
    print(k, "verified strategies, all", 1 << len(show), "projections")


if __name__ == "__main__":
    verify(*sys.argv[1:])
