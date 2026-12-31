#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check an implication-DAG certificate, via an independent Z3 bit-vector
identity. The first row contains the signed outputs of the implications.
The remaining rows specify complete assignments to the hidden inputs.
"""
from collections import defaultdict
import sys
from check_project_cover import require, unsat


def literals(fields):
    require(fields[-1] == "0")
    result = list(map(int, fields[:-1]))
    require(len(set(map(abs, result))) == len(result) and 0 not in result)
    return result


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
    cert = open(proof)
    outputs = set(literals(next(cert).split()))
    require(all(abs(y) <= n and abs(y) not in show for y in outputs))
    hidden = set(range(1, n+1)) - show - set(map(abs, outputs))
    samples = [set(literals(line.split())) for line in cert]
    require(samples and all(set(map(abs, row)) == hidden for row in samples))
    equations = defaultdict(list)
    units = []
    for row in rows:
        require(all(abs(x) <= n for x in row))
        if len(row) == 1:
            units.append(row[0])
        else:
            y, = outputs.intersection(row)
            equations[y].append([-l for l in row if l != y])
    require(set(equations) == outputs and len(units) == 1 and -units[0] in outputs)

    # The least extension is evaluated simultaneously for every witness.
    # Each projection variable is shared across all bit positions.
    k = len(samples)
    sort = f"(_ BitVec {k})"
    smt = ["(set-logic QF_BV)"]
    def name(l):
        return f"v{abs(l)}"
    def bind(v, term):
        smt.append(f"(define-fun {name(v)} () {sort} {term})")
    def expr(l):
        return name(l) if l > 0 else f"(bvnot {name(l)})"
    def fold(op, terms):
        if len(terms) == 1:
            return terms[0]
        return f"({op} {' '.join(terms)})"
    for v in show:
        smt.append(f"(declare-const x{v} Bool)")
        bind(v, f"(ite x{v} #b{'1'*k} #b{'0'*k})")
    for v in hidden:
        bind(v, "#b" + "".join("1" if v in sample else "0" for sample in samples))
    pending = set(outputs)
    while pending:
        ready = {y for y in pending if not any(i in pending for c in equations[y] for i in c)}
        require(ready)
        pending -= ready
        for y in ready:
            terms = [fold("bvand", [expr(i) for i in c]) for c in equations[y]]
            body = fold("bvor", terms)
            bind(y, body if y > 0 else f"(bvnot {body})")
    smt.append(f"(assert (= {expr(units[0])} #b{'0'*k}))")
    smt.append("(check-sat)")
    unsat("\n".join(smt))
    print(k, "verified witnesses, all", 1 << len(show), "projections")


if __name__ == "__main__":
    verify(*sys.argv[1:])
