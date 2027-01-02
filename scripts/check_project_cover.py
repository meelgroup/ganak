#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check an unweighted all-projections certificate. Needs libz3 (or z3 CLI).

Run with formula.cnf and proof.txt. Each record is a visible cube followed
by one hidden primary assignment, both zero-terminated. Independently
simulate the original gate equations on all records at once with Python
integer bit vectors. Unknown inputs are neither true nor false. Check
that the complement of the union of cubes is UNSAT in Z3.
"""
import ctypes
import ctypes.util
import functools
import shutil
import subprocess
import sys


def require(condition):
    if not condition:
        raise ValueError("invalid proof or unsupported input")


def unsat(source):
    if shutil.which("z3"):
        output = subprocess.check_output(["z3", "-in"], input=source.encode())
    else:
        z = ctypes.CDLL(ctypes.util.find_library("z3"))
        ptr = ctypes.c_void_p
        z.Z3_mk_config.restype = ptr
        z.Z3_mk_context.argtypes = [ptr]
        z.Z3_mk_context.restype = ptr
        z.Z3_eval_smtlib2_string.argtypes = [ptr, ctypes.c_char_p]
        z.Z3_eval_smtlib2_string.restype = ctypes.c_char_p
        cfg = z.Z3_mk_config()
        ctx = z.Z3_mk_context(cfg)
        output = z.Z3_eval_smtlib2_string(ctx, source.encode())
    require(output.strip() == b"unsat")


def verify(path, proof):
    rows, show = set(), set()
    for line in open(path):
        fields = line.split()
        if not fields:
            continue
        if fields[:2] == ["p", "cnf"]:
            n, m = map(int, fields[2:])
        elif fields[:3] == ["c", "p", "show"]:
            require(fields[-1] == "0")
            show.update(map(int, fields[3:-1]))
        elif fields[0] == "c":
            require(fields[:3] != ["c", "p", "weight"])
        else:
            c = frozenset(map(int, fields[:-1]))
            require(fields[-1] == "0" and len(set(map(abs, c))) == len(fields)-1)
            require(all(0 < abs(v) <= n for v in c))
            rows.add(c)
    require(len(rows) == m and all(0 < v <= n for v in show))
    root, = (next(iter(r)) for r in rows if len(r) == 1)
    equations = {}
    consumed = {frozenset([root])}
    for r in rows:
        if len(r) < 3:
            continue
        candidate, = (x for x in r if all(frozenset([-x, -y]) in rows for y in r-{x}))
        require(abs(candidate) not in equations and abs(candidate) not in show)
        equations[abs(candidate)] = (-candidate, r-{candidate})
        consumed.add(r)
        consumed.update(frozenset([-candidate, -y]) for y in r-{candidate})
    require(consumed == rows)
    # Reject cycles even in disconnected definitions.
    pending = set(equations)
    order = []
    while pending:
        ready = {v for v in pending if all(abs(i) not in pending for i in equations[v][1])}
        require(ready)
        pending -= ready
        order.extend(ready)

    bits = {}
    smt = [f"(declare-const x{v} Bool)" for v in show]
    count = 0
    for line in open(proof):
        data = list(map(int, line.split()))
        require(data.count(0) == 2 and data[-1] == 0)
        end = data.index(0)
        cube, witness = data[:end], data[end+1:-1]
        require(all(abs(x) in show for x in cube))
        require(all(0 < abs(x) <= n and abs(x) not in show and abs(x) not in equations for x in witness))
        require(len(set(map(abs, witness))) == len(witness))
        if len(set(map(abs, cube))) != len(cube):
            continue
        for x in cube+witness:
            bits[x] = bits.get(x, 0) | 1 << count
        clause = " ".join(f"(not x{x})" if x > 0 else f"x{-x}" for x in cube)
        smt.append("(assert (or false " + clause + "))")
        count += 1
    all_bits = (1 << count)-1
    for v in order:
        out, args = equations[v]
        yes, no = 0, all_bits
        for x in args:
            yes |= bits.get(x, 0)
            no &= bits.get(-x, 0)
        bits[out], bits[-out] = yes, no
    require(count and bits.get(root, 0) == all_bits)
    smt.append("(check-sat)")
    unsat("\n".join(smt))
    print(count, "verified witnesses, all", 1 << len(show), "projections")


if __name__ == "__main__":
    verify(*sys.argv[1:])
