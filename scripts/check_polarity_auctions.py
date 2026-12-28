#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Verify the circuit structure of unprojected MCC auction inputs.

    python3 scripts/check_polarity_auctions.py /data/t11-*/*.cnf.xz > auctions.csv

This audits MCC files with one clause per line and both weights explicit.
Skip projected tasks. Require a monotone, acyclic, fully defined circuit
and one positive root unit. Sharing counts describe the unmodified circuit,
not a lower bound for all possible counting algorithms.
"""
import argparse
from collections import Counter
import csv
from fractions import Fraction
from graphlib import TopologicalSorter
import lzma
from math import gcd
from pathlib import Path
import sys


def parse(path):
    prices, clauses = {}, []
    n = m = None
    with (lzma.open(path, "rt") if path.suffix == ".xz" else path.open()) as f:
        task = None
        for line in f:
            p = line.split()
            if not p:
                continue
            if p[:2] == ["p", "cnf"]:
                n, m = map(int, p[2:])
            elif p[:2] == ["c", "t"]:
                task = p[2]
                if task != "wmc":
                    return None
            elif p[:3] == ["c", "p", "weight"]:
                x = int(p[3])
                if x in prices or len(p) != 6 or p[-1] != "0":
                    raise ValueError(f"{path}: invalid weight {line}")
                prices[x] = Fraction(p[4])
            elif p[:3] in (["c", "p", "show"], ["c", "p", "optshow"]):
                raise ValueError(f"{path}: unexpected projection")
            elif p[0] != "c":
                if p[-1] != "0" or len(p) == 1:
                    raise ValueError(f"{path}: invalid clause {line}")
                clauses.append(tuple(sorted(map(int, p[:-1]))))
    if task != "wmc" or len(clauses) != m or not n:
        raise ValueError(f"{path}: missing WMC header or clause count mismatch")
    if set(prices) != set(range(-n, n+1)) - {0} or min(prices.values()) <= 0:
        raise ValueError(f"{path}: expected two positive prices per variable")
    return n, clauses, prices


def decode(clauses):
    # A monotone OR has (-g, a, b, ...) and every (g, -a), (g, -b), ...
    # An AND has the opposite signs. Match the entire multiset of binaries.
    pairs = Counter(c for c in clauses if len(c) == 2)
    gates, kinds = {}, {}
    for c in clauses:
        if len(c) < 3:
            continue
        if len(set(map(abs, c))) != len(c):
            raise ValueError(f"repeated variable in {c}")
        if c[0] < 0 < c[1]:
            output, inputs = -c[0], c[1:]
            kinds[output] = "OR"
        elif c[-2] < 0 < c[-1]:
            output, inputs = c[-1], tuple(-x for x in c[:-1])
            kinds[output] = "AND"
        else:
            raise ValueError(f"expected a monotone gate in {c}")
        if output in gates:
            raise ValueError(f"multiple definitions for {output}")
        gates[output] = inputs
        for x in inputs:
            pairs[(-x, output) if kinds[output] == "OR" else (-output, x)] -= 1
    if any(pairs.values()):
        raise ValueError("unmatched binary implications")
    return gates, kinds


def census(n, clauses, prices):
    roots = [c[0] for c in clauses if len(c) == 1]
    gates, kinds = decode(clauses)
    leaves = {i for i in range(1, n+1) if prices[i] != 1 or prices[-i] != 1}
    if set(gates) != set(range(1, n+1)) - leaves:
        raise ValueError("gate outputs must be exactly the unit-priced variables")
    fanout = Counter(x for inputs in gates.values() for x in inputs)
    if len(roots) != 1 or roots[0] not in gates or set(fanout) != set(range(1, n+1)) - set(roots):
        raise ValueError("expected one positive unit at the only root")
    depth = {}
    for v in TopologicalSorter(gates).static_order():
        depth[v] = 0 if v in leaves else 1 + max(depth[x] for x in gates[v])
    scale = 1
    for v in leaves:
        a, b = prices[v].denominator, prices[-v].denominator
        scale *= (a // gcd(a, b)) * b
    return (kinds[roots[0]], depth[roots[0]], len(gates), sum(fanout[g] > 1 for g in gates),
            len(leaves), sum(fanout[x] > 1 for x in leaves), scale.bit_length())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs="+")
    writer = csv.writer(sys.stdout)
    writer.writerow(["id", "root", "depth", "gates", "shared_gates", "priced_inputs",
                     "shared_inputs", "denominator_bits"])
    for path in parser.parse_args().paths:
        data = parse(path)
        if data:
            writer.writerow([path.name.split(".")[0], *census(*data)])


if __name__ == "__main__":
    main()
