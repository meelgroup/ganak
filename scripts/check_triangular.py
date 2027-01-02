#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Independent exact check for topologically numbered unweighted DIMACS.

For each output bit, prove by exhaustive local enumeration that exactly one
polarity works. Compile its positive cofactors to standalone Boolean code.
Run with one or more files. They may share expressions, never constraints.
Uses GCC/Clang vector extensions and AVX2. No Ganak dependencies.
"""
import argparse
from itertools import product
from pathlib import Path
import subprocess
import tempfile


def parse(path):
    clauses, units = [], []
    n = None
    with path.open() as source:
        for line in source:
            words = line.split()
            if not words:
                continue
            if words[0] == "c":
                if words[1:2] == ["p"] or words[1:2] == ["t"] and words[2:] != ["mc"]:
                    raise ValueError("plain MC only")
                continue
            if words[:2] == ["p", "cnf"] and n is None:
                n, expected = map(int, words[2:])
                if not 0 <= n <= 200000:
                    raise ValueError("bad variable count")
                continue
            row = list(map(int, words))
            if n is None or row[-1] != 0 or any(not 1 <= abs(x) <= n for x in row[:-1]):
                raise ValueError("one DIMACS clause per line required")
            if len(row) == 1:
                raise ValueError("empty clause")
            if len(row) == 2:
                units.append(row[0])
            else:
                clauses.append(row[:-1])
    if n is None or len(clauses) + len(units) != expected:
        raise ValueError("clause count mismatch")
    groups = [[] for _ in range(n + 1)]
    for row in clauses:
        groups[max(map(abs, row))].append(row)
    return groups, units


def compile_formula(path, expressions):
    groups, units = parse(path)
    sources = []
    ref = {}
    fixed = {abs(x): x > 0 for x in units}
    for y, rows in enumerate(groups[1:], 1):
        if not rows:
            if y in fixed:
                ref[y] = "one" if fixed[y] else "zero"
            else:
                ref[y] = f"b{len(sources)}"
                sources.append(y)
            continue
        xs = sorted({abs(x) for r in rows for x in r} - {y})
        if len(xs) > 6:
            raise ValueError("local support too large")
        for values in product([False, True], repeat=len(xs)):
            env = dict(zip(xs, values))
            allowed = 0
            for output in (False, True):
                env[y] = output
                allowed += all(any(env[abs(x)] == (x > 0) for x in row) for row in rows)
            if allowed != 1:
                raise ValueError(f"{path} has no functional definition at {y}")
        # y must be true iff some clause containing y would be false with y=0.
        forced = []
        for row in rows:
            if y in row and -y not in row:
                terms = [("~" if x > 0 else "") + ref[abs(x)] for x in row if x != y]
                forced.append("(" + (" & ".join(sorted(terms)) or "one") + ")")
        expr = " | ".join(sorted(forced)) or "zero"
        ref[y] = expressions.setdefault(expr, f"w{len(expressions)}")
    if len(sources) > 35:
        raise ValueError("more than 35 primary inputs")
    return len(sources), " & ".join(("" if u > 0 else "~") + ref[abs(u)] for u in units) or "one"


def generate(paths):
    expressions = {}
    formulas = [compile_formula(path, expressions) for path in paths]
    bits = max(n for n, _ in formulas)
    lanes = max(8, bits)
    print(f"{len(expressions)} expressions, 2^{lanes} lanes", flush=True)
    yield """#include <cstdio>
#include <cstdint>
using U = unsigned long long;
using V = U __attribute__((vector_size(32)));
int main() {
    V zero{}, one = ~zero;"""
    yield f"    U counts[{len(paths)}]{{}};"
    yield f"    for (U j = 0; j < (1ULL << {lanes - 8}); ++j) {{"
    for i in range(bits):
        if i < 8:
            masks = [sum(((k >> i) & 1) << (k % 64) for k in range(t, t + 64))
                     for t in range(0, 256, 64)]
            yield f"        V b{i}{{" + ", ".join(f"{m}ULL" for m in masks) + "};"
        else:
            yield f"        V b{i} = ((j >> {i - 8}) & 1) ? one : zero;"
    for expr, name in expressions.items():
        yield f"        V {name} = {expr};"
    for i, (_, mass) in enumerate(formulas):
        yield f"        V accept{i} = {mass};"
        yield f"        for (int k = 0; k < 4; ++k) counts[{i}] += __builtin_popcountll(accept{i}[k]);"
    yield "    }"
    for i, (n, _) in enumerate(formulas):
        yield f'    std::printf("%llu\\n", counts[{i}] >> {lanes - n});'
    yield "}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cnf", nargs="+", type=Path)
    files = parser.parse_args().cnf
    with tempfile.TemporaryDirectory() as tmp:
        cpp, exe = Path(tmp) / "check.cpp", Path(tmp) / "check"
        cpp.write_text("\n".join(generate(files)))
        subprocess.run(["g++", "-std=c++17", "-O1", "-mavx2", "-mpopcnt", str(cpp), "-o", str(exe)], check=True)
        counts = subprocess.check_output([str(exe)], text=True).splitlines()
        for name, count in zip(files, counts):
            print(name, count)


if __name__ == "__main__":
    main()
