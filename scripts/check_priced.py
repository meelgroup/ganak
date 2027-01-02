#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check exact weighted CLI counts, projection, feasibility and fallback."""

import argparse
from fractions import Fraction as Q
import itertools
from pathlib import Path
import random
import re
import subprocess
import tempfile


def oracle(n, rows, show, weights):
    """Count each distinct visible tuple once using Gaussian rationals."""
    visible = set(range(1, n + 1) if show is None else show)
    active = {abs(x) for row in rows for x in row} | {abs(x) for x in weights}
    # This also permits sparse declarations with thousands of free variables.
    free_multiplier = 1 << len(visible - active)
    columns = sorted(active & visible)
    models = set()
    for assignment in itertools.product((False, True), repeat=len(active)):
        true = {v if bit else -v for v, bit in zip(sorted(active), assignment)}
        if all(any(lit in true for lit in row) for row in rows):
            models.add(tuple(v if v in true else -v for v in columns))

    return price_models(models, weights, free_multiplier)


def price_models(models, weights, free_multiplier=1):
    real, imag = 0, 0
    for model in models:
        a, b = 1, 0
        for lit in model:
            if lit in weights:
                x, y = weights[lit]
            elif -lit in weights:
                # A single supplied weight implies the complement for its mate.
                x, y = weights[-lit]
                x, y = 1 - x, -y
            else:
                x, y = 1, 0
            a, b = a * x - b * y, a * y + b * x
        real, imag = real + a, imag + b
    return bool(models), (real * free_multiplier, imag * free_multiplier)


def encode(n, rows, show, weights, mode):
    lines = [f"p cnf {n} {len(rows)}", "c t wmc" if show is None else "c t pwmc"]
    if show is not None:
        lines.append("c p show " + " ".join(map(str, show)) + " 0")
    for lit, (a, b) in weights.items():
        value = str(a) if mode == 1 else f"{a}{'+' if b >= 0 else ''}{b}i"
        lines.append(f"c p weight {lit} {value} 0")
    for row in rows:
        lines.append(" ".join(map(str, row)) + " 0")
    return "\n".join(lines) + "\n"


def cases():
    for mode in (1, 2):
        i = mode - 1
        cancel = {1: (1, -i), -1: (-1, i)}
        # One visible assignment has twice as many witnesses as the other.
        yield mode, "cancel", 3, [[1, 2]], [1], cancel
        yield mode, "forced-zero", 2, [[1], [1, 2]], None, {1: (0, 0), -1: (2, i)}
        yield mode, "unsat", 2, [[1], [-1]], None, cancel
        yield mode, "defaults", 3, [[-1], [2, 3]], None, {
            1: (Q(1, 3), -i), 2: (Q(2, 7), 2 * i), -2: (Q(1, 7), i)}
        yield mode, "projected", 4, [[1, 3], [2, -3]], [1, 2, 4], {
            1: (-2, i), -1: (1, 0), 2: (Q(1, 5), -i), -2: (0, i),
            4: (1, i), -4: (2, -2 * i)}
        # Active, free weighted, and free unweighted variables are interleaved.
        # The projected cases also exclude thousands of unused witnesses.
        rows = [[2, 5002], [-2, 5003]]
        weights = {2: (-1, 2 * i), -2: (Q(3, 5), i), 5002: (Q(2, 3), -i),
                   100: (3, -i), -100: (2, 2 * i)}
        yield mode, "compact", 5003, rows, None, weights
        yield mode, "compact-projected", 5003, rows, [2, 100, 103, 5002], weights
        yield mode, "compact-zero", 5003, rows, [1, 2], cancel
        # All visible variables disappear. The remaining three hidden
        # witnesses for the clause collectively contribute a factor of one.
        yield mode, "compact-empty-show", 5003, [[5002, 5003]], [1, 3], {
            1: (1, i), -1: (2, -i)}

        rng = random.Random(15671)
        for k in range(48):
            n = rng.randrange(2, 9)
            variables = list(range(1, n + 1))
            show = None if k % 2 == 0 else sorted(rng.sample(variables, rng.randrange(1, n)))
            rows = []
            for _ in range(rng.randrange(1, 13)):
                clause = rng.sample(variables, rng.randrange(1, min(n, 5) + 1))
                rows.append([v * rng.choice((-1, 1)) for v in clause])
            weights = {}
            for v in show or variables:
                for lit in (v, -v):
                    weights[lit] = (Q(rng.randrange(-4, 5), rng.randrange(1, 6)),
                                    Q(i * rng.randrange(-4, 5), rng.randrange(1, 6)))
            yield mode, f"random-{k}", n, rows, show, weights


def squares():
    """Capacity encoding and an independent exhaustive cell-by-cell oracle."""
    rng = random.Random(94891)
    for k in (4, 9):
        n = k**3
        cells = [list(range(1 + c*k, 1 + (c+1)*k)) for c in range(k*k)]
        regions = [list(range(i*k, (i+1)*k)) for i in range(k)]
        regions += [list(range(i, k*k, k)) for i in range(k)]
        if k == 4:
            regions += [[i, i+1, i+4, i+5] for i in (0, 2, 8, 10)]
        rows = [[-a, -b] for cell in cells for a, b in itertools.combinations(cell, 2)]
        rows += [[cells[c][d] for c in region] for region in regions for d in range(k)]
        clues = {} if k == 4 else {c: (c//k + c%k) % k for c in range(60)}
        rows += [[cells[c][d]] for c, d in clues.items()]

        # Enumerate Sudoku or Latin grids directly, independently of
        # incidence counting, label domains and forced complements.
        used = [set() for _ in regions]
        incident = [[used[i] for i, group in enumerate(regions) if c in group]
                    for c in range(k*k)]
        chosen = set()
        models = []

        def visit(c):
            if c == k*k:
                models.append(tuple(v if v in chosen else -v for v in range(1, n+1)))
                return
            for d in ([clues[c]] if c in clues else range(k)):
                if any(d in group for group in incident[c]):
                    continue
                chosen.add(cells[c][d])
                for group in incident[c]:
                    group.add(d)
                visit(c+1)
                for group in incident[c]:
                    group.remove(d)
                chosen.remove(cells[c][d])

        visit(0)
        if len(models) < 2:
            raise RuntimeError("expected multiple square completions")
        # At order nine every varying price below belongs to a cell
        # in the high word of the placement mask.
        candidates = [v for v in range(1 if k == 4 else 64*k+1, n+1)
                      if len({model[v-1] for model in models}) == 2]
        for mode in (1, 2):
            for _ in range(4):
                weights = {}
                for v in rng.sample(candidates, 10):
                    for lit in (v, -v):
                        weights[lit] = (Q(rng.randrange(1, 8), rng.randrange(1, 6)),
                                        Q((mode-1)*rng.randrange(-5, 6), rng.randrange(1, 6)))
                rng.shuffle(rows)
                for row in rows:
                    rng.shuffle(row)
                yield k, mode, n, rows, weights, price_models(models, weights)


def verify(binary, path, mode, budget, expected, compact, placement=False):
    cmd = [binary, "--mode", str(mode), "--verb", "2"]
    if budget is not None:
        cmd.extend(["--pricedwork", str(budget)])
    process = subprocess.run(cmd + [str(path)], capture_output=True, text=True, timeout=30)
    output = process.stdout
    status = re.findall(r"^s (\S+)$", output, re.M)
    totals = re.findall(r"^c s exact arb frac (.+)$", output, re.M)
    feasible, total = expected
    wanted = "SATISFIABLE" if feasible else "UNSATISFIABLE"
    try:
        if process.returncode:
            raise ValueError(f"exit code {process.returncode}")
        if status != [wanted] or len(totals) != 1:
            raise ValueError(f"expected {wanted} and one exact count")
        if mode == 1:
            actual = Q(totals[0]), 0
        else:
            real, imag = totals[0].split(" + ")
            if not imag.endswith("i"):
                raise ValueError("missing imaginary component")
            actual = Q(real), Q(imag[:-1])
        if total != actual:
            raise ValueError(f"expected {total}, got {actual}")
        if compact and "[compact] removed" not in output:
            raise ValueError("unused variables were not compacted")
        if budget is None and "[priced] counted" not in output:
            raise ValueError("weighted direct route did not run")
        if budget == 0 and "[priced]" in output:
            raise ValueError("disabled weighted route ran")
        if placement and "[priced] counted weighted placements" not in output:
            raise ValueError("weighted placement route did not run")
        if budget == 1 and not placement and "[priced] declined" not in output:
            raise ValueError("missing work-limit decline")
    except ValueError as exc:
        raise RuntimeError(f"{path.stem}, mode {mode}, budget {budget}, {exc}\n"
                           f"{path.read_text()}{output[-2500:]}\n{process.stderr[-1000:]}") from exc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", help="path to the Ganak executable")
    args = parser.parse_args()
    runs = 0
    with tempfile.TemporaryDirectory() as directory:
        for mode, name, n, rows, show, weights in cases():
            path = Path(directory) / (name + ".cnf")
            path.write_text(encode(n, rows, show, weights, mode))
            expected = oracle(n, rows, show, weights)
            budgets = [None] if name.startswith("random-") else [None, 0, 1]
            for budget in budgets:
                verify(args.binary, path, mode, budget, expected, name.startswith("compact"))
                runs += 1
        for k, mode, n, rows, weights, expected in squares():
            path = Path(directory) / f"square-{k}.cnf"
            path.write_text(encode(n, rows, None, weights, mode))
            verify(args.binary, path, mode, 1, expected, False, placement=True)
            runs += 1
    print(f"Passed {runs} weighted CLI checks with exact counts and SAT status.")


if __name__ == "__main__":
    main()
