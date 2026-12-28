#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Compare the projected private-variable paths to brute force.

Run from the root of a Ganak checkout:
    python3 scripts/fuzz_polarity_private.py --ganak build/ganak --num 300

Use --permute input.cnf > output.cnf for an independent renumbering,
projection order and clause/literal order check on a larger instance.
"""
import argparse
from fractions import Fraction
import itertools
from pathlib import Path
import random
import subprocess
from statistics import median
import time
import tempfile

from fuzz_polarity import generate


def permute(text, rng):
    header = []
    clauses = []
    for line in text.splitlines():
        p = line.split()
        if not p:
            continue
        if p[0] == "p":
            ren = list(range(1, int(p[2]) + 1))
            rng.shuffle(ren)
            ren.insert(0, 0)
            header.append(line)
        elif p[:3] == ["c", "p", "weight"]:
            x = int(p[3])
            p[3] = str(ren[abs(x)] * (1 if x > 0 else -1))
            header.append(" ".join(p))
        elif p[:3] in (["c", "p", "show"], ["c", "p", "optshow"]):
            show = [str(ren[int(v)]) for v in p[3:-1]]
            rng.shuffle(show)
            header.append(" ".join(p[:3] + show + ["0"]))
        elif p[0] == "c":
            header.append(line)
        else:
            c = [str(ren[abs(x)] * (1 if x > 0 else -1)) for x in map(int, p[:-1])]
            rng.shuffle(c)
            clauses.append(" ".join(c + ["0"]))
    rng.shuffle(clauses)
    return "\n".join(header + clauses) + "\n"


def repeated(rng):
    # Shared block, private bits, a free visible bit, and independent hidden
    # gates. Never assume that the number of hidden witnesses is constant.
    size = rng.randint(6, 8)
    show = list(range(1, size + 4))
    n = len(show) + 2
    clauses = []
    for i in range(2):
        gate, own = n - i, size + i + 1
        if rng.randrange(3):
            xs = list(range(1, size + 1))
            rng.shuffle(xs)
            x, y = xs[:2]
            left, right = rng.choice((-own, own)), rng.choice((-y, y))
            clauses += [[gate, x, left], [gate, -x, right]]
            if rng.randrange(2):
                # Redundant resolvent or a nonredundant near miss.
                clauses.append([gate, left if rng.randrange(3) else -left, right])
            clauses.append([-gate] + [rng.choice((-v, v)) for v in xs[2:]])
        else:
            for v in range(1, size + 1):
                clauses.append([gate, rng.choice((-v, v)), rng.choice((-own, own))])
            clauses.append([-gate, rng.choice((-own, own))])
    return n, show, clauses


def brute(n, show, clauses, prices):
    seen = set()
    for val in itertools.product((0, 1), repeat=n):
        if all(any(val[abs(x)-1] == (x > 0) for x in row) for row in clauses):
            seen.add(tuple(val[v-1] for v in show))
    total = Fraction()
    for bits in seen:
        mass = Fraction(1)
        for v, b in zip(show, bits):
            mass *= prices.get(v if b else -v, 1)
        total += mass
    return total, bool(seen)


def run(ganak, path, mode, budget, require_slicing=False, decline=None, isolate=False):
    cmd = [ganak, "--mode", str(mode), "--seed", "0", "--threads", "1",
           "--prob", "0", "--verb", "2" if decline else "1", "--circuitwork", "0", "--pricedwork", "0",
           "--polaritywork", str(budget), "--polaritydec", "0", str(path)]
    if decline or isolate:
        cmd[1:1] = ["--thresholdwork", "0", "--hammingwork", "0", "--projectwork", "0"]
    return check_run(cmd, path, require_slicing, decline)


def check_run(cmd, path, require_slicing=False, decline=None):
    out = subprocess.run(cmd, check=True, stdout=subprocess.PIPE, text=True, timeout=40).stdout
    if decline:
        message = next((line for line in out.splitlines() if "[polarity] weighted declined" in line), "")
        if decline not in message or "[polarity] weighted counted" in out or "s SATISFIABLE" not in out.splitlines():
            raise RuntimeError(f"expected decline {decline} and SAT in {out}\n{path.read_text()}")
    count, hit = None, False
    for line in out.splitlines():
        if line.startswith("c s exact arb"):
            count = Fraction(line.split()[-1])
        if "[polarity]" in line and "counted" in line and " shared " in line:
            hit = "functions 0 " not in line and ("weighted" in line or "shared 0 " not in line)
            if require_slicing and int(line.split(" slices ")[1].split()[0]) < 2:
                raise RuntimeError("expected multiple slices")
    return count, hit


def edge_prices(ganak, path, rng):
    # y = a OR b, y implies c. The fourth visible bit is free. Put y
    # in optshow or input cleanup would discard its price before the test.
    # As y is defined, enumerating every bit counts each projection once.
    # Vary the size across the Puura threshold in the hidden-price tests.
    for i in range(8):
        a, b, c, free, y = [rng.choice((-v, v)) for v in range(1, 6)]
        clauses = [[y, -a], [y, -b], [-y, a, b], [-y, c]]
        weights = {x: Fraction(rng.randint(1, 7), 8) for v in (1, 2, 3) for x in (v, -v)}
        for extra, reason in (({}, None), ({a: 0}, "nonpositive weight"),
                              ({free: -1, -free: 1}, "nonpositive weight"),
                              ({y: Fraction(3, 5), -y: Fraction(1, 5)}, "hidden weight")):
            prices = {**weights, **extra}
            n = 11 if y in prices and i % 2 else 5
            show = [v for v in range(1, n+1) if v != abs(y)]
            text = [f"p cnf {n} 4", "c t pwmc", "c p show " + " ".join(map(str, show)) + " 0"]
            if y in prices:
                text.append("c p optshow " + " ".join(map(str, range(1, n+1))) + " 0")
            text.extend(f"c p weight {x} {w} 0" for x, w in prices.items())
            text.extend(" ".join(map(str, row + [0])) for row in clauses)
            path.write_text(permute("\n".join(text), rng))
            want, _ = brute(n, range(1, n+1), clauses, prices)
            if y in prices:
                check_optional_price(ganak, path, want)
                continue
            got, hit = run(ganak, path, 1, 2500000000, decline=reason, isolate=True)
            if got != want or hit != (reason is None):
                raise RuntimeError(f"edge prices {i}: {got} expected {want} hit={hit}\n{path.read_text()}")
    print("8 positive controls and 32 weight declines matched exhaustive counts and SAT on fallback")


def check_optional_price(ganak, path, want):
    # Keep earlier direct routes enabled. The full CLI must reach polarity,
    # decline and include the defined price once, with or without Arjun.
    for flags in ([], ["--arjun", "0"]):
        cmd = [ganak, "--mode", "1", "--threads", "1", "--seed", "0",
               "--prob", "0", "--verb", "2", *flags, str(path)]
        got, hit = check_run(cmd, path, decline="hidden weight")
        if hit or got != want:
            raise RuntimeError(f"optional price {flags}: got {got} expected {want}\n{path.read_text()}")


def decline_checks(ganak, path):
    # Independent hidden witnesses have no effect on a visible binary clause.
    # The other cases exceed the allowed number of factors and common bits.
    cases = [(4, [1, 2], [[1, 2], [1, 3], [-3, 4]], "no constrained hidden group", 3)]
    # Add a second private bit per factor. The projected clauses are x_i | z_i.
    rows = [[i, i + 66] for i in range(1, 34)] + [[i + 33, -i - 66] for i in range(1, 34)]
    cases.append((99, list(range(1, 67)), rows, "large shared support", 3 ** 33))
    rows = [[38, x] for x in range(1, 36)] + [[39, -x] for x in range(1, 36)] + [[-38, 36], [-39, 37]]
    cases.append((39, list(range(1, 38)), rows, "large shared support", 2 ** 35 + 2))
    for n, show, rows, reason, want in cases:
        text = [f"p cnf {n} {len(rows)}", "c t pwmc", "c p show " + " ".join(map(str, show)) + " 0"]
        for v in show:
            text += [f"c p weight {v} 1 0", f"c p weight {-v} 1 0"]
        path.write_text("\n".join(text + [" ".join(map(str, row + [0])) for row in rows]) + "\n")
        got, hit = run(ganak, path, 1, 2500000000, decline=reason)
        if hit or got != want:
            raise RuntimeError(f"fallback got {got} expected {want}")


def slicing(ganak, path, rng):
    """Two large overlapping scopes force several conditioned slices.

    With private bits a and b both true, every shared assignment extends.
    With a false, all shared bits must be true. With b false, all must be
    false. A free visible variable contributes the sum of its prices.
    """
    shared = list(range(1, 20))
    a, b, free, y, z = 20, 21, 22, 23, 24
    rows = [[y, x] for x in shared] + [[z, -x] for x in shared] + [[-y, a], [-z, b]]
    shown = shared + [a, b, free]
    text = [f"p cnf {z} {len(rows)}", "c t pwmc", "c p show " + " ".join(map(str, shown)) + " 0"]
    for v in shown:
        text += [f"c p weight {v} 0.3 0", f"c p weight {-v} 0.8 0"]
    for row in rows:
        text.append(" ".join(map(str, row + [0])))
    yes, no = Fraction(3, 10), Fraction(8, 10)
    want = ((yes + no) ** len(shared) * yes ** 2 +
            (yes ** len(shared) + no ** len(shared)) * yes * no) * (yes + no)
    cnf = "\n".join(text) + "\n"
    for trial in (cnf, permute(cnf, rng)):
        path.write_text(trial)
        got, hit = run(ganak, path, 1, 2500000000, require_slicing=True)
        if not hit or got != want:
            raise RuntimeError(f"slicing test: got {got} expected {want} hit={hit}")
    print("Sliced projected mass agrees with the closed form in both orders")


def cardinality(text, limit):
    """Independent coefficient sum for a proposed upper bound on true bits."""
    weights = {}
    show = []
    for line in text.splitlines():
        p = line.split()
        if p[:3] == ["c", "p", "weight"]:
            weights[int(p[3])] = Fraction(p[4])
        elif p[:3] == ["c", "p", "show"]:
            show.extend(map(int, p[3:-1]))
    a = [Fraction(1)] + [Fraction(0)] * limit
    for v in show:
        a = [mass * weights.get(-v, 1) + (a[j-1] * weights.get(v, 1) if j else 0)
             for j, mass in enumerate(a)]
    return sum(a)


def controls(baseline, candidate):
    directory = Path(__file__).resolve().parents[1] / "tests" / "cnf-files"
    for name in ("grid_proj", "project_polarity", "project_polarity_sorter",
                 "empty_pwmc", "project_enum_witness", "wmc_rational", "wpmc_rational"):
        mode = int(name not in ("grid_proj", "project_polarity", "project_polarity_sorter"))
        answers = set()
        times = [[], []]
        for j in (0, 1, 1, 0, 0, 1):
            cmd = ["prlimit", "--as=3758096384", (baseline, candidate)[j], "--mode", str(mode),
                   "--seed", "0", "--threads", "1", "--prob", "0", "--verb", "1",
                   str(directory / (name + ".cnf"))]
            t = time.monotonic()
            out = subprocess.check_output(cmd, text=True, timeout=60)
            times[j].append(time.monotonic() - t)
            answers.add(next(line for line in out.splitlines() if line.startswith("c s exact arb")))
        if len(answers) != 1:
            raise RuntimeError(f"{name} disagrees: {answers}")
        print(name, *map(median, times), *answers, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ganak", default="build/ganak")
    parser.add_argument("--num", type=int, default=300)
    parser.add_argument("--seed", type=int, default=19)
    parser.add_argument("--permute", type=Path)
    parser.add_argument("--controls", help="compare against this baseline executable")
    parser.add_argument("--cardinality", type=Path, help="CNF for an independent cardinality check")
    parser.add_argument("--max-true", type=int)
    opt = parser.parse_args()
    if opt.controls:
        controls(opt.controls, opt.ganak)
        return
    if opt.cardinality:
        if opt.max_true is None:
            parser.error("--cardinality requires --max-true")
        print(cardinality(opt.cardinality.read_text(), opt.max_true))
        return
    rng = random.Random(opt.seed)
    if opt.permute:
        print(permute(opt.permute.read_text(), rng), end="")
        return
    hit = [0, 0]
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "trial.cnf"
        decline_checks(opt.ganak, path)
        edge_prices(opt.ganak, path, random.Random(opt.seed))
        slicing(opt.ganak, path, random.Random(opt.seed))
        for i in range(opt.num):
            n, show, clauses = repeated(rng) if i % 4 < 2 else generate(rng)
            mode = int(i % 4 != 0)
            rows = [f"p cnf {n} {len(clauses)}", "c t " + ("pwmc" if mode else "pmc"),
                    "c p show " + " ".join(map(str, show)) + " 0"]
            prices = {}
            if mode:
                for v in show:
                    if rng.randrange(5) == 0:
                        continue
                    for x in (v, -v):
                        w = f"{rng.randint(0, 2)}.{rng.randint(1, 999):03d}"
                        prices[x] = Fraction(w)
                        rows.append(f"c p weight {x} {w} 0")
            for c in clauses:
                rows.append(" ".join(map(str, c + [0])))
            want, _ = brute(n, show, clauses, prices)
            text = "\n".join(rows) + "\n"
            for j, budget in enumerate((2500000000, 2500000000, 1)):
                path.write_text(text if not j else permute(text, rng))
                got, used = run(opt.ganak, path, mode, budget)
                if got != want:
                    raise RuntimeError(f"case {i} budget {budget} got {got} expected {want}\n{path.read_text()}")
                hit[mode] += int(used)
        if not all(hit):
            raise RuntimeError("no coverage of at least one path")
        print(f"{opt.num} cases x 3 comparisons, integer and weighted split hits {hit}")


if __name__ == "__main__":
    main()
