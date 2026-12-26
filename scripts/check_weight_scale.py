#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check --weightscale on random weighted CNFs: the count must equal brute
force and print exactly as with --weightscale 0."""

import argparse
from fractions import Fraction as Q
from pathlib import Path
import random
import re
import subprocess
import tempfile

from check_priced import encode, oracle

ROUTES = (["--pricedwork", "0"], ["--pricedwork", "0", "--arjun", "0"], [],
          ["--pricedwork", "0", "--cache", "0"])


def number(rng):
    kind = rng.randrange(7)
    if kind == 0:
        return Q(0)
    if kind == 1:
        return Q(rng.choice((-1, 1)))
    if kind == 2:  # amplitude-like decimal with a long denominator
        return Q(rng.choice(("0.70710678118654757273731092936941422522068023681640625",
                             "-0.70710678118654746171500846685376",
                             "0.9238795325112867384831361050601117312908172607421875",
                             "3.673940397442059375E-16")))
    return Q(rng.randrange(-6, 7), rng.randrange(1, 8))


def pair(rng, i):
    """The two weights of a variable; None for a weight that is not given."""
    def value():
        return number(rng), i * number(rng)
    kind = rng.randrange(8)
    a = value()
    if kind == 0:
        return a, a  # equal
    if kind == 1:
        return a, (-a[0], -a[1])  # cancelling
    if kind == 2:
        return a, (a[0], -a[1])  # conjugates
    if kind == 3:
        return a, (1 - a[0], -a[1])  # sum to one
    if kind == 4:
        return a, None  # the complement is implied
    if kind == 5:
        return (Q(0), Q(0)), value()
    return a, value()


def cases(count):
    rng = random.Random(170)
    for k in range(count):
        mode = 1 + k % 2
        n = rng.randrange(2, 11)
        variables = list(range(1, n + 1))
        show = None if rng.randrange(3) else sorted(rng.sample(variables, rng.randrange(1, n)))
        rows = []
        for _ in range(rng.randrange(1, 16)):
            clause = rng.sample(variables, rng.randrange(1, min(n, 4) + 1))
            rows.append([v * rng.choice((-1, 1)) for v in clause])
        weights = {}
        for v in show or variables:
            if rng.randrange(5) == 0:
                continue
            pos, neg = pair(rng, mode - 1)
            weights[v] = pos
            if neg is not None:
                weights[-v] = neg
        yield mode, f"scale-{k}", n, rows, show, weights


def run(binary, mode, options, path):
    cmd = [binary, "--mode", str(mode), "--verb", "1", *options, str(path)]
    process = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    if process.returncode:
        raise RuntimeError(f"exit code {process.returncode}: {' '.join(cmd)}\n{process.stderr[-1000:]}")
    lines = re.findall(r"^(?:s |c s exact arb frac ).*$", process.stdout, re.M)
    return lines, "[weight-scale]" in process.stdout


def value(lines, mode):
    total = [x for x in lines if x.startswith("c s exact")][0].split("frac ")[1]
    if mode == 1:
        return Q(total), 0
    real, imag = total.split(" + ")
    return Q(real), Q(imag[:-1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", help="path to the Ganak executable")
    parser.add_argument("--num", type=int, default=120)
    args = parser.parse_args()
    runs = scaled = 0
    with tempfile.TemporaryDirectory() as directory:
        for mode, name, n, rows, show, weights in cases(args.num):
            path = Path(directory) / (name + ".cnf")
            path.write_text(encode(n, rows, show, weights, mode))
            _, expected = oracle(n, rows, show, weights)
            for options in ROUTES:
                new, used = run(args.binary, mode, options + ["--weightscale", "1"], path)
                old, _ = run(args.binary, mode, options + ["--weightscale", "0"], path)
                if new != old or value(new, mode) != expected:
                    raise RuntimeError(f"{name}, mode {mode}, {options}: expected {expected}\n"
                                       f"scaled:   {new}\nunscaled: {old}\n{path.read_text()}")
                runs += 1
                scaled += used
    if not scaled:
        raise RuntimeError("no weights were scaled")
    print(f"Passed {runs} scaled against unscaled and brute-force counts, {scaled} with scaled weights.")


if __name__ == "__main__":
    main()
