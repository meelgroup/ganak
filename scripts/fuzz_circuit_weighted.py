#!/usr/bin/env python3
# Fuzz the weighted circuit counter (--mode 1 with --circuitwork) against
# normal weighted counting and, on small inputs, against enumeration.
# Usage: scripts/fuzz_circuit_weighted.py [--num N] [--ganak build/ganak] [-j 16]
#
# The inputs are those of fuzz_circuit.py: gate networks in several CNF
# encodings, ripple adders with word comparisons and parity systems, renamed,
# complemented and shuffled. A random share of the variables, gate outputs
# included, gets literal weights: pairs that sum to one, unrelated pairs,
# zeros and integers. Each input is counted once with the circuit counter,
# with a random budget so that some runs stop midway, and once without it.
# Up to 18 variables the count is also compared with the sum over all
# assignments, computed here.
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path
import random
import re
import subprocess

if __package__:
    from .fuzz_circuit import GENERATORS
    from .fuzz_direct import ordinary_search, scramble
else:
    from fuzz_circuit import GENERATORS
    from fuzz_direct import ordinary_search, scramble

COUNT = re.compile(r"^c s exact arb (?:frac|int) (-?\d+(?:/\d+)?)$", re.M)


def random_weights(rng, nv):
    """{variable: (weight of v, weight of -v)} as strings Ganak reads."""
    share = rng.choice([0.05, 0.2, 0.5, 1.0])
    weights = {}
    for v in range(1, nv + 1):
        if rng.random() >= share:
            continue
        kind = rng.random()
        if kind < 0.5:  # a probability and its complement
            d = rng.choice([2, 3, 4, 7, 10, 100])
            p = rng.randint(0 if rng.random() < 0.1 else 1, d)
            weights[v] = (f"{p}/{d}", f"{d - p}/{d}")
        elif kind < 0.8:  # unrelated literals
            weights[v] = tuple(f"{rng.randint(1, 9)}/{rng.choice([1, 2, 5, 8])}" for _ in range(2))
        elif kind < 0.9:
            weights[v] = (str(rng.randint(0, 3)), str(rng.randint(1, 3)))
        else:
            weights[v] = (rng.choice(["0.25", "0.5", "1.5", "0.125"]), rng.choice(["0.75", "1", "2"]))
    return weights


def enumerate_count(nv, rows, weights):
    w = [(Fraction(1), Fraction(1))] * (nv + 1)
    for v, (pos, neg) in weights.items():
        w[v] = (Fraction(neg), Fraction(pos))
    total = Fraction(0)
    masks = []  # a literal may repeat in a clause
    for row in rows:
        pos = neg = 0
        for l in row:
            if l > 0:
                pos |= 1 << (l - 1)
            else:
                neg |= 1 << (-l - 1)
        masks.append((pos, neg))
    full = (1 << nv) - 1
    for a in range(1 << nv):
        if all(a & pos or (a ^ full) & neg for pos, neg in masks):
            product = Fraction(1)
            for v in range(1, nv + 1):
                product *= w[v][a >> (v - 1) & 1]
            total += product
    return total


def solve(binary, options, path, timeout):
    cmd = [binary, "--mode", "1", *options, str(path)]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return None, ""
    matches = COUNT.findall(proc.stdout)
    if proc.returncode or len(matches) != 1:
        raise ValueError(f"exit {proc.returncode}, expected one exact count\n"
                         f"{proc.stdout[-500:]}{proc.stderr[-500:]}\n  {' '.join(cmd)}")
    return Fraction(matches[0]), proc.stdout


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--num", type=int, default=500)
    parser.add_argument("--ganak", default="build/ganak")
    parser.add_argument("--seed", type=int, default=random.randrange(1 << 30))
    parser.add_argument("-j", type=int, default=16)
    parser.add_argument("-t", type=float, default=30)
    args = parser.parse_args()
    directory = Path("fuzz-circuit-weighted-out")
    directory.mkdir(exist_ok=True)

    def one(seed):
        rng = random.Random(seed)
        nv, rows = scramble(rng, *rng.choice(GENERATORS)(rng), shuffle_literals=True)
        weights = random_weights(rng, nv)
        budget = rng.choice([300, 30000, 5000000, 500000000, 500000000])
        path = directory / f"circuit-weighted-{seed}.cnf"
        with path.open("w") as stream:
            print("p cnf", nv, len(rows), file=stream)
            print("c t wmc", file=stream)
            for v, (pos, neg) in sorted(weights.items()):
                print(f"c p weight {v} {pos} 0\nc p weight -{v} {neg} 0", file=stream)
            for row in rows:
                print(*row, 0, file=stream)
        common = ["--prob", "0", "--verb", "1"]
        candidate = common + ordinary_search(["--circuitwork"]) + ["--circuitwork", str(budget)]
        try:
            got, output = solve(args.ganak, candidate, path, args.t)
            ref, _ = solve(args.ganak, common + ordinary_search(), path, args.t)
            if got is not None and ref is not None and got != ref:
                raise ValueError(f"circuit returned {got}, normal count was {ref}")
            if got is not None and nv <= 18 and got != enumerate_count(nv, rows, weights):
                raise ValueError(f"circuit returned {got}, enumeration {enumerate_count(nv, rows, weights)}")
        except ValueError as error:
            print(f"seed {seed}: {error}\n  {args.ganak} --mode 1 {' '.join(candidate)} {path}", flush=True)
            return "failed", False, False
        path.unlink()
        route = re.search(r"\[circuit\].*", output)
        outcome = "timeout" if got is None or ref is None else "matched"
        if outcome == "timeout":
            print(f"seed {seed}: timeout (candidate={got is None}, reference={ref is None})", flush=True)
        return outcome, bool(route and "counted weighted" in route[0]), nv <= 18

    with ThreadPoolExecutor(args.j) as pool:
        results = list(pool.map(one, range(args.seed, args.seed + args.num)))
    outcomes = [r[0] for r in results]
    print(f"{args.num} runs, {sum(r[1] for r in results)} counted with weights by the circuit counter, "
          f"{sum(r[2] for r in results)} also enumerated, {outcomes.count('matched')} matched, "
          f"{outcomes.count('timeout')} timeouts, {outcomes.count('failed')} failures (base seed {args.seed})")
    raise SystemExit(int("failed" in outcomes))


if __name__ == "__main__":
    main()
