#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Fuzz the weighted selector-cover counter (--coverwork, --mode 1) against normal counting.

Random blocks of private variables offer optional selectors to shared rows
(the shape of k-term DNF learning): equal or unequal blocks, repeated rows,
decimal weights on selectors and private variables, then renaming, negation
(with the two weights swapped), shuffling, and mutations that must make the
counter decline or still agree.
Usage: scripts/fuzz_cover.py [--num N] [--ganak build/ganak] [-j 8]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import random
import re
import subprocess


def block_shape(rng, rows, paired):
    """Private clauses and, per row, the guard clauses of the block's selector."""
    if paired:  # two "absent" bits per attribute, at least one set
        attrs = rng.randint(2, 4)
        priv = 2 * attrs
        local = [[2 * i + 1, 2 * i + 2] for i in range(attrs)]
        for _ in range(rng.randint(0, 3)):  # negative examples
            local.append([-(2 * i + 1 + rng.randrange(2)) for i in range(attrs)])
        guards = []
        for _ in range(rows):
            guards.append([[2 * i + 1 + rng.randrange(2)] for i in range(attrs)] if rng.random() < 0.9 else [])
    else:
        priv = rng.randint(1, 6)
        lit = lambda: rng.choice([-1, 1]) * rng.randint(1, priv)
        local = [[lit() for _ in range(rng.randint(1, 3))] for _ in range(rng.randint(0, 4))]
        guards = [[[lit() for _ in range(rng.randint(1, 2))] for _ in range(rng.randint(2, 3))]
                  if rng.random() < 0.8 else [] for _ in range(rows)]
    for r in range(1, rows):
        if rng.random() < 0.2:
            guards[r] = [list(c) for c in guards[r - 1]]
    return priv, local, guards


def generate(rng):
    blocks, rows = rng.randint(2, 6), rng.randint(2, 9)
    paired, equal = rng.random() < 0.6, rng.random() < 0.6
    common = block_shape(rng, rows, paired)
    n, clauses, row = 0, [], [[] for _ in range(rows)]
    for _ in range(blocks):
        priv, local, guards = common if equal else block_shape(rng, rows, paired)
        shift = lambda l, base=n: l + base if l > 0 else l - base
        n += priv
        clauses += [[shift(l) for l in c] for c in local]
        for r, g in enumerate(guards):
            if not g:
                continue
            n += 1
            row[r].append(n)
            clauses += [[shift(l) for l in c] + [-n] for c in g]
    clauses += [r for r in row if r]
    n += rng.randint(0, 2)
    weights = {}
    share = rng.choice([0, 0.05, 0.2, 1])
    for v in range(1, n + 1):
        if rng.random() < share:
            if rng.random() < 0.7:
                a = rng.randint(1, 99999999)
                weights[v] = (f"0.{a:08d}", f"0.{100000000 - a:08d}")
            else:
                weights[v] = (rng.choice(["0.5", "2", "0.375", "0.125", "3"]), rng.choice(["0.5", "1", "0.75", "1.5"]))
    for _ in range(rng.choice([0, 0, 0, 1, 2])):  # mutations
        kind = rng.randrange(4)
        if kind == 0 and clauses:
            del clauses[rng.randrange(len(clauses))]
        elif kind == 1:
            clauses.append([rng.choice([-1, 1]) * rng.randint(1, n) for _ in range(rng.randint(1, 3))])
        elif kind == 2 and clauses:
            c = clauses[rng.randrange(len(clauses))]
            c[rng.randrange(len(c))] *= -1
        elif clauses:
            clauses.append(list(rng.choice(clauses)))
    perm = list(range(1, n + 1))
    rng.shuffle(perm)
    sign = [rng.choice([-1, 1]) for _ in range(n + 1)]
    clauses = [[(1 if l > 0 else -1) * sign[abs(l)] * perm[abs(l) - 1] for l in c] for c in clauses]
    for c in clauses:
        rng.shuffle(c)
    rng.shuffle(clauses)
    renamed = {}
    for v, (pos, neg) in weights.items():
        renamed[perm[v - 1]] = (pos, neg) if sign[v] > 0 else (neg, pos)
    return n, clauses, renamed


def solve(binary, options, path, timeout):
    cmd = [binary, "--mode", "1", "--prob", "0", "--verb", "1", *options, str(path)]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return None, ""
    found = re.findall(r"^c s exact arb \w+ (\S+)$", proc.stdout, re.M)
    if proc.returncode or len(found) != 1:
        raise ValueError(f"exit {proc.returncode}, expected one exact count\n{proc.stdout[-400:]}{proc.stderr[-400:]}")
    sat = re.findall(r"^s (\w+)$", proc.stdout, re.M)
    return (found[0], sat[0] if sat else ""), proc.stdout


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--num", type=int, default=500)
    parser.add_argument("--ganak", default="build/ganak")
    parser.add_argument("--seed", type=int, default=random.randrange(1 << 30))
    parser.add_argument("-j", type=int, default=8)
    parser.add_argument("-t", type=float, default=60)
    args = parser.parse_args()
    directory = Path("fuzz-cover-out")
    directory.mkdir(exist_ok=True)

    def one(seed):
        n, clauses, weights = generate(random.Random(seed))
        path = directory / f"cover-{seed}.cnf"
        with path.open("w") as out:
            print("p cnf", n, len(clauses), file=out)
            print("c t wmc", file=out)
            for v, (pos, neg) in sorted(weights.items()):
                print(f"c p weight {v} {pos} 0\nc p weight {-v} {neg} 0", file=out)
            for c in clauses:
                print(*c, 0, file=out)
        try:
            got, output = solve(args.ganak, ["--pricedwork", "0"], path, args.t)
            ref, _ = solve(args.ganak, ["--pricedwork", "0", "--coverwork", "0"], path, args.t)
            if got is not None and ref is not None and got != ref:
                raise ValueError(f"cover route returned {got}, normal count was {ref}")
        except ValueError as error:
            print(f"seed {seed}: {error}\n  {path}", flush=True)
            return "failed", False
        path.unlink()
        if got is None or ref is None:
            print(f"seed {seed}: timeout (candidate={got is None}, reference={ref is None})", flush=True)
            return "timeout", False
        return "matched", "[cover] counted" in output

    with ThreadPoolExecutor(args.j) as pool:
        results = list(pool.map(one, range(args.seed, args.seed + args.num)))
    outcomes = [r[0] for r in results]
    print(f"{args.num} runs, {sum(r[1] for r in results)} counted by the cover route, "
          f"{outcomes.count('matched')} matched, {outcomes.count('timeout')} timeouts, "
          f"{outcomes.count('failed')} failures (base seed {args.seed})")
    raise SystemExit(int("failed" in outcomes))


if __name__ == "__main__":
    main()
