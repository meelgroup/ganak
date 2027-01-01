#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Fuzz the complement route (--complementwork) against brute force.
# Usage: scripts/fuzz_complement.py [--num N] [--ganak build/ganak] [-j 16]
#
# Generators build small projected CNFs: gate networks whose inputs are shown
# and whose gates are hidden, with a few constraints (so that most shown
# assignments extend and every hidden variable is a function of the shown
# ones), the same with free hidden inputs or shown gates, one-sided gate
# encodings, and plain random clauses. Variables are renamed and complemented,
# clauses and literals shuffled. The count is compared with an enumeration of
# all assignments; the work limit is random, so that some runs stop midway.
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import random
import re
import subprocess


def brute(nv, clauses, show):
    """Number of assignments to `show` with an extension to a model."""
    size = 1 << nv
    full = (1 << size) - 1
    var = [0] * (nv + 1)  # bit a of var[v]: v is true in assignment a
    for v in range(1, nv + 1):
        block = 1 << (v - 1)
        pattern = ((1 << block) - 1) << block
        reps = size // (2 * block)
        var[v] = sum(pattern << (2 * block * i) for i in range(reps)) if reps < 64 else \
            int(("1" * block + "0" * block) * reps, 2)
    models = full
    for c in clauses:
        m = 0
        for l in c:
            m |= var[l] if l > 0 else full ^ var[-l]
        models &= m
    shown = set(show)
    for v in range(1, nv + 1):
        if v not in shown:  # exists v: fold the v = 1 half onto the v = 0 half
            models = (models | (models >> (1 << (v - 1)))) & (full ^ var[v])
    return bin(models).count("1")


def gate(rng, cls, out, ins, one_sided):
    kind = rng.choice(["and", "or", "xor", "ite"])
    a = [rng.choice([-1, 1]) * v for v in ins]
    if kind == "and" or kind == "or":
        s = 1 if kind == "and" else -1
        o = s * out
        rows = [[-o, s * x] for x in a] + [[o] + [-s * x for x in a]]
        if one_sided:
            rows = rows[:-1] if rng.random() < 0.5 else rows[-1:]
    elif kind == "xor" or len(a) < 3:
        x, y = a[0], a[1]
        rows = [[-out, x, y], [-out, -x, -y], [out, -x, y], [out, x, -y]]
        if one_sided:
            rows = rows[:2]
    else:
        c, x, y = a[:3]
        rows = [[-c, -x, out], [-c, x, -out], [c, -y, out], [c, y, -out]]
        if one_sided:
            rows = rows[::2]
    cls += rows


def gen_network(rng):
    nin, ngates = rng.randint(2, 9), rng.randint(1, 9)
    one_sided = rng.random() < 0.15
    signals = list(range(1, nin + 1))
    cls = []
    for g in range(ngates):
        out = nin + g + 1
        gate(rng, cls, out, rng.sample(signals, min(len(signals), rng.randint(2, 3))), one_sided)
        signals.append(out)
    for _ in range(rng.choice([0, 1, 1, 2, 3, 5])):
        cls.append([rng.choice([-1, 1]) * v for v in rng.sample(signals, min(len(signals), rng.randint(1, 4)))])
    show = set(range(1, nin + 1))
    for _ in range(rng.choice([0, 0, 0, 1, 2])):  # a hidden input, or a shown gate
        v = rng.choice(signals)
        show ^= {v}
    return nin + ngates, cls, show


def gen_random(rng):
    nv = rng.randint(3, 16)
    cls = [[rng.choice([-1, 1]) * v for v in rng.sample(range(1, nv + 1), min(nv, rng.randint(1, 4)))]
           for _ in range(rng.randint(0, 2 * nv))]
    return nv, cls, set(rng.sample(range(1, nv + 1), rng.randint(1, nv - 1)))


def generate(rng):
    nv, cls, show = rng.choice([gen_network, gen_network, gen_network, gen_random])(rng)
    nv += rng.randint(0, 2)  # variables in no clause
    if rng.random() < 0.3:
        show |= {nv}
    perm = list(range(1, nv + 1))
    rng.shuffle(perm)
    sign = [rng.choice([-1, 1]) for _ in range(nv + 1)]
    cls = [[(1 if l > 0 else -1) * sign[abs(l)] * perm[abs(l) - 1] for l in c] for c in cls]
    for c in cls:
        rng.shuffle(c)
    rng.shuffle(cls)
    show = sorted(perm[v - 1] for v in show)
    if not show or len(show) == nv:
        show = [1] if nv > 1 else show
    return nv, cls, show


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--num", type=int, default=500)
    parser.add_argument("--ganak", default="build/ganak")
    parser.add_argument("--seed", type=int, default=random.randrange(1 << 30))
    parser.add_argument("-j", type=int, default=16)
    parser.add_argument("-t", type=float, default=60)
    args = parser.parse_args()
    directory = Path("fuzz-complement-out")
    directory.mkdir(exist_ok=True)

    def one(seed):
        rng = random.Random(seed)
        nv, cls, show = generate(rng)
        path = directory / f"complement-{seed}.cnf"
        with path.open("w") as stream:
            print("p cnf", nv, len(cls), file=stream)
            print("c p show", *show, 0, file=stream)
            for c in cls:
                print(*c, 0, file=stream)
        work = rng.choice([200, 3000, 100000, 20000000000, 20000000000, 20000000000])
        # The other root counters would answer first on inputs this small.
        others = [a for o in ("--finitework", "--circuitwork", "--pricedwork", "--relationwork", "--composework",
                              "--coveragework", "--labelwork", "--controlwork", "--elimwork", "--hammingwork",
                              "--thresholdwork", "--projectwork") for a in (o, "0")]
        cmd = [args.ganak, "--mode", "0", "--prob", "0", "--verb", "2", "--seed", str(rng.randrange(100)),
               *others, "--complementwork", str(work), str(path)]
        want = brute(nv, cls, show)
        try:
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=args.t)
        except subprocess.TimeoutExpired:
            print(f"seed {seed}: timeout\n  {' '.join(cmd)}", flush=True)
            return "timeout", ""
        got = re.findall(r"^c s exact arb int (\d+)$", proc.stdout, re.M)
        route = re.search(r"\[complement\] (counted|cover|declined)[^|\n]*", proc.stdout)
        if proc.returncode or len(got) != 1 or int(got[0]) != want:
            print(f"seed {seed}: exit {proc.returncode}, got {got}, brute force {want}, route {route and route[0]}\n"
                  f"  {' '.join(cmd)}", flush=True)
            return "failed", ""
        path.unlink()
        return "matched", route[1] if route else "not tried"

    with ThreadPoolExecutor(args.j) as pool:
        results = list(pool.map(one, range(args.seed, args.seed + args.num)))
    outcomes = [r[0] for r in results]
    kinds = [r[1] for r in results]
    print(f"{args.num} runs, {kinds.count('counted')} counted by the route, {kinds.count('cover')} through a cover, "
          f"{kinds.count('declined')} declined, {kinds.count('not tried')} not tried, "
          f"{outcomes.count('matched')} matched, {outcomes.count('timeout')} timeouts, "
          f"{outcomes.count('failed')} failures (base seed {args.seed})")
    raise SystemExit(int("failed" in outcomes or "timeout" in outcomes))


if __name__ == "__main__":
    main()
