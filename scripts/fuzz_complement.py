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
# The cover that the route writes (--complementcert) is checked the same way,
# on the CNF after Arjun that the route writes next to it: its cubes must be
# exactly the assignments of the support with no extension. Some runs keep the
# show set (no support search), some run Arjun's puura with and without its
# cover-drop before the route.
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import random
import re
import subprocess


def tables(nv):
    """full, var: bit a of var[v] says that v is true in assignment a."""
    size = 1 << nv
    full = (1 << size) - 1
    var = [0] * (nv + 1)
    for v in range(1, nv + 1):
        block = 1 << (v - 1)
        pattern = ((1 << block) - 1) << block
        reps = size // (2 * block)
        var[v] = sum(pattern << (2 * block * i) for i in range(reps)) if reps < 64 else \
            int(("1" * block + "0" * block) * reps, 2)
    return full, var


def projection(nv, clauses, show):
    """The assignments to `show` with an extension to a model, as a set of
    assignments in which every other variable is false."""
    full, var = tables(nv)
    lit = lambda l: var[l] if l > 0 else full ^ var[-l]
    models = full
    for c in clauses:
        m = 0
        for l in c:
            m |= lit(l)
        models &= m
    shown = set(show)
    for v in range(1, nv + 1):
        if v not in shown:  # exists v: fold the v = 1 half onto the v = 0 half
            models = (models | (models >> (1 << (v - 1)))) & (full ^ var[v])
    return models


def brute(nv, clauses, show):
    """Number of assignments to `show` with an extension to a model."""
    return bin(projection(nv, clauses, show)).count("1")


def check_cover(path, want):
    """The file of --complementcert against brute force, on the CNF after
    Arjun that the route wrote next to it: exactly the assignments of the
    support with all common literals and one whole cube have no extension, and
    Arjun's multiplier times their number is the count of the input."""
    nv, clauses = 0, []
    for line in open(str(path) + ".cnf"):
        if line.startswith("p cnf"):
            nv = int(line.split()[2])
        elif line[0] != "c":
            clauses.append([int(x) for x in line.split()[:-1]])
    support, common, cubes, multiplier = None, None, [], None
    for line in open(path):
        t = line.split()
        if t[0] == "c":
            continue
        if t[0] == "multiplier":
            multiplier = int(t[1])
        elif t[0] == "support":
            support = [int(x) for x in t[1:-1]]
        elif t[0] == "common":
            common = [int(x) for x in t[1:-1]]
        else:
            cubes.append([int(x) for x in t[:-1]])
    full, var = tables(nv)
    lit = lambda l: var[l] if l > 0 else full ^ var[-l]
    inside = full
    for v in range(1, nv + 1):
        if v not in support:
            inside &= full ^ var[v]
    rejected = 0
    for cube in cubes:
        m = full
        for l in cube:
            m &= lit(l)
        rejected |= m
    for l in common:
        rejected &= lit(l)
    if projection(nv, clauses, support) != inside & ~rejected:
        return "the cubes are not the assignments of the support with no extension"
    if bin(inside & ~rejected).count("1") * multiplier != want:
        return "multiplier and support do not give the count of the show set"
    return ""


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
        cert = directory / f"complement-{seed}.cover"
        cert.unlink(missing_ok=True)
        work = rng.choice([200, 3000, 100000, 4000000000, 4000000000, 4000000000])
        # The other root counters would answer first on inputs this small.
        others = [a for o in ("--finitework", "--circuitwork", "--pricedwork", "--relationwork", "--composework",
                              "--coveragework", "--labelwork", "--controlwork", "--elimwork", "--hammingwork",
                              "--thresholdwork", "--projectwork") for a in (o, "0")]
        cmd = [args.ganak, "--mode", "0", "--prob", "0", "--verb", "2", "--seed", str(rng.randrange(100)),
               *others, "--complementwork", str(work), "--complementcert", str(cert), str(path)]
        cmd[1:1] = ["--complementsamples", str(rng.choice([1, 4, 16, 64, 64]))]  # 64: most small inputs are enumerated
        if rng.random() < 0.3:  # keep the show set: the route has to hide defined shown variables itself
            cmd[1:1] = ["--skipdupminvars", "1"]
        if rng.random() < 0.4:  # the route after puura, with or without Arjun's cover-drop before it
            cmd[1:1] = ["--arjunsamplcutoff", "0"] + (["--coverdrop", "0"] if rng.random() < 0.5 else [])
        want = brute(nv, cls, show)
        try:
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=args.t)
        except subprocess.TimeoutExpired:
            print(f"seed {seed}: timeout\n  {' '.join(cmd)}", flush=True)
            return "timeout", ""
        got = re.findall(r"^c s exact arb int (\d+)$", proc.stdout, re.M)
        route = re.search(r"\[complement\] (counted|cover|declined)[^|\n]*", proc.stdout)
        hid = "defined visible variables hidden" in proc.stdout
        if proc.returncode or len(got) != 1 or int(got[0]) != want:
            print(f"seed {seed}: exit {proc.returncode}, got {got}, brute force {want}, route {route and route[0]}\n"
                  f"  {' '.join(cmd)}", flush=True)
            return "failed", ""
        if route and route[1] != "declined":
            wrong = check_cover(cert, want)
            if wrong:
                print(f"seed {seed}: {wrong}\n  {' '.join(cmd)}", flush=True)
                return "failed", ""
            cert.unlink()
            Path(str(cert) + ".cnf").unlink()
        path.unlink()
        return "matched", (route[1] if route else "not tried") + (" hid" if hid else "")

    with ThreadPoolExecutor(args.j) as pool:
        results = list(pool.map(one, range(args.seed, args.seed + args.num)))
    outcomes = [r[0] for r in results]
    hidden = sum(r[1].endswith(" hid") for r in results)
    kinds = [r[1].removesuffix(" hid") for r in results]
    print(f"{args.num} runs, {kinds.count('counted')} counted by the route, {kinds.count('cover')} through a cover, "
          f"{kinds.count('declined')} declined, {kinds.count('not tried')} not tried, "
          f"{hidden} hid defined shown variables, "
          f"{outcomes.count('matched')} matched, {outcomes.count('timeout')} timeouts, "
          f"{outcomes.count('failed')} failures (base seed {args.seed})")
    raise SystemExit(int("failed" in outcomes or "timeout" in outcomes))


if __name__ == "__main__":
    main()
