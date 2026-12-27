#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Fuzz the projected polarity counter (src/direct_count/polarity/).

Random projected CNFs in which each hidden variable is forced one way only
(monotone gates, gates defined both ways, forced gate outputs, unary counters,
decision-diagram encodings of pseudo-Boolean constraints), mixed with clauses
that break the shape, and plain random CNFs
with few hidden variables. Every count is compared
with brute force over all assignments and with ganak --polaritywork 0.
Each case is also run with the long attempt forced after the first decision
of the search, and with the search starting again after a failed long attempt.
Failures are written to fuzz-polarity-out/. scripts/polarity_driver.cpp fuzzes
the node collection and the slicing.
"""
import argparse
import itertools
import os
import random
import subprocess
import sys


def gates(rng, nx, first, count, sign):
    """Hidden variables first..first+count-1, each forced by clauses over earlier ones."""
    clauses = []
    for i in range(count):
        y = first + i
        own = []
        for _ in range(rng.randint(0, 3)):
            c = [sign * y]
            for _ in range(rng.randint(0, 3)):
                if i and rng.random() < 0.5:
                    c.append(-sign * (first + rng.randrange(i)))
                else:
                    c.append(rng.choice([-1, 1]) * rng.randint(1, nx))
            own.append(c)
        clauses += own
        if len(own) == 1 and rng.random() < 0.4:
            # An and gate, both ways (sometimes one input short).
            for l in own[0][1:][rng.random() < 0.1:]:
                clauses.append([-sign * y, -l])
        elif rng.random() < 0.3:
            # The other direction of the gate: y implies one literal of the body
            # of each forcing clause (sometimes of all but one: not covered).
            c = [-sign * y]
            if own and rng.random() < 0.1:
                own = own[1:]
            for d in own:
                if len(d) > 1:
                    c.append(-rng.choice(d[1:]))
            if rng.random() < 0.2:
                c.append(rng.choice([-1, 1]) * rng.randint(1, nx))
            if len(c) > 1:
                clauses.append(c)
    for _ in range(rng.choice([0, 0, 1, 2])):
        # Two gate outputs of the forced sign: fine if both gates are defined both ways.
        c = [sign * (first + rng.randrange(count)) for _ in range(2)]
        if rng.random() < 0.3:
            c.append(rng.choice([-1, 1]) * rng.randint(1, nx))
        clauses.append(c)
    if rng.random() < 0.15:
        # A forced gate output, as under a sorter.
        clauses.append([rng.choice([-1, 1]) * (first + rng.randrange(count))])
    for _ in range(rng.randint(1, 4)):
        c = [-sign * (first + rng.randrange(count)) for _ in range(rng.randint(1, 2))]
        for _ in range(rng.randint(0, 2)):
            c.append(rng.choice([-1, 1]) * rng.randint(1, nx))
        clauses.append(c)
    return clauses


def diagram(rng, nx, first):
    """sum w_i x_i >= bound, as a decision diagram: node -> (x | lower child), node -> child."""
    xs = rng.sample(range(1, nx + 1), rng.randint(1, nx))
    w = [rng.randint(1, 6) for _ in xs]
    bound = rng.randint(0, sum(w) + 1)
    lits = [x * rng.choice([-1, 1]) for x in xs]
    node = {}
    clauses = []
    nxt = [first]

    def build(i, need):
        rest = sum(w[i:])
        if need <= 0:
            return "T"
        if need > rest:
            return "F"
        if (i, need) not in node:
            y = nxt[0]
            nxt[0] += 1
            node[(i, need)] = y
            hi, lo = build(i + 1, need - w[i]), build(i + 1, need)
            # y -> (lit & hi) | lo, which is (lit | lo) & (hi | lo); hi follows from lo here.
            for a, b in ((lits[i], lo), (hi, None)):
                c = [-y]
                skip = False
                for t in (a, b):
                    if t is None or t == "F":
                        continue
                    if t == "T":
                        skip = True
                    else:
                        c.append(t)
                if not skip:
                    clauses.append(c)
        return node[(i, need)]

    root = build(0, bound)
    if root == "F":
        clauses.append([-first, ])
        clauses.append([first])
        nxt[0] = max(nxt[0], first + 1)
    elif root != "T":
        clauses.append([root])
    return clauses, nxt[0] - first


def counter(rng, nx, first):
    """At most / at least k of some literals, by a sequential unary counter forced upwards."""
    xs = rng.sample(range(1, nx + 1), rng.randint(1, min(nx, 6)))
    lits = [x * rng.choice([-1, 1]) for x in xs]
    k = rng.randint(1, len(xs))
    # s[i][j]: at least j+1 of the first i+1 literals.
    var = {}
    nxt = first
    for i in range(len(xs)):
        for j in range(min(i + 1, k)):
            var[(i, j)] = nxt
            nxt += 1
    clauses = []
    for i in range(len(xs)):
        for j in range(min(i + 1, k)):
            if j == 0:
                clauses.append([-lits[i], var[(i, 0)]])
            elif (i - 1, j - 1) in var:
                clauses.append([-lits[i], -var[(i - 1, j - 1)], var[(i, j)]])
            if (i - 1, j) in var:
                clauses.append([-var[(i - 1, j)], var[(i, j)]])
    last = len(xs) - 1
    if (last, k - 1) in var:
        clauses.append([-var[(last, k - 1)]])  # fewer than k
    return clauses, nxt - first


def plain(rng):
    """Any small CNF with few hidden variables: often the shape by chance."""
    n = rng.randint(2, 10)
    hidden = rng.randint(1, min(4, n - 1))
    clauses = [[rng.choice([-1, 1]) * v for v in rng.sample(range(1, n + 1), rng.randint(1, min(4, n)))]
               for _ in range(rng.randint(1, 3 * n))]
    return n, sorted(rng.sample(range(1, n + 1), n - hidden)), clauses


def generate(rng):
    if rng.random() < 0.3:
        return plain(rng)
    nx = rng.randint(1, 7)
    clauses = []
    n = nx
    for _ in range(rng.randint(1, 4)):
        kind = rng.random()
        if n - nx > 5:
            break
        if kind < 0.4:
            count = rng.randint(1, 4)
            clauses += gates(rng, nx, n + 1, count, rng.choice([-1, 1]))
        elif kind < 0.7:
            cls, count = diagram(rng, nx, n + 1)
            if count > 6:
                continue
            clauses += cls
        else:
            cls, count = counter(rng, nx, n + 1)
            if count > 6:
                continue
            clauses += cls
        n += count
    for _ in range(rng.randint(0, 3)):
        clauses.append([rng.choice([-1, 1]) * rng.randint(1, nx) for _ in range(rng.randint(1, 3))])
    if rng.random() < 0.15 and n > nx:  # outside the shape: must fall back
        for _ in range(rng.randint(1, 3)):
            clauses.append([rng.choice([-1, 1]) * rng.randint(1, n) for _ in range(rng.randint(2, 3))])
    if rng.random() < 0.1:
        clauses.append([1, -1])
    # Rename the variables so that hidden and visible ones interleave.
    perm = list(range(1, n + 1))
    rng.shuffle(perm)
    ren = lambda l: (1 if l > 0 else -1) * perm[abs(l) - 1]
    clauses = [[ren(l) for l in c] for c in clauses]
    rng.shuffle(clauses)
    show = sorted(perm[:nx])
    return n, show, clauses


def brute(n, show, clauses):
    hidden = [v for v in range(1, n + 1) if v not in set(show)]
    total = 0
    val = [False] * (n + 1)
    for xs in itertools.product([False, True], repeat=len(show)):
        for v, b in zip(show, xs):
            val[v] = b
        for hs in itertools.product([False, True], repeat=len(hidden)):
            for v, b in zip(hidden, hs):
                val[v] = b
            if all(any(val[l] if l > 0 else not val[-l] for l in c) for c in clauses):
                total += 1
                break
    return total


sliced = 0


def run(binary, path, extra):
    out = subprocess.run([binary, "--verb", "1", "--circuitwork", "0"] + extra + [path], capture_output=True, text=True, timeout=120).stdout
    count, used = None, False
    for line in out.splitlines():
        if line.startswith("c s exact arb int"):
            count = int(line.split()[-1])
        if "[polarity] counted" in line:
            used = True
            if " slices " in line and int(line.split(" slices ")[1].split()[0]):
                global sliced
                sliced += 1
    return count, used


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--num", type=int, default=500)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--ganak", default="build/ganak")
    args = ap.parse_args()
    os.makedirs("fuzz-polarity-out", exist_ok=True)
    bad = fired = later = 0
    for it in range(args.num):
        rng = random.Random(args.seed * 1000003 + it)
        n, show, clauses = generate(rng)
        path = f"fuzz-polarity-out/case-{args.seed}-{it}.cnf"
        with open(path, "w") as f:
            f.write(f"p cnf {n} {len(clauses)}\nc t pmc\nc p show {' '.join(map(str, show))} 0\n")
            for c in clauses:
                f.write(" ".join(map(str, c)) + " 0\n")
        want = brute(n, show, clauses)
        got, used = run(args.ganak, path, [])
        ref, _ = run(args.ganak, path, ["--polaritywork", "0"])
        # The long attempt after the first decision of the search, and the search starting again after it.
        late, late_used = run(args.ganak, path, ["--polaritywork", "1", "--polaritydec", "1"])
        again, _ = run(args.ganak, path, ["--polaritywork", "1", "--polaritydec", "1", "--polaritylaterwork", "2"])
        fired += used
        later += late_used
        if got != want or ref != want or late != want or again != want:
            bad += 1
            print(f"MISMATCH {path}: brute {want} polarity {got} (used {used}) search {ref} later {late} again {again}")
        else:
            os.remove(path)
    print(f"{args.num} cases, {fired} counted by the polarity counter, {later} by its long attempt, {sliced} runs with slices, {bad} mismatches")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
