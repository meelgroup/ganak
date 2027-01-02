#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""The table sweeps of residual components under --unicert (try_sweep in src/counter.cpp, the proof in
src/unicert_compiler.cpp, do_swept_cert): they run as without --unicert, and each component that they count, or find
UNSAT, is proven from the states of a frontier sweep.

Usage: unicert_sweeps.py GANAK CHECKERS_DIR CASES SEED

Random CNFs, projected and not, with components that the sweeps count: the count with --unicert has to be the one without,
the checker has to say PROVEN with it, also when --unicertsweep makes the search count some of them, and a damaged
certificate must not prove another count. In the end, sweeps must have been proven, and some must have been UNSAT."""
import collections
import os
import random
import re
import subprocess
import sys
import tempfile

GANAK, CHECKERS, CASES, SEED = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
SKIP = 77
rnd = random.Random(SEED)
stats = collections.Counter()


def run(*args):
    p = subprocess.run(args, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def count(out):
    m = re.search(r"^c s exact arb int (\d+)", out, re.M)
    return int(m[1]) if m else None


def die(msg, out=""):
    sys.exit(f"FAILED: {msg}\n{out[-3000:]}\n{open('f.cnf').read()[:4000]}")


def random_cnf():
    n = rnd.randint(20, 66)
    m = int(n * rnd.uniform(2.0, 4.0))
    cls = []
    if rnd.random() < 0.3:
        # clauses on shared scopes along a band: many clauses per component, for the grouped sweep
        width = rnd.randint(2, 5)
        for start in range(0, n - width + 1, rnd.randint(1, width)):
            scope = list(range(start + 1, start + width + 1))
            for _ in range(rnd.randint(1, 2 ** width - 1)):
                cls.append([v * rnd.choice([1, -1]) for v in scope])
        m = 0
    for _ in range(m):
        k = rnd.choice([2, 3, 3, 3, 3, 4])
        cls.append([v * rnd.choice([1, -1]) for v in rnd.sample(range(1, n + 1), k)])
    proj = None
    if rnd.random() < 0.4:
        proj = sorted(rnd.sample(range(1, n + 1), rnd.randint(3 * n // 4, n - 1)))
    with open("f.cnf", "w") as f:
        f.write(f"p cnf {n} {len(cls)}\n")
        if proj is not None:
            f.write("c p show " + " ".join(map(str, proj)) + " 0\n")
        for c in cls:
            f.write(" ".join(map(str, c)) + " 0\n")
    return proj is not None


def proven(cert):
    with open(cert) as f:
        library = f.readline().split()
    rc, out = run(os.path.join(CHECKERS, "check-" + library[1]), cert, "f.cnf")
    if not out.startswith("PROVEN " if rc == 0 else "REJECTED "):
        die(f"check-{library[1]}, exit {rc}", out)
    return int(out.split()[1]) if rc == 0 else None


def damage(lines, want):
    """Lines that the sweeps wrote (split, imply, learn): one number more, or the line left out"""
    picks = [i for i, x in enumerate(lines) if re.search(r":= (split|imply|learn) ", x)]
    for i in rnd.sample(picks, min(6, len(picks))):
        nums = list(re.finditer(r"-?\d+", lines[i]))
        k = rnd.choice(nums[1:]) if len(nums) > 1 else nums[0]
        changed = lines[i][:k.start()] + str(int(k[0]) + rnd.choice([1, -1, 2])) + lines[i][k.end():]
        for bad in ([changed], []):
            with open("bad", "w") as f:
                f.write("\n".join(lines[:i] + bad + lines[i + 1:]) + "\n")
            got = proven("bad")
            if got not in (None, want):
                die(f"a damaged certificate proves {got}, there are {want}: line {i} {'changed' if bad else 'left out'}")
            stats["damaged and rejected"] += got is None
            stats["damaged, still the count"] += got is not None


def main():
    if not os.path.exists(os.path.join(CHECKERS, "check-arjun")):
        print("SKIPPED: no check-arjun")
        sys.exit(SKIP)
    with tempfile.TemporaryDirectory() as d:
        os.chdir(d)
        for case in range(CASES):
            projected = random_cnf()
            arjun = rnd.choice(["0", "1"])
            rc, out = run(GANAK, "--arjun", arjun, "f.cnf")
            want = count(out)
            if rc != 0 or want is None:
                die(f"no count, exit {rc}", out)
            for states in ("16777216", str(rnd.choice([30, 200, 1000]))):
                rc, out = run(GANAK, "--arjun", arjun, "--unicert", "cert", "--unicertsweep", states, "--unicertstrict", "1", "f.cnf")
                if rc != 0 or count(out) != want:
                    die(f"case {case}: --unicert --unicertsweep {states} counts {count(out)}, without {want}", out)
                if "certificate none" in out:
                    stats["route without a proof"] += 1
                    continue
                got = proven("cert")
                if got != want:
                    die(f"case {case}: the checker proves {got}, there are {want}", out)
                g = re.search(r"grouped residual attempts \d+ finished (\d+)", out)
                stats["grouped sweeps"] += int(g[1]) if g else 0
                m = re.search(r"unicert proven (\d+), counted by the search instead (\d+)", out)
                u = re.search(r"UNSAT components (\d+), UNSAT branches (\d+) \(one side (\d+), both (\d+), cache hits (\d+)\)", out)
                if m:
                    stats["sweeps proven"] += int(m[1])
                    stats["sweeps counted by the search"] += int(m[2])
                    stats["UNSAT sweeps"] += int(u[1])
                    stats["UNSAT branches"] += int(u[2])
                    stats["one side UNSAT"] += int(u[3])
                    stats["both sides UNSAT"] += int(u[4])
                    stats["UNSAT cache hits"] += int(u[5])
                    stats["projected with sweeps" if projected else "unprojected with sweeps"] += int(m[1]) > 0
                with open("cert") as f:
                    lines = f.read().splitlines()
                if m and int(m[1]) > 0 and states == "16777216":
                    damage(lines, want)
                os.remove("cert")
        os.chdir("/")
    print(f"{CASES} CNFs OK, {dict(stats)}")
    for k in ["sweeps proven", "sweeps counted by the search", "UNSAT sweeps", "UNSAT branches", "one side UNSAT", "projected with sweeps",
              "unprojected with sweeps", "damaged and rejected"]:
        if not stats[k]:
            sys.exit(f"FAILED: no {k}: the CNFs do not test what they are for")


main()
