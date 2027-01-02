#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Proofs of the counts of the polarity counter with the libraries horn and layers (--unicert --unicerthorn 1,
src/proof/horn_cert.cpp).

Usage: unicert_layers.py GANAK CHECKERS_DIR CASES SEED

CHECKERS_DIR is .lake/build/bin of a checkout of github.com/chris-ai1/model-counting-proof-language that has
theories/Layers/layers.lib, built with: lake build check-layers (or lake build check). Both libraries are proven in Lean
(model-counting-proof-language #7 and #9), so with 'check-layers' the checker has to say PROVEN; without it, the test falls
back to the unproven 'check', which says ACCEPTED. Some CNFs with known counts, then the random CNFs of
scripts/fuzz_polarity.py (hidden variables that clauses force one way only, also outside of that shape), then larger ones:
the count without --unicert and with it has to be the same, that of brute force where the CNF is small, and the checker has
to prove (or accept) the certificate with that count. A certificate with one number changed is never accepted with another count."""
import collections
import os
import random
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
import fuzz_polarity  # noqa: E402

GANAK, CHECKERS, CASES, SEED = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
REPO = os.path.normpath(os.path.join(CHECKERS, "..", "..", ".."))
SKIP = 77
rnd = random.Random(SEED)
stats = collections.Counter()


def run(*args, cwd=None):
    p = subprocess.run(args, capture_output=True, text=True, cwd=cwd)
    return p.returncode, p.stdout + p.stderr


def checker_name():
    """The sealed, proven checker if it is built, else the unproven generic one"""
    return "check-layers" if os.path.exists(os.path.join(CHECKERS, "check-layers")) else "check"


def verdict():
    return "PROVEN" if checker_name() == "check-layers" else "ACCEPTED"


def checker(cert, cnf):
    # It reads the libraries from 'theories' of the directory it runs in
    return run(os.path.join(CHECKERS, checker_name()), os.path.abspath(cert), os.path.abspath(cnf), cwd=REPO)[1]


def count(out):
    m = re.search(r"^c s exact arb int (\d+)", out, re.M)
    return int(m[1]) if m else None


def die(msg, out=""):
    cert = open("cert").read()[:3000] if os.path.exists("cert") else ""
    sys.exit(f"FAILED: {msg}\n{out[-1500:]}\n{open('f.cnf').read()[:4000]}\n{cert}")


def write_cnf(n, cls, proj):
    with open("f.cnf", "w") as f:
        f.write(f"p cnf {n} {len(cls)}\n")
        if proj is not None:
            f.write("c p show " + " ".join(map(str, proj)) + " 0\n")
        for c in cls:
            f.write(" ".join(map(str, c)) + " 0\n")


def damage(lines, want, name):
    """One number of the nodes, the facts or another list is changed"""
    at = [i for i, x in enumerate(lines) if re.match(r"(\d+ := )?(horn|sweep)[A-Za-z]* .*\[", x)]
    for _ in range(3):
        i = rnd.choice(at)
        cut = lines[i].index("[")
        head, data = lines[i][:cut], lines[i][cut:]
        nums = list(re.finditer(r"\d+", data))
        if not nums:
            continue
        m = rnd.choice(nums)
        new = str(int(m[0]) + rnd.choice([1, 1, 2])) if rnd.random() < 0.7 or m[0] == "0" else str(int(m[0]) - 1)
        bad = lines[:i] + [head + data[:m.start()] + new + data[m.end():]] + lines[i + 1:]
        with open("bad", "w") as f:
            f.write("\n".join(bad) + "\n")
        res = checker("bad", "f.cnf")
        if not (res.startswith("REJECTED") or res.split() == [verdict(), str(want)]):
            die(f"{name}: a damaged certificate gives {res!r}, the count is {want}")
        stats["damaged and rejected"] += res.startswith("REJECTED")
        stats["damaged, the same count"] += not res.startswith("REJECTED")


def check(name, want, arjun, extra=(), need=False):
    """need: the proof has to be one with the library layers"""
    rc, out = run(GANAK, "--arjun", arjun, "f.cnf")
    if rc != 0 or count(out) is None or (want is not None and count(out) != want):
        die(f"{name}: count {count(out)}, expected {want}, exit {rc}", out)
    want = count(out)
    if os.path.exists("cert"):
        os.remove("cert")
    rc, out = run(GANAK, "--arjun", arjun, "--verb", "1", "--unicertwidth", "0", "--unicerthorn", "1", *extra, "--unicert", "cert",
                  "f.cnf")
    if rc != 0 or count(out) != want:
        die(f"{name}: count {count(out)} instead of {want}, exit {rc}", out)
    if not os.path.exists("cert"):
        stats["no certificate"] += 1
        if need:
            die(f"{name}: no certificate", out)
        return
    lines = open("cert").read().splitlines()
    lib = lines[0].split()[1]
    if lib != "layers":
        stats["another proof"] += 1
        if need:
            die(f"{name}: the certificate is for {lib}", out)
        return
    res = checker("cert", "f.cnf")
    if res.split() != [verdict(), str(want)]:
        die(f"{name}: check says {res!r}, the count is {want}", out)
    stats["layers"] += 1
    stats["layers, count 0"] += want == 0
    for k in ("hornForce", "hornCovered", "hornTrue", "hornFix", "hornUpper", "hornJoin"):
        stats["layers, with " + k] += any(re.match(rf"(\d+ := )?{k} ", x) for x in lines)
    damage(lines, want, name)


# y5 is forced by (x1 and x2) and by x3, y6 by (y5 and x4), and y6 is false; the last two clauses are the other direction
GATES = [[5, -1, -2], [5, -3], [6, -5, -4], [-6], [-5, 1, 3], [-5, 2, 3]]
KNOWN = [
    ("two gates", 6, GATES, [1, 2, 3, 4], 11, True),
    ("two gates, a variable in no clause", 8, GATES, [1, 2, 3, 4, 7], 22, True),
    ("two gates, a clause that is always true", 6, GATES + [[2, -2, 6]], [1, 2, 3, 4], 11, True),
    ("two gates, no model", 6, GATES + [[3], [4]], [1, 2, 3, 4], 0, True),
    ("two gates, a unit", 6, GATES + [[3]], [1, 2, 3, 4], None, True),
    ("two gates, a literal twice", 6, GATES + [[1, 1, 5]], [1, 2, 3, 4], None, True),
    ("two gates, nothing shown: not the shape", 6, GATES, [], 1, False),
]


def sorter(n, k, first):
    """At most k of x1 .. xn, by a unary counter that is forced upwards"""
    var, cls, nxt = {}, [], first
    for i in range(n):
        for j in range(min(i + 1, k + 1)):
            var[(i, j)] = nxt
            nxt += 1
    for i in range(n):
        for j in range(min(i + 1, k + 1)):
            if j == 0:
                cls.append([-(i + 1), var[(i, 0)]])
            elif (i - 1, j - 1) in var:
                cls.append([-(i + 1), -var[(i - 1, j - 1)], var[(i, j)]])
            if (i - 1, j) in var:
                cls.append([-var[(i - 1, j)], var[(i, j)]])
    if (n - 1, k) in var:
        cls.append([-var[(n - 1, k)]])
    return cls, nxt


def larger():
    """Several constraints over 12 to 30 shown variables: counters and diagrams of scripts/fuzz_polarity.py"""
    nx = rnd.randint(12, 30)
    cls, n = [], nx
    if rnd.random() < 0.5:
        cls, nxt = sorter(nx, rnd.randint(1, nx - 1), nx + 1)
        n = nxt - 1
    for _ in range(rnd.randint(1, 5)):
        kind = rnd.random()
        if kind < 0.45:
            more, num = fuzz_polarity.diagram(rnd, nx, n + 1)
        elif kind < 0.8:
            more, num = fuzz_polarity.counter(rnd, nx, n + 1)
        else:
            num = rnd.randint(1, 6)
            more = fuzz_polarity.gates(rnd, nx, n + 1, num, rnd.choice([-1, 1]))
        if num > 400:
            continue
        cls += more
        n += num
    for _ in range(rnd.randint(0, 4)):
        cls.append([rnd.choice([-1, 1]) * v for v in rnd.sample(range(1, nx + 1), rnd.randint(1, 3))])
    perm = list(range(1, n + 1))
    rnd.shuffle(perm)
    cls = [[(1 if l > 0 else -1) * perm[abs(l) - 1] for l in c] for c in cls]
    rnd.shuffle(cls)
    return n, sorted(perm[:nx]), cls


def main():
    if not os.path.exists(os.path.join(CHECKERS, checker_name())) or not os.path.exists(os.path.join(REPO, "theories", "Layers", "layers.lib")):
        print("SKIPPED: no 'check' with the library layers, configure with -DPROOF_LANGUAGE_DIR=<checkout of "
              "github.com/chris-ai1/model-counting-proof-language that has theories/Layers>, built with: lake build check-layers")
        sys.exit(SKIP)
    with tempfile.TemporaryDirectory() as d:
        os.chdir(d)
        for name, n, cls, proj, want, need in KNOWN:
            write_cnf(n, cls, proj)
            check(name, want, "0", need=need)
        for i in range(CASES):
            n, show, cls = fuzz_polarity.generate(rnd)
            if any(not c for c in cls):
                continue
            write_cnf(n, cls, show)
            check(f"random CNF {i}", fuzz_polarity.brute(n, show, cls), "0", extra=rnd.choice([(), ("--circuitwork", "0")]))
        for i in range(CASES // 4):
            n, show, cls = larger()
            write_cnf(n, cls, show)
            # Not more than a few MB of certificate
            check(f"larger CNF {i}", None, "0", extra=("--unicertsteps", "200000"))
        os.chdir("/")
    print(f"{len(KNOWN) + CASES + CASES // 4} CNFs OK, {dict(sorted(stats.items()))}")
    for k in ("layers", "layers, count 0", "layers, with hornForce", "layers, with hornCovered", "layers, with hornTrue",
              "damaged and rejected"):
        if not stats[k]:
            sys.exit(f"FAILED: no case of '{k}', so this no longer tests what it is for")


main()
