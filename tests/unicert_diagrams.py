#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Proofs by decision diagrams of the counts of the direct routes (--unicert, src/proof/dd_cert.cpp).

Usage: unicert_diagrams.py GANAK CHECKERS_DIR CASES SEED

CHECKERS_DIR has check-arjun, check-tables and check-ganak of github.com/chris-ai1/model-counting-proof-language (lake build
check-arjun check-tables check-ganak). Some CNFs with known counts, then the random CNFs of scripts/fuzz_polarity.py (hidden
variables that clauses force one way only, also outside of that shape), then larger ones of the same kinds: the count
without --unicert, with it, and with --unicertstrict 1 has to be the same, that of brute force where the CNF is small, and
the checker of the library that the certificate names has to say PROVEN with that count. A certificate with one number
changed never proves another count."""
import collections
import os
import random
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
import fuzz_polarity  # noqa: E402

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
    """One number of a diagram, of its steps or of the counts is changed, or a line is left out"""
    at = [i for i, x in enumerate(lines) if re.match(r"(\d+ := )?dd[A-Za-z]* .*\[", x)]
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
        rc, res = run(os.path.join(CHECKERS, "check-ganak"), "bad", "f.cnf")
        if not (res.startswith("REJECTED") or res.split() == ["PROVEN", str(want)]):
            die(f"{name}: a damaged certificate gives {res!r}, the count is {want}")
        stats["damaged and rejected"] += res.startswith("REJECTED")
        stats["damaged, the same count"] += not res.startswith("REJECTED")


def check(name, want, arjun, extra=(), need=None, stricts=("0", "1")):
    """need: "ganak": the proof is by diagrams; "arjun": with --unicertstrict 1 the search counts"""
    rc, out = run(GANAK, "--arjun", arjun, "f.cnf")
    if rc != 0 or count(out) is None or (want is not None and count(out) != want):
        die(f"{name}: count {count(out)}, expected {want}, exit {rc}", out)
    want = count(out)
    for strict in stricts:
        if os.path.exists("cert"):
            os.remove("cert")
        rc, out = run(GANAK, "--arjun", arjun, "--verb", "1", "--unicertwidth", "0", *extra, "--unicert", "cert",
                      "--unicertstrict", strict, "f.cnf")
        if rc != 0 or count(out) != want:
            die(f"{name}, strict {strict}: count {count(out)} instead of {want}, exit {rc}", out)
        none = "c s certificate none" in out
        if none != (not os.path.exists("cert")) or none != ("UNCERTIFIED" in out) or (none and strict == "1"):
            die(f"{name}, strict {strict}: the certificate and what the output says about it do not fit", out)
        left = [x for x in os.listdir() if x.startswith("cert.")]
        if left:
            die(f"{name}: left {left}", out)
        if none:
            stats["no certificate"] += 1
            if need == "ganak":
                die(f"{name}: no certificate, expected one for {need}", out)
            continue
        lines = open("cert").read().splitlines()
        lib = lines[0].split()[1]
        rc, res = run(os.path.join(CHECKERS, "check-" + lib), "cert", "f.cnf")
        if res.split() != ["PROVEN", str(want)]:
            die(f"{name}, strict {strict}: check-{lib} says {res!r}, the count is {want}", out)
        by_diagrams = lib == "ganak" and any(re.match(r"(\d+ := )?ddCount ", x) for x in lines)
        # With --unicertstrict 1 the proof comes first, and is taken back if the route then declines
        if by_diagrams != ("proof by diagrams" in out) and (by_diagrams or strict == "0"):
            die(f"{name}, strict {strict}: the certificate and the output differ on the proof by diagrams", out)
        if by_diagrams:
            stats["diagrams"] += 1
            stats["diagrams, hidden variables taken out"] += any(re.match(r"(\d+ := )?ddExists ", x) for x in lines)
            stats["diagrams, count 0"] += want == 0
            # The long attempt of the polarity counter, after Arjun and some decisions of the search: its proof is of the
            # input, so nothing of Arjun's part is used
            late = "trying the long attempt" in out
            stats["diagrams, long attempt after Arjun"] += late and any(re.match(r"(\d+ := )?reduce ", x) for x in lines)
            stats["diagrams, of what Arjun left"] += any(re.match(r"(\d+ := )?back ", x) for x in lines)
            damage(lines, want, name)
        else:
            stats["search"] += 1
        if need and (strict == "1" or need == "ganak") and lib != need:
            die(f"{name}, strict {strict}: the certificate is for {lib}, expected {need}", out)


# y5 is forced by (x1 and x2) and by x3, y6 by (y5 and x4), and y6 is false; the last two clauses are the other direction
GATES = [[5, -1, -2], [5, -3], [6, -5, -4], [-6], [-5, 1, 3], [-5, 2, 3]]
KNOWN = [
    ("two gates", 6, GATES, [1, 2, 3, 4], 11, "ganak"),
    ("two gates, a variable in no clause", 8, GATES, [1, 2, 3, 4, 7], 22, "ganak"),
    ("two gates, a clause that is always true", 6, GATES + [[2, -2, 6]], [1, 2, 3, 4], 11, "ganak"),
    ("two gates, no model", 6, GATES + [[3], [4]], [1, 2, 3, 4], 0, "ganak"),
    ("two gates, an empty clause", 6, GATES + [[]], [1, 2, 3, 4], 0, "ganak"),
    ("two gates, nothing shown: not the shape", 6, GATES, [], 1, None),
    ("a hidden variable that is forced both ways", 3, [[1, 2], [-2, 3], [2, -3], [-1, -2]], [1, 3], None, None),
    # Not written: the library has no diagram for such a clause
    ("a literal twice", 6, GATES + [[1, 1, 5]], [1, 2, 3, 4], None, "arjun"),
]


def sorter(n, k, first):
    """At most k of x1 .. xn, by a unary counter that is forced upwards, with a second one in the other sign"""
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
    """Several constraints over 12 to 40 shown variables: counters and diagrams of scripts/fuzz_polarity.py"""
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
    if not all(os.path.exists(os.path.join(CHECKERS, c)) for c in ("check-arjun", "check-tables", "check-ganak")):
        print("SKIPPED: no check-arjun, check-tables and check-ganak, configure with -DPROOF_LANGUAGE_DIR=<checkout of "
              "github.com/chris-ai1/model-counting-proof-language>, built with: lake build check-arjun check-tables check-ganak")
        sys.exit(SKIP)
    with tempfile.TemporaryDirectory() as d:
        os.chdir(d)
        for name, n, cls, proj, want, need in KNOWN:
            write_cnf(n, cls, proj)
            for arjun in ("0", "1"):
                check(name, want, arjun, need=need)
        write_cnf(6, GATES, [1, 2, 3, 4])
        # The certificate may have 20 nodes and steps, which is too few: no proof by diagrams, and with
        # --unicertstrict 1 the search counts
        check("too large", 11, "0", extra=("--unicertsteps", "20"), need="arjun")
        check("switched off", 11, "0", extra=("--unicertsteps", "0"), need="arjun")
        # The search gives up after one decision and the long attempt counts the input: at most 7 of 16, and two clauses
        cls, nxt = sorter(16, 7, 17)
        write_cnf(nxt - 1, cls + [[1, 2, -3], [-4, 5, 6]], list(range(1, 17)))
        check("long attempt", None, "1", extra=("--circuitwork", "0", "--polaritywork", "1", "--polaritydec", "1"),
              need="ganak")
        for i in range(CASES):
            n, show, cls = fuzz_polarity.generate(rnd)
            if any(not c for c in cls):
                continue
            write_cnf(n, cls, show)
            if rnd.random() < 0.35:
                check(f"random CNF {i}, long attempt", fuzz_polarity.brute(n, show, cls), "1",
                      extra=("--circuitwork", "0", "--polaritywork", "1", "--polaritydec", "1"))
            else:
                check(f"random CNF {i}", fuzz_polarity.brute(n, show, cls), rnd.choice(["0", "0", "1"]),
                      extra=rnd.choice([(), ("--circuitwork", "0")]))
        for i in range(CASES // 4):
            n, show, cls = larger()
            write_cnf(n, cls, show)
            # Not more than a few MB of certificate: with more nodes and steps there is no proof by diagrams
            # Not with --unicertstrict 1: without a proof the search would count, which can take hours and a certificate
            # of many GB
            check(f"larger CNF {i}", None, "0", extra=("--unicertsteps", "200000"), stricts=("0",))
        os.chdir("/")
    print(f"{len(KNOWN) + 3 + CASES + CASES // 4} CNFs OK, {dict(sorted(stats.items()))}")
    for k in ("diagrams", "diagrams, hidden variables taken out", "diagrams, count 0", "diagrams, long attempt after Arjun",
              "search", "damaged and rejected"):
        if not stats[k]:
            sys.exit(f"FAILED: no case of '{k}', so this no longer tests what it is for")


main()
