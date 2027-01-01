#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Proofs by tables of the counts of the direct routes (--unicert, src/proof/table_cert.cpp).

Usage: unicert_tables.py GANAK CHECKERS_DIR CASES SEED

CHECKERS_DIR has check-arjun and check-tables of github.com/chris-ai1/model-counting-proof-language (lake build check-arjun
check-tables). Some CNFs with known counts, then random ones, mostly of small width and projected: the count without
--unicert, with it, and with --unicertstrict 1 has to be the same, and the checker of the library that the certificate names
has to say PROVEN with that count. Without a certificate the output has to say so."""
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
    cert = open("cert").read()[:4000] if os.path.exists("cert") else ""
    sys.exit(f"FAILED: {msg}\n{out[-1500:]}\n{open('f.cnf').read()[:4000]}\n{cert}")


def write_cnf(n, cls, proj):
    with open("f.cnf", "w") as f:
        f.write(f"p cnf {n} {len(cls)}\n")
        if proj is not None:
            f.write("c p show " + " ".join(map(str, proj)) + " 0\n")
        for c in cls:
            f.write(" ".join(map(str, c)) + " 0\n")


def check(name, want, arjun, extra=(), need=None):
    """need: the library of the certificate with --unicertstrict 1, and whether Arjun's part is in it"""
    rc, out = run(GANAK, "--arjun", arjun, *extra, "f.cnf")
    if rc != 0 or count(out) is None or (want is not None and count(out) != want):
        die(f"{name}: count {count(out)}, expected {want}, exit {rc}", out)
    want = count(out)
    for strict in ("0", "1"):
        if os.path.exists("cert"):
            os.remove("cert")
        # Without the proofs by a witness cover, which come first for a projected count: they have their own test
        rc, out = run(GANAK, "--arjun", arjun, *extra, "--unicertcover", "0", "--unicert", "cert", "--unicertstrict", strict, "f.cnf")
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
            continue
        lines = open("cert").read().splitlines()
        lib = lines[0].split()[1]
        rc, res = run(os.path.join(CHECKERS, "check-" + lib), "cert", "f.cnf")
        if res.split() != ["PROVEN", str(want)]:
            die(f"{name}, strict {strict}: check-{lib} says {res!r}, the count is {want}", out)
        after = any(re.search(r"(^|:= )back ", x) for x in lines)
        if lib == "tables":
            stats["tables, after Arjun" if after else "tables, before Arjun"] += 1
            stats["hidden variables"] += any(re.search(r"(^|:= )anyOut ", x) for x in lines)
            # A step less, or another place: never another count
            steps = [i for i, x in enumerate(lines) if re.search(r"^(\d+ := )?(sumOut|anyOut|join|leaf) ", x)]
            i = rnd.choice(steps)
            last = re.search(r"\d+(?=\D*$)", lines[i])
            for bad in ([lines[i][:last.start()] + str(int(last[0]) + 1) + lines[i][last.end():]], []):
                with open("bad", "w") as f:
                    f.write("\n".join(lines[:i] + bad + lines[i + 1:]) + "\n")
                rc, res = run(os.path.join(CHECKERS, "check-tables"), "bad", "f.cnf")
                if not (res.startswith("REJECTED") or res.split() == ["PROVEN", str(want)]):
                    die(f"{name}: a damaged certificate gives {res!r}, the count is {want}", out)
                stats["damaged and rejected"] += res.startswith("REJECTED")
        else:
            stats["search"] += 1
        if strict == "1" and need and (lib, after) != need:
            die(f"{name}: the certificate is for {lib}, {'with' if after else 'without'} Arjun's part, expected {need}", out)


# Two clauses, the example of the library
PAIR = [[1, 2], [-2, 3]]
# Too long for a table before Arjun, but true by its first literal: Arjun leaves only the chain
LONG = [[1], list(range(1, 41))] + [[-v, v + 1, v + 2] for v in range(2, 39)]
KNOWN = [
    ("pair", 3, PAIR, None, 4),
    ("pair, projected", 3, PAIR, [1, 3], 3),
    ("pair, nothing shown", 3, PAIR, [], 1),
    ("variables in no clause", 7, PAIR, [1, 3, 5, 6], 12),
    ("no model", 3, PAIR + [[2], [-3]], None, 0),
    ("empty clause", 3, PAIR + [[]], [1], 0),
    ("literal twice, always true", 4, [[1, 1, 2], [3, -3, 4], [-2, 4]], None, 8),
    ("the same clause twice", 3, PAIR + PAIR, None, 4),
    ("two parts", 6, PAIR + [[4, 5, 6]], [1, 3, 4, 5], 12),
]


def random_cnf():
    big = rnd.random() < 0.3
    n = rnd.randint(80, 300) if big else rnd.randint(3, 60)
    kind = "band" if big else rnd.choice(["band", "band", "band", "any", "tree"])
    m = rnd.randint(n, int(n * rnd.uniform(1.5, 3.0))) if big else rnd.randint(1, int(n * rnd.uniform(0.5, 3.5)))
    w = rnd.randint(3, 12) if big else rnd.randint(2, 9)
    cls = []
    for _ in range(m):
        k = rnd.choice([1, 2, 2, 3, 3, 3, 4, 5])
        if kind == "band":
            lo = rnd.randint(1, n)
            vs = [min(n, lo + rnd.randint(0, w)) for _ in range(k)]
        elif kind == "tree":
            a = rnd.randint(2, n)
            vs = [a, a // 2] + [max(1, a // 4)] * (k > 2)
        else:
            vs = [rnd.randint(1, n) for _ in range(k)]
        cls.append([v * rnd.choice([1, -1]) for v in vs])  # also a variable twice
    if rnd.random() < 0.1:
        n += rnd.randint(1, 5)  # variables in no clause
    proj = sorted(rnd.sample(range(1, n + 1), rnd.randint(0, n))) if rnd.random() < 0.6 else None
    return n, cls, proj


def main():
    if not all(os.path.exists(os.path.join(CHECKERS, c)) for c in ("check-arjun", "check-tables")):
        print("SKIPPED: no check-arjun and check-tables, configure with -DPROOF_LANGUAGE_DIR=<checkout of "
              "github.com/chris-ai1/model-counting-proof-language>, built with: lake build check-arjun check-tables")
        sys.exit(SKIP)
    with tempfile.TemporaryDirectory() as d:
        os.chdir(d)
        for name, n, cls, proj, want in KNOWN:
            write_cnf(n, cls, proj)
            for arjun in ("0", "1"):
                check(name, want, arjun, need=("tables", False))
        # Here the proof is of what Arjun leaves, which is read back from Arjun's part of the certificate
        write_cnf(40, LONG, None)
        check("long clause", None, "1", need=("tables", True))
        write_cnf(40, LONG, list(range(1, 41, 2)))
        check("long clause, projected", None, "1", need=("tables", True))
        # No table may have more than 3 variables: the search has to count
        write_cnf(4, [[1, 2, 3, 4], [-1, -2, -3, -4]], None)
        check("too wide", 14, "0", extra=("--unicertwidth", "3"), need=("arjun", False))
        check("switched off", 14, "0", extra=("--unicertwidth", "0"), need=("arjun", False))
        for i in range(CASES):
            write_cnf(*random_cnf())
            check(f"random CNF {i}", None, rnd.choice(["0", "1"]), extra=rnd.choice([(), (), ("--unicertwidth", "8")]))
        os.chdir("/")
    print(f"{len(KNOWN) + 4 + CASES} CNFs OK, {dict(sorted(stats.items()))}")
    for k in ("tables, before Arjun", "tables, after Arjun", "hidden variables", "search", "no certificate", "damaged and rejected"):
        if not stats[k]:
            sys.exit(f"FAILED: no case of '{k}', so this no longer tests what it is for")


main()
