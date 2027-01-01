#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Proofs by a witness cover of the projected counts of the direct routes (--unicert, src/proof/cover_cert.cpp).

Usage: unicert_cover.py GANAK CHECKERS_DIR CASES SEED

CHECKERS_DIR has check-arjun, check-tables and check-ganak of github.com/chris-ai1/model-counting-proof-language (lake build
check-arjun check-tables check-ganak). Small projected CNFs in which almost every way to set the shown variables is part of a
model: circuits, clauses with a hidden variable that makes them true, one clause of shown variables only. And CNFs that are
not of this kind. Each is counted by brute force here. Ganak has to give that count without --unicert, with it, and with
--unicertstrict 1, and the checker of the library that the certificate names has to say PROVEN with that count. A certificate
with one number changed is rejected, or still gives that count."""
import collections
import itertools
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
    cert = open("cert").read()[:6000] if os.path.exists("cert") else ""
    sys.exit(f"FAILED: {msg}\n{out[-1500:]}\n{open('f.cnf').read()[:4000]}\n{cert}")


def write_cnf(n, cls, proj):
    with open("f.cnf", "w") as f:
        f.write(f"p cnf {n} {len(cls)}\nc p show " + " ".join(map(str, proj)) + " 0\n")
        for c in cls:
            f.write(" ".join(map(str, c)) + " 0\n")


def brute(n, cls, proj):
    seen = set()
    for bits in itertools.product((False, True), repeat=n):
        if all(any(bits[abs(l) - 1] == (l > 0) for l in c) for c in cls):
            seen.add(tuple(bits[v - 1] for v in proj))
    return len(seen)


def calls(lines, fn):
    """A line of the certificate calls this function"""
    return any(re.match(rf"(\d+ := )?{fn} ", x) for x in lines)


def damaged(lines, want):
    """One number or boolean of the data of a line of the proof is another one: never another count"""
    mine = [i for i, x in enumerate(lines) if i > 0 and re.search(r"[\[=]| (true|false)\b", x)]
    for _ in range(3):
        i = rnd.choice(mine)
        x = lines[i]
        spots = [m for m in re.finditer(r"-?\d+|\b(?:true|false)\b", x)
                 if m[0] in ("true", "false") or x[m.start() - 1] == "=" or "[" in x[:m.start()]]
        if not spots:
            continue
        m = rnd.choice(spots)
        if m[0] in ("true", "false"):
            new = "false" if m[0] == "true" else "true"
        else:
            new = str(int(m[0]) + rnd.choice([-1, 1, 2, -int(m[0]) * 2]))
        bad = x[:m.start()] + new + x[m.end():]
        with open("bad", "w") as f:
            f.write("\n".join(lines[:i] + [bad] + lines[i + 1:]) + "\n")
        rc, res = run(os.path.join(CHECKERS, "check-ganak"), "bad", "f.cnf")
        if not (res.startswith("REJECTED") or res.split() == ["PROVEN", str(want)]):
            die(f"a damaged certificate gives {res!r}, the count is {want}: line {i} is now {bad[:300]}")
        stats["damaged and rejected"] += res.startswith("REJECTED")


def check(name, want, arjun, extra=(), need=None):
    """need: what the proof has to be with --unicertstrict 1: 'witnesses' or 'strategies'"""
    rc, out = run(GANAK, "--arjun", arjun, "f.cnf")
    if rc != 0 or count(out) != want:
        die(f"{name}: count {count(out)}, expected {want}, exit {rc}", out)
    for strict in ("0", "1"):
        if os.path.exists("cert"):
            os.remove("cert")
        rc, out = run(GANAK, "--arjun", arjun, *extra, "--unicert", "cert", "--unicertstrict", strict, "f.cnf")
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
        kind = lib
        if calls(lines, "covered"):
            kind = ("witnesses" if not calls(lines, "reduce") else
                    "witnesses of the route" if "witnesses of the route with" in out else "strategies")
            stats["blocked clauses"] += calls(lines, "hideBlocked")
            stats["a rejected cube"] += "a rejected cube" in out
            damaged(lines, want)
        stats[kind] += 1
        if strict == "1" and need and kind != need:
            die(f"{name}: the proof is by {kind}, expected {need}", out)


def circuit(tests, cube):
    """Gates over shown variables. tests: clauses over them that a hidden variable of their own can make true"""
    shown = rnd.randint(2, 6)
    n = shown
    cls = []
    lits = [v * s for v in range(1, shown + 1) for s in (1, -1)]
    for _ in range(rnd.randint(0, 4)):
        n += 1
        ins = rnd.sample(lits, rnd.randint(1, 3))
        if rnd.random() < 0.5:  # and
            cls += [[-n, a] for a in ins] + [[n] + [-a for a in ins]]
        else:  # or
            cls += [[n, -a] for a in ins] + [[-n] + ins]
        lits += [n, -n]
    for _ in range(tests):
        if n >= 13:
            break
        n += 1
        c = rnd.sample(lits, rnd.randint(1, 3))
        cls.append(c + [rnd.choice([n, -n])])
        if rnd.random() < 0.5:
            cls.append(rnd.sample(lits, rnd.randint(1, 2)) + [rnd.choice([n, -n])])
    if cube:
        cls.append([v * rnd.choice([1, -1]) for v in rnd.sample(range(1, shown + 1), rnd.randint(1, shown))])
    rnd.shuffle(cls)
    return n, cls, list(range(1, shown + 1))


def chosen():
    """Each clause has a hidden variable, and few hidden variables are in many clauses: one way to set them is not enough"""
    shown = rnd.randint(2, 6)
    hidden = rnd.randint(1, 4)
    n = shown + hidden
    cls = []
    for _ in range(rnd.randint(2, 10)):
        c = [v * rnd.choice([1, -1]) for v in rnd.sample(range(1, shown + 1), rnd.randint(1, min(3, shown)))]
        c += [v * rnd.choice([1, -1]) for v in rnd.sample(range(shown + 1, n + 1), rnd.randint(1, min(2, hidden)))]
        rnd.shuffle(c)
        cls.append(c)
    return n, cls, list(range(1, shown + 1))


def any_cnf():
    n = rnd.randint(2, 12)
    cls = [[rnd.randint(1, n) * rnd.choice([1, -1]) for _ in range(rnd.choice([1, 2, 2, 3, 3, 4]))]
           for _ in range(rnd.randint(1, 2 * n))]
    return n, cls, sorted(rnd.sample(range(1, n + 1), rnd.randint(0, n - 1)))


# The example of the library: the clause 4 1 is blocked on 4, and the cube -1 -3 is rejected
EXAMPLE = (4, [[1, 2], [-2, 3], [4, 1]], [1, 3])
# 3 has to be true if 1 is false, and false if 2 is false: no clause is blocked, and one way to set 3 is not enough
BOTH = (3, [[1, 3], [2, -3]], [1, 2])
KNOWN = [
    ("example", EXAMPLE, 3, ("--unicertwidth", "0"), "witnesses"),
    ("example, one witness", EXAMPLE, 3, ("--unicertwidth", "0", "--unicertcover", "1"), "strategies"),
    ("both", BOTH, 3, ("--unicertwidth", "0", "--unicertcover", "1"), "strategies"),
    ("both, two witnesses", BOTH, 3, ("--unicertwidth", "0"), "witnesses"),
    ("no clause", (3, [], [1, 2]), 4, ("--unicertwidth", "0"), "witnesses"),
    ("all blocked", (3, [[1, 3], [2, 3]], [1, 2]), 4, ("--unicertwidth", "0"), "witnesses"),
    ("switched off", EXAMPLE, 3, ("--unicertwidth", "0", "--unicertcover", "0"), "arjun"),
    ("no strategies", BOTH, 3, ("--unicertwidth", "0", "--unicertcover", "1", "--unicertstrategies", "0"), "arjun"),
]


def main():
    if not all(os.path.exists(os.path.join(CHECKERS, c)) for c in ("check-arjun", "check-tables", "check-ganak")):
        print("SKIPPED: no check-arjun, check-tables and check-ganak, configure with -DPROOF_LANGUAGE_DIR=<checkout of "
              "github.com/chris-ai1/model-counting-proof-language>, built with: lake build check-arjun check-tables check-ganak")
        sys.exit(SKIP)
    with tempfile.TemporaryDirectory() as d:
        os.chdir(d)
        for name, cnf, want, extra, need in KNOWN:
            write_cnf(*cnf)
            assert brute(*cnf) == want
            for arjun in ("0", "1"):
                # After Arjun the problem is another one, and so is its proof
                check(name, want, arjun, extra, need if arjun == "0" else None)
        for i in range(CASES):
            k = i % 6
            cnf = (circuit(0, False) if k == 0 else circuit(rnd.randint(1, 4), False) if k == 1 else
                   circuit(rnd.randint(0, 3), True) if k == 2 else chosen() if k in (3, 4) else any_cnf())
            write_cnf(*cnf)
            # The last one: only the witnesses of the route itself are left
            extra = rnd.choice([(), ("--unicertwidth", "0"), ("--unicertwidth", "0"), ("--unicertwidth", "0", "--unicertcover", "1"),
                                ("--unicertwidth", "0", "--unicertcover", "2"),
                                ("--unicertwidth", "0", "--unicertcover", "1", "--unicertstrategies", "0")])
            check(f"random CNF {i}", brute(*cnf), rnd.choice(["0", "1"]), extra)
        os.chdir("/")
    print(f"{len(KNOWN) + CASES} CNFs OK, {dict(sorted(stats.items()))}")
    for k in ("witnesses", "strategies", "blocked clauses", "a rejected cube", "arjun", "damaged and rejected"):
        if not stats[k]:
            sys.exit(f"FAILED: no case of '{k}', so this no longer tests what it is for")


main()
