#!/usr/bin/env python3
# SPDX-License-Identifier: MIT

"""End-to-end test of certified counting. Usage: certify.py tools|lean|arjun|weights|count|scpog|unicert GANAK BDNNF LEAN_CHECKER SCPOG_CHECK CHECK_ARJUN"""

import gzip
import itertools
import os
import random
import re
import subprocess
import sys
import tempfile
from fractions import Fraction

import to_binary

SKIP = 77
MODE, GANAK, BDNNF, LEAN, SCPOG, GENERIC = sys.argv[1:7]


def clauses(s):
    return [[int(x) for x in c.split()] for c in s.split(",")] if s else []


def generated(seed):
    """A small CNF of local clauses: many components, cache hits and a few conflicts."""
    x = seed

    def rnd(k):
        nonlocal x
        x = (x * 1103515245 + 12345) % 2**31
        return (x >> 8) % k
    n, w = 14 + rnd(16), 5 + rnd(5)
    out = []
    for _ in range(n * (15 + rnd(12)) // 10):
        b = 1 + rnd(n - w)
        vs = sorted({b + rnd(w) for _ in range(3)})
        out.append([v if rnd(2) else -v for v in vs])
    return n, out


# name, variables, clauses, count (None: ask ganak)
CASES = [
    ("or", 2, clauses("1 2"), 3),
    ("xor", 3, clauses("1 2 3,1 -2 -3,-1 2 -3,-1 -2 3"), 4),
    ("no clauses", 3, [], 8),
    ("no variables", 0, [], 1),
    ("units", 4, clauses("1,-1 2,-2 -3"), 2),
    ("free variable", 4, clauses("1 2,-2 3"), 8),
    ("components", 6, clauses("1 2,3 4,5 6"), 27),
    ("tautology", 3, clauses("1 -1 2,1 2 3"), 7),
    ("repeated literal", 2, clauses("1 1 2,-1 -2"), 2),
    ("mixed", 6, clauses("1 2 3,-1 -2,-2 4,3 -4 5,-3 5 6,2 -5 6,-5 -6"), 9),
    ("unsat", 2, clauses("1 2,1 -2,-1 2,-1 -2"), 0),
    ("empty clause", 1, [[]], 0),
    # some cached lemmas do not apply at every hit (when this was added)
    ("refused lemma", 26, clauses("""-12 17 20,-21 -3 9,-8 -22 -7,-9 -3 -10,-18 -13 -12,-4 3 21,22 8 7,-20 -17 -2,4 -14 10,-17 -25 12,-10 -4 18,-12 16 2,-15 7,-20 -11 13,10 -13 -6,-5 -16 3,-24 -8 -17,-1 -12 -11,9 18 11,-20 4 19,22 8 18,15 20 16,-18 -17 -19,-11 20 -22,-14 -20 -8,19 2 16,-10 -19 -2,-17 9,4 10 6,-7 -22 -5,-14 -18 -11,-6 -7 19,-6 -15 14,-15 8 12,20 -6 -3,18 -11 5,-21 16,2 3 -21,-5 -10 -21,-10 -23,-22 8 -5,15 -12 -6,19 -12 -10,16 17 14"""), None),
] + [(f"generated {s}", *generated(s), None) for s in range(1, 5)]

COUNTED = [("selector blocks", 10, clauses("1 2,3 4,5 6,7 8,2 -9,3 -9,5 -10,7 -10,9 10"), None),
           # a symmetry that swaps two literals of a clause, but moves a third one, too
           ("not interchangeable", 18, clauses("6 16 4 -2 13 -10 8 -1,-3 -15,-2 9,18 -12,-17 -14 18 4 -1 11,6 -1 3,-10 12,-18 7 -5"), 49512),
           ("wide gates", 8, clauses("1 2 3 4,5 6 7 8,-6 -5,-7 -5,-7 -6,-8 -5,-8 -6,-8 -7"), None),
           ("placement", 27, clauses("-25 -12,5 1 4,-20 -26,15 27 11,-7 -23,13 19 18,26 15 17,2 22 25,16 8 7,11 24 7,-17 -10,2 8 6,4 9 18,10 4 6,-18 -4,-17 -3,-22 -23,-16 -12,23 7 22,21 16 14,19 5 24,-2 -6,-27 -11,-19 -24,14 24 9,-16 -25,13 25 26,-5 -24,-15 -27,-1 -14,27 23 5,1 14 13,21 26 20,15 22 19,-22,-21 -26,-7 -22,11 21 3,12 23 6,-20 -21,3 8 9,20 10 27,-3 -10,-13 -14,-1 -13,-8 -2,-15 -11,12 16 25,-4 -9,1 20 12,-9 -18,17 10 3,-6 -8,-19 -5,2 18 17"), None)]

# the same with a projection
PROJECTED = [
    ("projected or", 2, clauses("1 2"), 2, [1]),
    ("projected, no clauses", 3, [], 4, [1, 3]),
    ("nothing shown", 3, clauses("1 2,-2 3"), 1, []),
    ("nothing shown, unsat", 2, clauses("1 2,1 -2,-1 2,-1 -2"), 0, []),
    ("a shown variable is implied", 4, clauses("3 4,3 -4,-3 1 2"), 3, [1, 2, 3]),
    ("no witness for some", 4, clauses("1 3 4,1 3 -4,1 -3 4,1 -3 -4,2 3"), 2, [1, 2]),
    # 1 xor 2 xor 3, 3 xor 4 xor 5, 1 xor 2 xor 4 xor 5: contradiction only by a sum; 6 is free
    ("equations", 6, clauses("1 2 3,1 -2 -3,-1 2 -3,-1 -2 3,3 4 5,3 -4 -5,-3 4 -5,-3 -4 5,1 2 4 5,1 2 -4 -5,1 -2 4 -5,1 -2 -4 5,"
                             "-1 2 4 -5,-1 2 -4 5,-1 -2 4 5,-1 -2 -4 -5"), 0, [1, 4]),
    ("components share nothing shown", 6, clauses("1 5,-5 2,3 6,-6 4"), 9, [1, 2, 3, 4]),
] + [(f"projected {s}", n, cls, None, [v for v in range(1, n + 1) if (v * 7 + s) % 5 < 3])
     for s in range(21, 25) for n, cls in [generated(s)]]

# Only for --unicert. Arjun's autarky sets hidden variables: the search still has them, in no clause, and the certificate has their
# input variables only in Arjun's definitions (it once failed an assertion in hidden())
UNICERT = [
    ("autarky leaves free variables", 42, clauses(
                 "21 -17 -28 19,22 -16 -31 19 -26,35 27 31 23 -21,19 -26 -23 31 -32 25,-21 33 31 28 -27,19 15 -24 27,"
                 "-22 -32 26 -31,-22 20 -29 17 -27,19 5 8,16 21 18 14,25 -23 31 -20 26 30,-33 26 30 -29 36 -35,"
                 "-24 32 -33 36,33 -30 21 -19 25 27,-20 28 26,20 -16 -23,-14 13 -8 19,-34 -36 -30 26,"
                 "24 28 -34 31 20 27,33 -25 32 -29,-30 23 -24,25 -22 31 23 -26 -28,30 -31 22,20 22 8,32 -34 -28 39,"
                 "-23 -26 -28 -27 -14 -22,16 28 -24 27,25 17 22 19 -24,32 34 29 -19,36 -26 -23 28 -33,29 -26 -39,"
                 "22 33 34 -27 21 -26,-32 -28 31,-13 -15 -25 -24 17,29 -30 -28 25"), 64, [1, 5, 18, 24, 36, 37]),
]


# Projected CNFs where Ganak's dynamic BCE blocks clauses on hidden variables, for --unicert (library bce). "blocked 119" once had clauses
# that could not go back (--unicert then counts again, where BCE does not block them); with partners left out of the set
# (unblock entries [j,-1]) they all go back on the first run, so "again" is counted but no longer required
BLOCKED = [
    ("blocked 2", 9, clauses("-4 -5,-9 6 7,-8 -6,9 3,-3 -5,-8 -9 -7,-8 3 -5,-8 -6,-8 9 6,8 -3 -5,8 6 -7"), None, [1, 6]),
    ("blocked 10", 8, clauses("-8 4 -5,8 2 5,2 -3 6,1 -2 5,8 4 -6,1 -2 -4,-2 3 -6 -7,3 -4,1 3 -7,8 6,-2 3 -4 -5,8 5,-3 6 7,8 -2,1 -5,8 5 -6,"
                              "-2 -3 -6,8 -2 -4"), None, [1, 5]),
    ("blocked 43", 8, clauses("-8 -2 -6,8 2 3 5,-4 6,1 7,-7,-4 5 -6 -7,-1 3 -7,-3 4 -6 -7,-6 -7,2 5 -6,-7,8 4 -7,-2 -4,4 -6"), None,
     [1, 2, 3, 5, 6, 7, 8]),
    ("blocked 119", 24, clauses("-24 -18 21,10 -12 -13,11 -5 -22 -7,-8 2 -7,-12 -6 -7,20 -12 13,-8 9 7,-13 -15,18 -19,-21 5 -14,-9 10 15,"
                                "-19 -20 -15,-5 7,-16 -17,3 -6 -7,8 -2,10 -12 -14,16 2 -13 -7,1 -2,8 -10 7,-3 -5 6 -7 8,-21 -22,13 -12 -21,"
                                "-9 10 -11 7,22 23,24 22 15,-1 -18 -22,13 10 -21,-17,-9 -4 -5,9 -13 -15,-16 -17,9,9 -10 4 -14,-16 18 -20 22,"
                                "-16 -1 -20"), None, [1, 2, 4, 11, 17, 20, 21, 23]),
    ("blocked 180", 15, clauses("6,2 -3 -7,8 -2 4,-9 12 -13,8 -12 7,-8 -10,-8 12 -14,-3 -5,8 -12 14,-8 9 -11 -5,9 -12 15,10 6,9 -6,-8 5 -6,"
                                "-11 -12,-14 -15,-9 13,8 -10 13 14"), None, [1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15]),
    ("blocked 128", 21, clauses("-2 -3 -6,19 -13 -15,-17 12 13,-11 -6 7,-12 13,2 5 -11 -13 14,-8 18 -14,9 19 4,17 20 21,9 10 6 -7,"
                                "-9 -11 -6 -7,16 2 -18 4,3 -21 -15,-8 -11 6,16 18 20,4 5 6,-18 15 -7,-1 -13 9,-9 10,-18 4 6,16 17 15,-12 13,"
                                "8 9 12,8 -2 -3 -7,-10 12 13 -14 -15,-12 14 15,-9 -10 -20 -5,16 -18,-16 11 -14,10 4,10 -15,-9 11 5,"
                                "18 -20 -21 15,-3 -6 -15,16 -18 11,-17 10 -20,1 4 -6 7,-11 13 14,16 -12,8 -9,-12 20,17 -18 -20,16 10 -14,"
                                "-16 -15,6 -7,-9 -4"), None, [2, 3, 4, 5, 7, 8, 11, 12, 14, 15, 16, 17, 18, 20, 21]),
]


# Cache hits whose assumed literals do not all hold: with --arjun 0 some of them are used through weaken (a witness outside
# of the component, and the blocked clauses of the component when it was found)
HOLES = [
    ("weaken 20034", 73, clauses("58 54 55,-26 28,-32 33 -35,-42 -36 -37 39,57 58,-41 -19 -57,46 -47,43 -61 55,-72 9 43 -47 -21,8 -9 -7,"
                                 "-48 -43 45,-58 63,-65 -34,36 37 38,-60 -63,-42 -44 -39,-65 -60 -63,41 69 38 -71,52 -54 -55,48 -50 -46 47,"
                                 "49 -45,37 -20 -25 -26 29,-73 -21,8 -11,-12 -45 -23 24 -31,-58 -59,-48 -50 -44 -47,-16 -36 45,-41 -37 38 -39,"
                                 "45 -30 -22,56 59 -11,-65 68 -69 71,-67 68 -63,-11 -60 -5 46,-32 -16 -36,-43 37,49 44 39,-56 -53 55,-51 -52,"
                                 "-25 -28 -31,-67 68 -69 -70 -71,-50 -38 -39,-65 42,-17 18 19 13,-33 45 -14 22,-48 -50 -51 52,17 11 -68 -59,"
                                 "-48 52 -47,33 35 -36,-25 -27,-40 21 -63,-56 57 -62,-56 -53 -54,4 7,42 38 39,49 44,-32 -29 31,-72 67,-16 -13,"
                                 "25 20,5 6 7,49 52 -46,32 -33,57 -54,-9 13 14,-19 -23,16 -13 15,-1 44 -6,56 58 18,-41 -36 39,17 -11 -13,"
                                 "-32 -34 -37 -38,33 -59 28,30 31,-60 -61 62,61 -53 22,57 67 -52,20 14,-59 60 -61,40 55,-73 42 39 -55,18 -12,"
                                 "-73 47,67 -27 -52 22,-33 -15 21 -39,-44,35 36 -39,48 -52 -47,-9 -19 -21 62,-51 35,51 -4,-32 36 37 -31,17 -18,"
                                 "73 9"), 9463672629568,
     [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 14, 15, 17, 18, 19, 20, 21, 22, 24, 25, 26, 27, 28, 29, 31, 32, 33, 34, 35, 38, 39, 41, 42,
      44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 61, 62, 63, 64, 65, 66, 68, 69, 70, 71, 72, 73]),
]


def die(msg):
    sys.exit(f"FAILED: {msg}")


def run(*cmd, **kw):
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=20, **kw)
    return r.returncode, re.sub(r"\x1b\[[0-9;]*m", "", r.stdout), r.stderr


def count(out):
    m = re.search(r"^c s exact arb int (\d+)$", out, re.M)
    return int(m[1]) if m else None


def write(name, text):
    with open(name, "w") as f:
        f.write(text)


def write_bytes(name, data):
    with open(name, "wb") as f:
        f.write(data)


def write_cnf(name, n, cls, proj=None):
    show = "" if proj is None else " ".join(map(str, ["c p show", *proj, 0])) + "\n"
    kind = "" if proj is None else "c t pmc\n"  # for SCPOG
    write(name, f"{kind}p cnf {n} {len(cls)}\n" + show + "".join(" ".join(map(str, c + [0])) + "\n" for c in cls))


def lean(what, want, *files):
    """want: the count, or None if it has to be rejected."""
    rc, out, err = run(LEAN, *files)
    ok = "s CERTIFIED\n" in out
    if (rc, ok, count(out)) != ((0, True, want) if want is not None else (1, False, None)):
        die(f"{what}: Lean checker, expected {want}, exit {rc}:\n{out}{err}")


def own_proof(name, want, *opts):
    """Compiles f.cnf to c with the proof p."""
    rc, out, err = run(GANAK, "--arjun", "0", *opts, "--compile", "c", "--certify", "p", "f.cnf")
    if rc != 0 or count(out) != want:
        die(f"{name}: --certify, exit {rc}:\n{out}{err}")
    return out


def proof_text(name, proof):
    if run(BDNNF, "dump-proof", proof, "p.txt")[0] != 0:
        die(f"{name}: bdnnf dump-proof")
    with open("p.txt") as f:
        return f.read().splitlines()


def scpog_count(path):
    """None: rejected."""
    out = run(SCPOG, "-n", "1", "f.cnf", path)[1]  # it divides by its default for -n, 0
    m = re.search(r"Regular model count = (\d+)\n", out)
    if ("FULL-PROOF SUCCESS" in out and m is not None) == ("ERROR" in out):
        die(f"no verdict of scpog-check:\n{out}")
    return None if "ERROR" in out else int(m[1])


def check_scpog(name, n, cls, want, projected=False):
    """SCPOG's own checker accepts our export, with the right count, and no other one if it is damaged."""
    own_proof(name, want)
    rc, out, err = run(BDNNF, "to-scpog", "c", "--cnf", "f.cnf", "--proof", "p", "g")
    if rc != 0:
        die(f"{name}: bdnnf to-scpog, exit {rc}:\n{out}{err}")
    if scpog_count("g") != want:
        die(f"{name}: scpog-check does not say {want}")
    with open("g") as f:
        lines = f.read().splitlines()
    rejected = {"t": 0, "p": 0, "a": 0}
    for i, line in enumerate(lines):
        p = line.split()
        if p[1] in rejected and p[3] != "0":  # the first literal of a node, or the last hint
            bad = p[:-2] + ["0"] if p[1] == "a" else p[:3] + [str(-int(p[3]))] + p[4:]
            write("bad", "\n".join(lines[:i] + [" ".join(bad)] + lines[i + 1:]) + "\n")
            got = scpog_count("bad")
            if got not in (None, want):
                die(f"{name}: scpog-check says {got}, there are {want}")
            rejected[p[1]] += got is None
    return {"judged": 1, "witness": rejected["t"], "product": rejected["p"], "step": rejected["a"]}


def check_unicert(name, n, cls, want, projected=False):
    """--unicert, with and without Arjun, for a checker that knows only our library. Damaged, it never proves another count."""
    def proven(cert):
        rc, out, err = run(GENERIC, cert, "f.cnf")
        if not out.startswith("PROVEN " if rc == 0 else "REJECTED "):
            die(f"{name}: check-bce, exit {rc}:\n{out}{err}")
        return int(out.split()[1]) if rc == 0 else None
    total = {"zero": want == 0}
    for arjun in ("0", "1"):
        rc, out, err = run(GANAK, "--arjun", arjun, "--unicert", "cert", "f.cnf")
        if rc != 0 or count(out) != want:
            die(f"{name}: --unicert, exit {rc}:\n{out}{err}")
        total["again"] = total.get("again", 0) + ("counting again without blocking them" in out)
        if name.startswith("blocked") and arjun == "0" and "[unicert] bce:" not in out:
            die(f"{name}: --unicert without BCE:\n{out}")
        left = [f for f in os.listdir() if f.startswith("cert.")]
        if left:
            die(f"{name}: --unicert leaves {left}")
        if proven("cert") != want:
            die(f"{name}: check-bce does not prove {want}")
        rc, out, err = run(GANAK, "--arjun", arjun, "--unicert", "cert.gz", "f.cnf")
        if rc != 0 or proven("cert.gz") != want:
            die(f"{name}: --unicert with .gz, exit {rc}:\n{out}{err}")
        os.remove("cert.gz")
        with open("cert") as f:
            lines = f.read().splitlines()
        for i in range(1, len(lines), 1 + len(lines) // 5):  # its last number is another one, or it is not there
            last = re.search(r"\d+(?=\D*$)", lines[i])
            for bad in ([lines[i][:last.start()] + str(int(last[0]) + 1) + lines[i][last.end():]], []):
                write("bad", "\n".join(lines[:i] + bad + lines[i + 1:]) + "\n")
                got = proven("bad")
                if got not in (None, want):
                    die(f"{name}: check-bce proves {got}, there are {want}")
                total["rejected"] = total.get("rejected", 0) + (got is None)
        total["with Arjun" if any(x.startswith("back ") for x in lines) else "without"] = 1
        total["learnt"] = total.get("learnt", 0) + any(re.search(r"(^|:= )learn ", x) for x in lines)
        total["split"] = total.get("split", 0) + any(x.startswith("split ") for x in lines)
        total["unblock"] = total.get("unblock", 0) + any(x.startswith("unblock ") for x in lines)
        total["drop"] = total.get("drop", 0) + any(x.startswith("unblock ") and ",-1]" in x for x in lines)
        # Damaged unblock lines: another clause, or another literal of a clause that has the negated pivot; a clause that leaves the
        # set is another one, or has a hit instead
        ub = [i for i, x in enumerate(lines) if x.startswith("unblock ")]
        for i in ub[:3] + [i for i in ub if ",-1]" in lines[i]][:3]:
            for pat, rep in ((r"\[\[(\d+),", lambda m: f"[[{int(m[1]) + 1},"), (r",\[\[(\d+),(\d+)\]", lambda m: f",[[{m[1]},{int(m[2]) + 1}]"),
                             (r"\[(\d+),-1\]", lambda m: f"[{int(m[1]) + 1},-1]"), (r",-1\]", lambda m: ",0]")):
                bad = re.sub(pat, rep, lines[i], count=1)
                if bad == lines[i]:
                    continue
                write("bad", "\n".join(lines[:i] + [bad] + lines[i + 1:]) + "\n")
                got = proven("bad")
                if got not in (None, want):
                    die(f"{name}: check-bce proves {got}, there are {want}")
                total["rejected"] = total.get("rejected", 0) + (got is None)
        # Damaged weaken lines: another assumed literal, a variable more or less in the witness, or another blocked clause
        wk = [i for i, x in enumerate(lines) if x.startswith("weaken ")]
        total["weaken"] = total.get("weaken", 0) + bool(wk)
        for i in wk[:1] + wk[-1:]:
            for pat, rep in ((r"^(weaken \d+ \[-?)(\d+)", lambda m: f"{m[1]}{int(m[2]) + 1}"),
                             (r"^(weaken \d+ \[[^]]*\] \[[^]]*\] \[)(\d+),", lambda m: m[1]),
                             (r"^(weaken \d+ \[[^]]*\] \[[^]]*\] \[)", lambda m: m[1] + "1,"),
                             (r"^(weaken \d+ \[[^]]*\] \[)(\d+),", lambda m: m[1]),
                             (r"\[\[(\d+),(\d+)\]", lambda m: f"[[{int(m[1]) + 1},{m[2]}]"),
                             (r",\[(\d+),(\d+)\]\]$", lambda m: "]")):
                bad = re.sub(pat, rep, lines[i], count=1)
                if bad == lines[i]:
                    continue
                write("bad", "\n".join(lines[:i] + [bad] + lines[i + 1:]) + "\n")
                got = proven("bad")
                if got not in (None, want):
                    die(f"{name}: check-bce proves {got}, there are {want}")
                total["rejected"] = total.get("rejected", 0) + (got is None)
        os.remove("cert")
    return total


def check_tools(name, n, cls, want, projected=False):
    """The circuit is right, and not for a CNF with fewer models."""
    rejected = 0
    own_proof(name, want)
    rc, out, err = run(BDNNF, "verify", "c", "--cnf", "f.cnf")
    if rc != 0:
        die(f"{name}: bdnnf verify, exit {rc}:\n{out}{err}")
    if want and n and not projected:
        # one clause more, which some of the models violate
        for v in (1, -1):
            write_cnf("more.cnf", n, cls + [[v]])
            fewer = count(run(GANAK, "--arjun", "0", "more.cnf")[1]) != want
            if (run(BDNNF, "verify", "c", "--cnf", "more.cnf")[0] == 1) != fewer:
                die(f"{name}: bdnnf verify is wrong about an additional clause")
            rejected += fewer
        for text in ("0", "1 x 0"):
            write("more.cnf", f"p cnf {n} 1\n{text}\n")
            if run(BDNNF, "verify", "c", "--cnf", "more.cnf")[0] == 0:
                die(f"{name}: bdnnf verify accepts the clause '{text}'")
    return {"rejected": rejected}


def check_lean(name, n, cls, want, projected=False):
    """Ganak's own proof convinces the Lean checker, a damaged one does not."""
    swept = 0
    for states in ("2", "1000"):
        out = own_proof(name, want, "--uncompressed", "--compilestates", states, "--compilecheck", "1")
        swept += int(re.search(r"residual attempts \d+ finished (\d+)", out)[1]) if want else 0
        lean(f"{name}, --compilestates {states}", want, "f.cnf", "c", "p")
    out = own_proof(name, want, "--uncompressed", "--compileframe", "100")
    m = re.search(r"cache hits: (\d+) entries refused: (\d+)", out)
    lean(name, want, "f.cnf", "c", "p")
    rc, out, err = run(LEAN, "f.cnf", "c")
    if rc != 0 or f"c s lower bound {want}\n" not in out:
        die(f"{name}: lower bound, exit {rc}:\n{out}{err}")
    lines = proof_text(name, "p")
    with open("p", "rb") as f:
        if f.read() != to_binary.proof(lines, n, len(cls)):
            die(f"{name}: the text of the proof is not the proof")
    if lines:  # an always true circuit needs no proof
        write_bytes("bad", to_binary.proof([x for x in lines if x.split()[1] != "0"], n, len(cls)))
        lean(f"{name}, empty clause missing", None, "f.cnf", "c", "bad")
    return {"swept": swept, **({"hits": int(m[1]), "refused": int(m[2])} if m else {})}


# variables, clauses, count, projection, and what has to be in arjun's proof
ARJUN = [
    # 3 is a function of 1 and 2 that is used in more clauses
    ("gate", 3, clauses("-1 -2 3,1 -3,2 -3"), 4, [1, 2], r"^d 3 "),
    ("equivalent variables", 4, clauses("1 -2,-1 2,2 3 4"), 4, [1, 2, 3], None),
    ("autarky", 5, clauses("1 2,3 4 5 1,3 -4 5,-3 4 5 2,4 -5 3,-3 -4 5"), 3, [1, 2], r"^d 3 "),
    ("extension", 12, clauses("-8 -7,-11 7 -4,-3 12 4,8 11,3 11 12,-12 7,-10 2 -1 11,6 -10 -11"), None, list(range(1, 11)), r"^q "),
    ("no model", 3, clauses("1 2,1 -2,-1 2,-1 -2"), 0, [1, 3], None),
]


def check_arjun(name, n, cls, want, proj, in_proof):
    """With Arjun on: its proof and that of the circuit together, for this CNF only."""
    found = 0
    for opts in ([], ["--puurabve", "0"], ["--puuraautarky", "0", "--arjunextend", "0"]):
        rc, out, err = run(GANAK, *opts, "--compile", "c", "--uncompressed", "--certify", "p", "f.cnf")
        if rc != 0 or count(out) != want:
            die(f"{name} {opts}: --certify with arjun, exit {rc}, expected {want}:\n{out}{err}")
        lean(f"{name} {opts}", want, "f.cnf", "c", "p", "p.arjun")
        with open("p.arjun") as f:
            proof = f.read()
        found += in_proof is not None and re.search(in_proof, proof, re.M) is not None
        cut = proof[:proof.rindex("\ni ")]
        write("bad", cut + "\n")
        lean(f"{name} {opts}, arjun's proof cut", None, "f.cnf", "c", "p", "bad")
    if in_proof is not None and not found:
        die(f"{name}: no line {in_proof!r} in arjun's proof")
    for i in range(len(cls)):
        changed = cls[:i] + [[-l for l in cls[i]]] + cls[i + 1:]
        write_cnf("other.cnf", n, changed, proj)
        rc, out, err = run(LEAN, "other.cnf", "c", "p", "p.arjun")
        if rc not in (0, 1) or (rc == 0 and count(out) != count(run(GANAK, "--arjun", "0", "other.cnf")[1])):
            die(f"{name}: with clause {i + 1} negated, exit {rc}:\n{out}{err}")


def value(out):
    """The weighted count as (real, imaginary)."""
    m = re.search(r"^c s exact arb (?:frac|int) (\S+)(?: \+ (\S+)i)?$", out, re.M)
    return (Fraction(m[1]), Fraction(m[2] or 0)) if m else None


def times(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


ONE = (Fraction(1), Fraction(0))


def brute(n, cls, proj, weights, scale):
    """weights: literal -> weight. One weight only: that of the other literal is 1 - w."""
    def weight(lit):
        if lit in weights or -lit not in weights:
            return weights.get(lit, ONE)
        return 1 - weights[-lit][0], -weights[-lit][1]
    shown = list(range(1, n + 1)) if proj is None else proj
    total, seen = (Fraction(0), Fraction(0)), set()
    for bits in itertools.product((False, True), repeat=n):
        cube = tuple(v if bits[v - 1] else -v for v in shown)
        if cube in seen or not all(any(bits[abs(x) - 1] == (x > 0) for x in c) for c in cls):
            continue
        seen.add(cube)
        prod = scale
        for lit in cube:
            prod = times(prod, weight(lit))
        total = plus(total, prod)
    return total


def random_weights(rng, n, cpx):
    """The lines for the CNF, and the weights by literal."""
    lines, weights = [], {}

    def number():
        a, b = rng.randint(-9, 9), rng.randint(1, 9)
        return rng.choice([(f"{a}/{b}", Fraction(a, b)), (f"{a / 10}", Fraction(a, 10)), (f"{a}", Fraction(a)), (f"{a}e-2", Fraction(a, 100)),
                           ("0", Fraction(0)), ("1", Fraction(1))])

    def weight():
        (s, x), (t, y) = number(), number()
        if not cpx:
            return s, (x, Fraction(0))
        return f"{s} + {t}i", (x, y)
    for v in range(1, n + 1):
        for lit in rng.choice([[v], [-v], [v, -v], [-v, v], []]):
            s, w = weight()
            lines.append(f"c p weight {lit} {s} 0\n")
            weights[lit] = w
    scale = ONE
    if rng.randrange(3) == 0:
        s, scale = weight()
        lines.append(f"c MUST MULTIPLY BY {s} 0\n")
    return lines, weights, scale


def check_weights():
    """The circuit and its proof are for any weights: Ganak, the Lean checker and brute force agree."""
    rng = random.Random(1)
    cases = [(*c[:4], None) for c in CASES] + PROJECTED + [c[:5] for c in ARJUN]
    cases = [c for c in cases if c[1] <= 12]
    nonzero = 0
    for (name, n, cls, _, proj), mode in itertools.product(cases, (1, 2)):
        made = [random_weights(rng, n, mode == 2) for _ in range(3)]
        for i, (lines, weights, scale) in enumerate(made):
            write_cnf(f"w{i}.cnf", n, cls, proj)
            with open(f"w{i}.cnf") as f:
                text = f.read().replace("c t pmc", "c t wpmc")
            write(f"w{i}.cnf", text + "".join(lines))
        wants = [brute(n, cls, proj, w, s) for _, w, s in made]
        nonzero += sum(w != (0, 0) for w in wants)
        for arjun in ("0", "1"):
            rc, out, err = run(GANAK, "--arjun", arjun, "--mode", str(mode), "--compile", "c", "--uncompressed", "--certify", "p", "w0.cnf")
            if rc != 0 or value(out) != wants[0]:
                die(f"{name}, --mode {mode} --arjun {arjun}: exit {rc}, expected {wants[0]}:\n{out}{err}")
            proofs = ["p"] + (["p.arjun"] if arjun == "1" else [])
            for i, want in enumerate(wants):
                rc, out, err = run(LEAN, f"w{i}.cnf", "c", *proofs)
                if rc != 0 or "s CERTIFIED\n" not in out or value(out) != want:
                    die(f"{name}, --mode {mode} --arjun {arjun}, weights {i}: exit {rc}, expected {want}:\n{out}{err}")
    for files in (["w0.cnf", "c"], ["--count", "w0.cnf", "p"]):
        rc, out, err = run(LEAN, *files)
        if rc != 2 or "weights" not in err:
            die(f"weights without the proof of a circuit, exit {rc}:\n{out}{err}")
    write("f.cnf", "p cnf 2 1\n1 2 0\n")
    for mode, opts in (("1", []), ("4", ["--compile", "c", "--uncompressed"])):
        rc, _, err = run(GANAK, "--mode", mode, *opts, "--certify", "p", "f.cnf")
        if rc == 0 or "ERROR: --certify" not in err:
            die(f"--mode {mode} {opts} is not refused, exit {rc}:\n{err}")
    if nonzero < len(cases):
        die(f"only {nonzero} counts are not 0")
    print(f"{len(cases)} CNFs OK, {nonzero} counts not 0")


PROVERS = ["sat", "blocks", "domains", "labels", "placement", "circuit", "control", "parity", "inputs", "join", "relations", "solutions"]


def check_count(name, n, cls, want, proj=None):
    total = {}
    for prover in PROVERS:
        for k, v in check_prover(f"{name}, {prover}", prover, n, cls, want, proj).items():
            total[k] = total.get(k, 0) + v
    return total


def check_prover(name, prover, n, cls, want, proj):
    """A count without a circuit: ganak's proof convinces the Lean checker, for another CNF it does not."""
    if os.path.exists("p"):
        os.remove("p")
    rc, out, err = run(GANAK, "--arjun", "0", "--certify", "p", "--prover", prover, "f.cnf")
    if rc != 0:
        if os.path.exists("p") or "ERROR: --certify" not in err:
            die(f"{name}: ganak --certify, exit {rc}:\n{out[-500:]}{err[-500:]}")
        return {"declined": 1}
    if count(out) != want:
        die(f"{name}: ganak --certify counts {count(out)} instead of {want}")

    def proven():
        rc, out, err = run(LEAN, "--count", "f.cnf", "p")
        if rc not in (0, 1) or (rc == 0) != ("s CERTIFIED COUNT\n" in out):
            die(f"{name}: certify --count, exit {rc}:\n{out}{err}")
        return count(out) if rc == 0 else None

    if (got := proven()) != want:
        die(f"{name}: the Lean checker proves {got} instead of {want}")
    rejected = 0
    for i in range(0, len(cls), 1 + len(cls) // 2):
        changed = cls[:i] + [[-l for l in cls[i]]] + cls[i + 1:]
        write_cnf("f.cnf", n, changed, proj)
        got = proven()
        rejected += got is None
        if got is not None and got != count(run(GANAK, "--arjun", "0", "f.cnf")[1]):
            die(f"{name}: with clause {i + 1} changed the Lean checker proves {got}")
    shown = list(range(1, n + 1)) if proj is None else proj
    for v in {1, n} if n else ():
        other = sorted({*shown} ^ {v})
        write_cnf("f.cnf", n, cls, other)
        got = proven()
        if got is not None and got != count(run(GANAK, "--arjun", "0", "f.cnf")[1]):
            die(f"{name}: with projection {other} the Lean checker proves {got}")
    write_cnf("f.cnf", n, cls, proj)
    return {prover: 1, "rejected": rejected, **({} if proj is None else {"projected": 1})}


def check_projection(n, cls):
    """With a longer or shorter show line, the same circuit and proof never give a wrong count."""
    with open("f.cnf") as f:
        shown = [int(x) for x in f.readlines()[1].split()[3:-1]]
    others = [None] + ([shown[1:]] if shown else []) + [sorted({*shown, v}) for v in range(1, n + 1) if v not in shown][:2]
    rejected = 0
    for proj in others:
        write_cnf("other.cnf", n, cls, proj)
        want = count(run(GANAK, "--arjun", "0", "other.cnf")[1])
        rc, out, err = run(LEAN, "other.cnf", "c", "p")
        if rc not in (0, 1) or (rc == 0 and count(out) != want):
            die(f"Lean checker, projection {proj} instead of {shown}, expected {want}, exit {rc}:\n{out}{err}")
        rejected += rc
    return rejected


def check_messages():
    """The Lean checker names the first wrong step, and what is wrong with it."""
    write_cnf("f.cnf", 2, [[1, 2]])
    if run(GANAK, "--arjun", "0", "--compile", "c", "--uncompressed", "f.cnf")[0] != 0:
        die("messages: no circuit")
    rc, _, err = run(BDNNF, "dump", "c", "t")
    if rc != 0 or not re.search(r"^c o wrote t: 2 vars, \d+ AND nodes, \d+ OR nodes with \d+ arcs, \d+ bytes$", err, re.M):
        die(f"messages: bdnnf dump, exit {rc}:\n{err}")
    for proof, message in [
        ("2 1 2 0 1 0", "the proof does not end in the empty clause"),
        ("2 1 2 0 9 0", "step 2: hint 2 does not exist"),
        ("1 d 1 0\n2 1 2 0 1 0", "step 2: hint 1 does not exist"),
        ("2 1 0 1 0", "step 2: [1] does not follow from its hints: no conflict after the last hint"),
        ("2 0 1 0", "step 2: [] does not follow from its hints: hint 1, [1 2], is not a unit: [1 2] is left"),
        ("2 n 99 0 0", "step 2: the circuit has no node 99"),
        ("2 n 2 99 0", "step 2: node 2 has no arc 99"),
    ]:
        write_bytes("bad", to_binary.proof(proof.split("\n"), 2, 1))
        got, out, err = run(LEAN, "f.cnf", "c", "bad")
        if got != 1 or message not in out + err:
            die(f"proof {proof!r}: the Lean checker should say '{message}', exit {got}:\n{out}{err}")
    for node, message in [
        ("2 and units 1 free 1 2", "two parts of an AND share a variable"),
        ("2 or 1 -> T ; 2 -> T", "two arcs of an OR do not exclude each other"),
    ]:
        write_bytes("bad", to_binary.circuit([node, "root 2"]))
        got, out, err = run(LEAN, "f.cnf", "bad")
        if got != 1 or f"node 2 of the circuit is wrong: {message}" not in out:
            die(f"circuit {node!r}: the Lean checker should say '{message}', exit {got}:\n{out}{err}")


def check_gzip():
    """A gzipped CNF gives the same proof; a cut or damaged one is refused."""
    n, cls, want = next(c[1:] for c in CASES if c[0] == "mixed")
    write_cnf("f.cnf", n, cls)
    own_proof("plain", want, "--uncompressed")
    with open("p", "rb") as f:
        plain = f.read()
    with open("f.cnf", "rb") as f:
        text = f.read()
    zipped = gzip.compress(text)
    for name, data, good in [("whole", zipped, True), ("cut", zipped[:-9], False),
                             ("damaged", zipped[:-8] + bytes([zipped[-8] ^ 1]) + zipped[-7:], False)]:
        with open("f.cnf.gz", "wb") as f:
            f.write(data)
        rc, out, err = run(BDNNF, "verify", "c", "--cnf", "f.cnf.gz")
        if good and f"the {len(cls)} clauses" not in out:
            die(f"{name} gzip file: bdnnf verify did not check all clauses:\n{out}{err}")
        if (rc == 0) != good:
            die(f"{name} gzip file: bdnnf verify, exit {rc}:\n{out}{err}")
        if os.path.exists(LEAN):
            rc, out, err = run(LEAN, "f.cnf.gz", "c", "p")
            if (rc, count(out)) != ((0, want) if good else (2, None)):
                die(f"{name} gzip file: Lean checker, exit {rc}:\n{out}{err}")
        rc, out, err = run(GANAK, "--arjun", "0", "--compile", "c2", "--certify", "p2", "f.cnf.gz")
        if (rc == 0) != good:
            die(f"{name} gzip file: ganak --certify, exit {rc}:\n{out}{err}")
        if good:
            with open("p2", "rb") as f:
                if f.read() != plain:
                    die("the gzipped CNF gives another proof")


def check_binary():
    """Cut or changed anywhere, a binary proof is read as something else or refused, no crash."""
    n, cls, want = next(c[1:] for c in CASES if c[0] == "mixed")
    write_cnf("f.cnf", n, cls)
    own_proof("binary", want, "--uncompressed")
    with open("p", "rb") as f:
        good = f.read()
    refused = 0
    for i in range(8, len(good)):
        for bad in (good[:i], good[:i] + bytes([good[i] ^ 0x81]) + good[i + 1:]):
            write_bytes("bad", bad)
            rc, out, err = run(LEAN, "f.cnf", "c", "bad")
            if rc not in (0, 1, 2) or (rc == 0 and (count(out) != want or len(bad) < len(good))):
                die(f"binary proof damaged at byte {i}: exit {rc}:\n{out}{err}")
            refused += rc != 0
    if refused < len(good):
        die(f"only {refused} damaged binary proofs were refused")


def check_binary_circuit():
    """The same for the circuit: never another count. A compressed one is refused."""
    n, cls, want = next(c[1:] for c in CASES if c[0] == "mixed")
    write_cnf("f.cnf", n, cls)
    own_proof("binary circuit", want, "--uncompressed")
    with open("c", "rb") as f:
        good = f.read()
    start = 16 + int.from_bytes(good[12:16], "little")
    refused = 0
    for i in range(start, len(good)):
        for bad in (good[:i], good[:i] + bytes([good[i] ^ 0x81]) + good[i + 1:], good[:i] + bytes([good[i] ^ 3]) + good[i + 1:]):
            write_bytes("bad", bad)
            rc, out, err = run(LEAN, "f.cnf", "bad", "p")
            if rc not in (0, 1, 2) or (rc == 0 and count(out) != want):
                die(f"binary circuit damaged at byte {i}: exit {rc}:\n{out}{err}")
            refused += rc != 0
    if refused < len(good) - start:
        die(f"only {refused} damaged binary circuits were refused")
    write_bytes("bad", good[:start + 1] + b"\1" + good[start + 2:])
    rc, out, err = run(LEAN, "f.cnf", "bad", "p")
    if rc != 2 or "--uncompressed" not in err:
        die(f"compressed circuit: exit {rc}:\n{out}{err}")


def check_long_lists():
    """No recursion over the nodes, clauses or steps: 100,000 of each in a 256 KB stack."""
    import resource
    k = 100000
    write("f.cnf", f"p cnf 1 {k}\n" + "1 0\n" * k)
    write_bytes("c", to_binary.circuit([f"{i + 2} and units 1" for i in range(k)] + [f"root {k + 1}"]))
    steps = [f"{k + 1} n {k + 1} 0 0", f"{k + 2} r 0"] + [f"{k + 3 + i} 1 0 1 0" for i in range(k)]
    write_bytes("p", to_binary.proof(steps + [f"{2 * k + 3} 0 1 {k + 1} {k + 2} 0"], 1, k))

    def small_stack():
        resource.setrlimit(resource.RLIMIT_STACK, (256 * 1024, resource.getrlimit(resource.RLIMIT_STACK)[1]))
    rc, out, err = run(LEAN, "f.cnf", "c", "p", preexec_fn=small_stack)
    if rc != 0 or count(out) != 1:
        die(f"long lists: exit {rc}:\n{out[-500:]}{err[-500:]}")


def main():
    if MODE in ("lean", "arjun", "weights", "count") and not os.path.exists(LEAN):
        print("SKIPPED: no Lean checker, build it with: cd lean && lake build")
        sys.exit(SKIP)
    if MODE == "scpog" and not os.path.exists(SCPOG):
        print("SKIPPED: no scpog-check, configure with -DSCPOG_DIR=<checkout of github.com/rebryant/scpog>")
        sys.exit(SKIP)
    if MODE == "unicert" and not os.path.exists(GENERIC):
        print("SKIPPED: no check-bce, configure with -DPROOF_LANGUAGE_DIR=<checkout of github.com/chris-ai1/model-counting-proof-language>")
        sys.exit(SKIP)
    if MODE == "arjun":
        with tempfile.TemporaryDirectory() as d:
            os.chdir(d)
            for name, n, cls, want, proj, in_proof in ARJUN:
                write_cnf("f.cnf", n, cls, proj)
                if want is None:
                    want = count(run(GANAK, "--arjun", "0", "f.cnf")[1])
                check_arjun(name, n, cls, want, proj, in_proof)
            os.chdir("/")
        print(f"{len(ARJUN)} CNFs OK")
        return
    if MODE == "weights":
        with tempfile.TemporaryDirectory() as d:
            os.chdir(d)
            check_weights()
            os.chdir("/")
        return
    check = {"tools": check_tools, "lean": check_lean, "scpog": check_scpog, "unicert": check_unicert, "count": check_count}[MODE]
    total = {}
    with tempfile.TemporaryDirectory() as d:
        os.chdir(d)
        cases = [(*c, None) for c in CASES + (COUNTED if MODE == "count" else [])] + PROJECTED + (BLOCKED + UNICERT + HOLES if MODE == "unicert" else [])
        for name, n, cls, want, proj in cases:
            write_cnf("f.cnf", n, cls, proj)
            if want is None:
                want = count(run(GANAK, "--arjun", "0", "--cache", "0", "f.cnf")[1])
            args = () if proj is None else (proj,) if MODE == "count" else (True,)
            for k, v in check(name, n, cls, want, *args).items():
                total[k] = total.get(k, 0) + v
            if MODE == "lean" and proj is not None and want:
                total["wrong projection"] = total.get("wrong projection", 0) + check_projection(n, cls)
        if MODE == "lean":
            check_long_lists()
            check_messages()
            check_binary()
            check_binary_circuit()
        if MODE == "tools":
            check_gzip()
        os.chdir("/")
    print(f"{len(cases)} CNFs OK, {total}")
    # otherwise the CNFs above no longer test what they are for
    if not all(total.get(k) for k in {"tools": ["rejected"], "lean": ["hits", "swept", "wrong projection"], "scpog": ["witness", "product", "step"], "unicert": ["with Arjun", "without", "learnt", "split", "zero", "rejected", "unblock", "drop", "weaken"], "count": [*PROVERS, "rejected", "projected"]}[MODE]):
        die("nothing was learnt, cached, swept or judged")


main()
