#!/usr/bin/env python3
"""End-to-end test of certified counting. Usage: certify.py tools|lean GANAK BDNNF [LEAN_CHECKER]"""

import os
import re
import subprocess
import sys
import tempfile

SKIP = 77
MODE, GANAK, BDNNF = sys.argv[1:4]
LEAN = sys.argv[4] if len(sys.argv) > 4 else ""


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
] + [(f"generated {s}", *generated(s), None) for s in range(1, 13)]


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


def write_cnf(name, n, cls):
    write(name, f"p cnf {n} {len(cls)}\n" + "".join(" ".join(map(str, c + [0])) + "\n" for c in cls))


def lean(what, want, *files):
    """want: the count, or None if it has to be rejected."""
    rc, out, err = run(LEAN, *files)
    ok = "s CERTIFIED\n" in out
    if (rc, ok, count(out)) != ((0, True, want) if want is not None else (1, False, None)):
        die(f"{what}: Lean checker, expected {want}, exit {rc}:\n{out}{err}")


def check_tools(name, n, cls, want):
    """The circuit is right, every learnt clause follows, and damage is noticed."""
    rc, out, err = run(GANAK, "--arjun", "0", "--compile", "c", "--lrat", "p", "f.cnf")
    if rc != 0 or count(out) != want:
        die(f"{name}: --lrat, exit {rc}:\n{out}{err}")
    rc, out, err = run(BDNNF, "certify", "c", "--cnf", "f.cnf")
    if rc != 0 or count(out) != want:
        die(f"{name}: bdnnf certify, exit {rc}:\n{out}{err}")
    rc, out, err = run(BDNNF, "lrat", "p", "--cnf", "f.cnf")
    if rc != 0 or "s VERIFIED\n" not in out:
        die(f"{name}: bdnnf lrat, exit {rc}:\n{out}{err}")
    steps = int(re.search(r"^c steps (\d+)", out, re.M)[1])
    if steps:
        with open("p") as f:
            lines = f.read().splitlines()
        i = next(i for i, line in enumerate(lines) if line.split()[1] != "d")
        lines[i] = " ".join(lines[i].split()[:-2] + ["0"])
        write("bad", "\n".join(lines) + "\n")
        if run(BDNNF, "lrat", "bad", "--cnf", "f.cnf")[0] != 1:
            die(f"{name}: bdnnf lrat accepts a missing hint")
    if want and n:
        # one clause more, which some of the models violate
        for v in (1, -1):
            write_cnf("more.cnf", n, cls + [[v]])
            fewer = count(run(GANAK, "--arjun", "0", "more.cnf")[1]) != want
            if (run(BDNNF, "certify", "c", "--cnf", "more.cnf")[0] == 1) != fewer:
                die(f"{name}: bdnnf certify is wrong about an additional clause")
    return {"steps": steps}


def check_lean(name, n, cls, want):
    """Ganak's own proof convinces the Lean checker, a damaged one does not."""
    rc, out, err = run(GANAK, "--arjun", "0", "--compile", "c", "--certify", "p", "f.cnf")
    if rc != 0 or count(out) != want:
        die(f"{name}: --certify, exit {rc}:\n{out}{err}")
    m = re.search(r"cache hits: (\d+) entries refused: (\d+)", out)
    if run(BDNNF, "dump", "c", "t")[0] != 0:
        die(f"{name}: bdnnf dump")
    if run(BDNNF, "certify", "c", "--cnf", "f.cnf", "--proof", "sat.p")[0] != 0:
        die(f"{name}: bdnnf certify --proof")
    lean(f"{name}, proof from the SAT solver", want, "f.cnf", "t", "sat.p")
    if want:
        lean(name, want, "f.cnf", "t", "p")
    rc, out, err = run(LEAN, "f.cnf", "t")
    if rc != 0 or f"c s lower bound {want}\n" not in out:
        die(f"{name}: lower bound, exit {rc}:\n{out}{err}")
    with open("p" if want else "sat.p") as f:
        lines = f.read().splitlines()
    if lines:
        write("bad", "".join(x + "\n" for x in lines if x.split()[1] != "0"))
        lean(f"{name}, empty clause missing", None, "f.cnf", "t", "bad")
    return {"hits": int(m[1]), "refused": int(m[2])} if m else {}


def check_long_lists():
    """No recursion over the nodes, clauses or steps: 100,000 of each in a 256 KB stack."""
    import resource
    k = 100000
    write("f.cnf", f"p cnf 1 {k}\n" + "1 0\n" * k)
    write("t", "".join(f"{i + 2} and units 1\n" for i in range(k)) + f"root {k + 1}\n")
    steps = [f"{k + 1} n {k + 1} 0 0", f"{k + 2} r 0"] + [f"{k + 3 + i} 1 0 1 0" for i in range(k)]
    write("p", "\n".join(steps + [f"{2 * k + 3} 0 1 {k + 1} {k + 2} 0"]) + "\n")

    def small_stack():
        resource.setrlimit(resource.RLIMIT_STACK, (256 * 1024, resource.getrlimit(resource.RLIMIT_STACK)[1]))
    rc, out, err = run(LEAN, "f.cnf", "t", "p", preexec_fn=small_stack)
    if rc != 0 or count(out) != 1:
        die(f"long lists: exit {rc}:\n{out[-500:]}{err[-500:]}")


def main():
    if MODE == "lean" and not os.path.exists(LEAN):
        print("SKIPPED: no Lean checker, build it with: cd lean && lake build")
        sys.exit(SKIP)
    total = {}
    with tempfile.TemporaryDirectory() as d:
        os.chdir(d)
        for name, n, cls, want in CASES:
            write_cnf("f.cnf", n, cls)
            if want is None:
                want = count(run(GANAK, "--arjun", "0", "--cache", "0", "f.cnf")[1])
            for k, v in (check_lean if MODE == "lean" else check_tools)(name, n, cls, want).items():
                total[k] = total.get(k, 0) + v
        if MODE == "lean":
            check_long_lists()
        os.chdir("/")
    print(f"{len(CASES)} CNFs OK, {total}")
    # otherwise the CNFs above no longer test what they are for
    if not all(total.get(k) for k in (["hits"] if MODE == "lean" else ["steps"])):
        die("nothing was learnt or cached")


main()
