#!/usr/bin/env python3
"""End-to-end test of certified counting. Usage: certify.py tools|lean|count|cpog GANAK BDNNF LEAN_CHECKER CPOG_CHECK"""

import gzip
import os
import re
import subprocess
import sys
import tempfile

SKIP = 77
MODE, GANAK, BDNNF, LEAN, CPOG = sys.argv[1:6]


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
           ("wide gates", 8, clauses("1 2 3 4,5 6 7 8,-6 -5,-7 -5,-7 -6,-8 -5,-8 -6,-8 -7"), None),
           ("placement", 27, clauses("-25 -12,5 1 4,-20 -26,15 27 11,-7 -23,13 19 18,26 15 17,2 22 25,16 8 7,11 24 7,-17 -10,2 8 6,4 9 18,10 4 6,-18 -4,-17 -3,-22 -23,-16 -12,23 7 22,21 16 14,19 5 24,-2 -6,-27 -11,-19 -24,14 24 9,-16 -25,13 25 26,-5 -24,-15 -27,-1 -14,27 23 5,1 14 13,21 26 20,15 22 19,-22,-21 -26,-7 -22,11 21 3,12 23 6,-20 -21,3 8 9,20 10 27,-3 -10,-13 -14,-1 -13,-8 -2,-15 -11,12 16 25,-4 -9,1 20 12,-9 -18,17 10 3,-6 -8,-19 -5,2 18 17"), None)]

# the same with a projection
PROJECTED = [
    ("projected or", 2, clauses("1 2"), 2, [1]),
    ("nothing shown", 3, clauses("1 2,-2 3"), 1, []),
    ("nothing shown, unsat", 2, clauses("1 2,1 -2,-1 2,-1 -2"), 0, []),
    ("a shown variable is implied", 4, clauses("3 4,3 -4,-3 1 2"), 3, [1, 2, 3]),
    ("no witness for some", 4, clauses("1 3 4,1 3 -4,1 -3 4,1 -3 -4,2 3"), 2, [1, 2]),
    ("components share nothing shown", 6, clauses("1 5,-5 2,3 6,-6 4"), 9, [1, 2, 3, 4]),
] + [(f"projected {s}", n, cls, None, [v for v in range(1, n + 1) if (v * 7 + s) % 5 < 3])
     for s in range(21, 25) for n, cls in [generated(s)]]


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


def write_cnf(name, n, cls, proj=None):
    show = "" if proj is None else " ".join(map(str, ["c p show", *proj, 0])) + "\n"
    write(name, f"p cnf {n} {len(cls)}\n" + show + "".join(" ".join(map(str, c + [0])) + "\n" for c in cls))


def lean(what, want, *files):
    """want: the count, or None if it has to be rejected."""
    rc, out, err = run(LEAN, *files)
    ok = "s CERTIFIED\n" in out
    if (rc, ok, count(out)) != ((0, True, want) if want is not None else (1, False, None)):
        die(f"{what}: Lean checker, expected {want}, exit {rc}:\n{out}{err}")


def verify(what, message, *args):
    """A bdnnf verify-* command: message is None if all is fine, else part of what it says is wrong."""
    rc, out, err = run(BDNNF, *args)
    if message is None:
        if rc != 0 or "s VERIFIED\n" not in out:
            die(f"{what}: bdnnf {args[0]}, exit {rc}:\n{out}{err}")
    elif rc != 1 or not out.startswith("s NOT VERIFIED\nc ") or message not in out:
        die(f"{what}: bdnnf {args[0]} should say '{message}', exit {rc}:\n{out}{err}")
    return out


def own_proof(name, want, *opts):
    """Compiles f.cnf to c with the proof p, from the SAT solver if there are no models."""
    rc, out, err = run(GANAK, "--arjun", "0", *opts, "--compile", "c", "--certify", "p", "f.cnf")
    if rc != 0 or count(out) != want:
        die(f"{name}: --certify, exit {rc}:\n{out}{err}")
    if run(BDNNF, "certify", "c", "--cnf", "f.cnf", "--proof", "sat.p")[0] != 0:
        die(f"{name}: bdnnf certify --proof")
    if want == 0:
        os.replace("sat.p", "p")
    return out


def proof_text(name, proof):
    if run(BDNNF, "dump-proof", proof, "p.txt")[0] != 0:
        die(f"{name}: bdnnf dump-proof")
    with open("p.txt") as f:
        return f.read().splitlines()


def trimmed(name, proof):
    """Writes q; returns how many steps were dropped. Nothing is left to drop then."""
    kept = []
    for src, dst in ((proof, "q"), ("q", "q2")):
        rc, out, err = run(BDNNF, "trim-proof", src, "--cnf", "f.cnf", dst)
        m = re.fullmatch(r"c steps (\d+) kept (\d+)\n", out)
        if rc != 0 or not m:
            die(f"{name}: bdnnf trim-proof, exit {rc}:\n{out}{err}")
        kept.append((int(m[1]), int(m[2])))
    with open("q", "rb") as f, open("q2", "rb") as g:
        if kept[1] != (kept[0][1],) * 2 or f.read() != g.read():
            die(f"{name}: a trimmed proof was trimmed again: {kept}")
    out = verify(f"{name}, {proof} trimmed", None, "verify-proof", "q", "--cnf", "f.cnf", "--circuit", "c")
    if " unused 0 " not in out:
        die(f"{name}: unused steps are left:\n{out}")
    return kept[0][0] - kept[0][1]


def to_cpog(name, proof):
    rc, out, err = run(BDNNF, "to-cpog", "c", "--cnf", "f.cnf", "--proof", proof, "g")
    if rc != 0:
        die(f"{name}: bdnnf to-cpog, exit {rc}:\n{out}{err}")


def check_cpog(name, n, cls, want):
    """CPOG's own checker accepts our export, with the right count, and rejects a damaged one."""
    if n == 0 and want == 0:
        return {}
    own_proof(name, want)
    for proof in ["p"] + (["sat.p"] if want else []):
        to_cpog(name, proof)
        rc, out, err = run(CPOG, "f.cnf", "g")
        if rc != 0 or "FULL-PROOF SUCCESS" not in out or f"Regular model count = {want}\n" not in out:
            die(f"{name}: cpog-check on {proof}, expected {want}, exit {rc}:\n{out}{err}")
    with open("g") as f:
        lines = f.read().splitlines()
    dels = [i for i, line in enumerate(lines) if line[0] == "d"]
    if not dels:
        return {}
    write("bad", "\n".join(lines[:dels[-1]] + lines[dels[-1] + 1:]) + "\n")
    rc, out, err = run(CPOG, "f.cnf", "bad")
    if "FULL-PROOF SUCCESS" in out:
        die(f"{name}: cpog-check accepts a clause that was not deleted")
    return {"judged": 1}


def check_tools(name, n, cls, want, projected=False):
    """The circuit is right, every learnt clause follows, and damage is noticed."""
    rc, out, err = run(GANAK, "--arjun", "0", "--compile", "c", "--lrat", "p", "f.cnf")
    if rc != 0 or count(out) != want:
        die(f"{name}: --lrat, exit {rc}:\n{out}{err}")
    rc, out, err = run(BDNNF, "certify", "c", "--cnf", "f.cnf")
    if rc != 0 or count(out) != want:
        die(f"{name}: bdnnf certify, exit {rc}:\n{out}{err}")
    out = verify(name, None, "verify-proof", "p", "--cnf", "f.cnf")
    steps = int(re.search(r"^c steps (\d+)", out, re.M)[1])
    if steps:
        with open("p") as f:
            lines = f.read().splitlines()
        i = next(i for i, line in enumerate(lines) if line.split()[1] != "d")
        lines[i] = " ".join(lines[i].split()[:-2] + ["0"])
        write("bad", "\n".join(lines) + "\n")
        verify(name, "not implied by its hints", "verify-proof", "bad", "--cnf", "f.cnf")
    if want and n and not projected:
        # one clause more, which some of the models violate
        for v in (1, -1):
            write_cnf("more.cnf", n, cls + [[v]])
            fewer = count(run(GANAK, "--arjun", "0", "more.cnf")[1]) != want
            if (run(BDNNF, "certify", "c", "--cnf", "more.cnf")[0] == 1) != fewer:
                die(f"{name}: bdnnf certify is wrong about an additional clause")
    own_proof(name, want)
    dropped = 0
    for proof in ["p"] + (["sat.p"] if want else []):
        dropped += trimmed(name, proof)
        verify(f"{name}, {proof}", None, "verify-proof", proof, "--cnf", "f.cnf", "--circuit", "c")
        if n and not projected:
            to_cpog(name, proof)
            if count(verify(name, None, "verify-cpog", "g", "--cnf", "f.cnf")) != want:
                die(f"{name}: verify-cpog has another count than {want}")
    return {"steps": steps, "dropped": dropped}


def check_lean(name, n, cls, want, projected=False):
    """Ganak's own proof convinces the Lean checker, a damaged one does not."""
    swept = 0
    for states in ("2", "1000"):
        out = own_proof(name, want, "--compilestates", states, "--compilecheck", "1")
        swept += int(re.search(r"residual attempts \d+ finished (\d+)", out)[1]) if want else 0
        if run(BDNNF, "dump", "c", "t")[0] != 0:
            die(f"{name}: bdnnf dump")
        lean(f"{name}, --compilestates {states}", want, "f.cnf", "t", "p")
    out = own_proof(name, want)
    m = re.search(r"cache hits: (\d+) entries refused: (\d+)", out)
    if run(BDNNF, "dump", "c", "t")[0] != 0:
        die(f"{name}: bdnnf dump")
    lean(name, want, "f.cnf", "t", "p")
    if want:
        lean(f"{name}, proof from the SAT solver", want, "f.cnf", "t", "sat.p")
    rc, out, err = run(LEAN, "f.cnf", "t")
    if rc != 0 or f"c s lower bound {want}\n" not in out:
        die(f"{name}: lower bound, exit {rc}:\n{out}{err}")
    # an always true circuit needs no proof
    trimmed(name, "p")
    lean(f"{name}, trimmed", want, "f.cnf", "t", "q")
    lines = proof_text(name, "p")
    if lines:
        lean(f"{name}, the proof as text", want, "f.cnf", "t", "p.txt")
        write("bad", "".join(x + "\n" for x in lines if x.split()[1] != "0"))
        lean(f"{name}, empty clause missing", None, "f.cnf", "t", "bad")
    return {"swept": swept, **({"hits": int(m[1]), "refused": int(m[2])} if m else {})}


PROVERS = ["blocks", "domains", "labels", "placement", "circuit", "control", "parity", "inputs", "relations", "search"]


def check_count(name, n, cls, want):
    total = {}
    for prover in PROVERS:
        for k, v in check_prover(f"{name}, {prover}", prover, n, cls, want).items():
            total[k] = total.get(k, 0) + v
    return total


def check_prover(name, prover, n, cls, want):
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
        write_cnf("f.cnf", n, changed)
        got = proven()
        rejected += got is None
        if got is not None and got != count(run(GANAK, "--arjun", "0", "f.cnf")[1]):
            die(f"{name}: with clause {i + 1} changed the Lean checker proves {got}")
    write_cnf("f.cnf", n, cls, list(range(1, n)))
    if n and proven() is not None:
        die(f"{name}: certify --count accepts a projected CNF")
    write_cnf("f.cnf", n, cls)
    return {prover: 1, "rejected": rejected}


def check_projection(n, cls):
    """With a longer or shorter show line, the same circuit and proof never give a wrong count."""
    with open("f.cnf") as f:
        shown = [int(x) for x in f.readlines()[1].split()[3:-1]]
    others = [None] + ([shown[1:]] if shown else []) + [sorted({*shown, v}) for v in range(1, n + 1) if v not in shown][:2]
    rejected = 0
    for proj in others:
        write_cnf("other.cnf", n, cls, proj)
        if run(BDNNF, "certify", "c", "--cnf", "other.cnf")[0] == 0:
            die(f"bdnnf certify accepts the projection {proj} for a circuit with {shown}")
        want = count(run(GANAK, "--arjun", "0", "other.cnf")[1])
        rc, out, err = run(LEAN, "other.cnf", "t", "p")
        if rc not in (0, 1) or (rc == 0 and count(out) != want):
            die(f"Lean checker, projection {proj} instead of {shown}, expected {want}, exit {rc}:\n{out}{err}")
        rejected += rc
    return rejected


def check_messages():
    """Each kind of damage to a proof and to a CPOG file is named."""
    write_cnf("f.cnf", 2, [[1, 2]])
    if run(GANAK, "--arjun", "0", "--compile", "c", "f.cnf")[0] != 0:
        die("messages: no circuit")
    write("bad", "5 1 2 0 1 0\n6 1 2 0 4 0\n7 0 5 0\n")
    rc, _, err = run(BDNNF, "trim-proof", "bad", "--cnf", "f.cnf", "q")
    if rc != 1 or "no step has the ID 4" not in err:
        die(f"trim-proof with a hint that does not exist, exit {rc}:\n{err}")
    with_circuit = ("--cnf", "f.cnf", "--circuit", "c")
    for proof, message in [
        ("5 1 2 0 1 0\n6 d 5 0", None),
        ("5 1 2 0 1", "line 1: the line ends too early"),
        ("5 1 x 0 1 0", "line 1: not a number"),
        ("5 1 2 0 1 0 7", "line 1: text after the end"),
        ("5 q 0", "line 1: unknown step 'q'"),
        ("5 1 2 0 -1 0", "line 1: negative ID"),
        ("5 1 99999999999 0 1 0", "line 1: literal too large"),
        ("5 1 2 0 1 0\n5 1 2 0 1 0", "line 2: ID 5 does not grow"),
        ("5 1 3 0 1 0", "line 1: no variable or node for literal 3"),
        ("5 1 2 0 4 0", "hint 4 does not exist"),
        ("1 d 1 0\n5 1 2 0 1 0", "line 2: clause 5 is not implied by its hints: hint 1 does not exist"),
        ("1 d 4 0", "line 1: deletes clause 4"),
        ("5 1 0 1 0", "no conflict at the end"),
        ("5 r 0", "line 1: a step about the circuit"),
    ]:
        write("bad", proof + "\n")
        verify(f"proof {proof!r}", message, "verify-proof", "bad", "--cnf", "f.cnf")
    for proof, message in [
        ("5 r 0", "does not end in the empty clause"),
        ("5 n 99 0 0", "line 1: no node 99"),
        ("5 n 2 99 0", "line 1: node 2 has no arc 99"),
        ("5 1 99 0 1 0", "line 1: no variable or node for literal 99"),
    ]:
        write("bad", proof + "\n")
        verify(f"proof {proof!r}", message, "verify-proof", "bad", *with_circuit)

    # 1, or not 1 and 2
    good = ["2 p 3 -1 2 0", "5 s 4 1 3 3 0", "r 4", "8 a 1 4 0 1 2 7 0", "9 a 4 0 8 6 0",
            "d 8 9 0", "d 1 9 5 4 0"]
    for at, line, message in [
        (0, good[0], None),
        (0, "2 p 3 -1 1 0", "line 1: the children of product 3 share a variable"),
        (0, "2 p 2 -1 2 0", "line 1: node 2 is not new"),
        (0, "2 p 3 -1 9 0", "line 1: no variable or node for literal 9"),
        (0, "1 p 3 -1 2 0", "line 1: ID 1 does not grow"),
        (1, "5 s 4 1 3 0", "line 2: the children of sum 4 may both be true"),
        (1, "5 s 4 1 3 1 0", "line 2: hint 1 is not a defining clause"),
        (2, "", "no root"),
        (2, "r 3", "the last clause is not the root"),
        (4, "9 a 4 0 8 0", "line 5: clause 9 is not implied by its hints"),
        (5, "", "clauses other than the root are left"),
        (5, "d 77 9 0", "line 6: deletes clause 77"),
        (5, "d 2 9 0", "line 6: deletes the defining clause 2"),
        (6, "d 1 9 0", "line 7: clause 1 does not follow from what is left"),
        (6, "x 1 9 0", "line 7: unknown step 'x'"),
    ]:
        write("bad", "\n".join(good[:at] + [line] + good[at + 1:]) + "\n")
        out = verify(f"CPOG line {line!r}", message, "verify-cpog", "bad", "--cnf", "f.cnf")
        if message is None and count(out) != 3:
            die(f"verify-cpog counts wrong:\n{out}")


def check_gzip():
    """A gzipped CNF gives the same proof; a cut or damaged one is refused."""
    n, cls, want = next(c[1:] for c in CASES if c[0] == "mixed")
    write_cnf("f.cnf", n, cls)
    own_proof("plain", want)
    with open("p", "rb") as f:
        plain = f.read()
    with open("f.cnf", "rb") as f:
        text = f.read()
    zipped = gzip.compress(text)
    for name, data, good in [("whole", zipped, True), ("cut", zipped[:-9], False),
                             ("damaged", zipped[:-8] + bytes([zipped[-8] ^ 1]) + zipped[-7:], False)]:
        with open("f.cnf.gz", "wb") as f:
            f.write(data)
        rc, out, err = run(BDNNF, "verify-proof", "p", "--cnf", "f.cnf.gz", "--circuit", "c")
        if (rc == 0) != good:
            die(f"{name} gzip file: bdnnf verify-proof, exit {rc}:\n{out}{err}")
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
    own_proof("binary", want)
    with open("p", "rb") as f:
        good = f.read()
    refused = 0
    for i in range(8, len(good)):
        for bad in (good[:i], good[:i] + bytes([good[i] ^ 0x81]) + good[i + 1:]):
            with open("bad", "wb") as f:
                f.write(bad)
            rc, out, err = run(BDNNF, "verify-proof", "bad", "--cnf", "f.cnf", "--circuit", "c")
            if rc not in (0, 1) or (rc == 0) != ("s VERIFIED\n" in out) or (rc == 0 and len(bad) < len(good)):
                die(f"binary proof damaged at byte {i}: exit {rc}:\n{out}{err}")
            refused += rc
    if refused < len(good):
        die(f"only {refused} damaged binary proofs were refused")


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
    if MODE in ("lean", "count") and not os.path.exists(LEAN):
        print("SKIPPED: no Lean checker, build it with: cd lean && lake build")
        sys.exit(SKIP)
    if MODE == "cpog" and not os.path.exists(CPOG):
        print("SKIPPED: no cpog-check, configure with -DCPOG_DIR=<checkout of github.com/rebryant/cpog>")
        sys.exit(SKIP)
    check = {"tools": check_tools, "lean": check_lean, "cpog": check_cpog, "count": check_count}[MODE]
    total = {}
    with tempfile.TemporaryDirectory() as d:
        os.chdir(d)
        cases = [(*c, None) for c in CASES + (COUNTED if MODE == "count" else [])] + (PROJECTED if MODE in ("tools", "lean") else [])
        for name, n, cls, want, proj in cases:
            write_cnf("f.cnf", n, cls, proj)
            if want is None:
                want = count(run(GANAK, "--arjun", "0", "--cache", "0", "f.cnf")[1])
            args = () if proj is None else (True,)
            for k, v in check(name, n, cls, want, *args).items():
                total[k] = total.get(k, 0) + v
            if MODE == "lean" and proj is not None and want:
                total["wrong projection"] = total.get("wrong projection", 0) + check_projection(n, cls)
        if MODE == "lean":
            check_long_lists()
        if MODE == "tools":
            check_messages()
            check_binary()
            check_gzip()
        os.chdir("/")
    print(f"{len(cases)} CNFs OK, {total}")
    # otherwise the CNFs above no longer test what they are for
    if not all(total.get(k) for k in {"tools": ["steps", "dropped"], "lean": ["hits", "swept", "wrong projection"], "cpog": ["judged"], "count": [*PROVERS, "rejected"]}[MODE]):
        die("nothing was learnt, cached, swept or judged")


main()
