#!/usr/bin/env python3
# Fuzz `bdnnf certify`: circuits of the CNF must pass, circuits of a changed CNF must not.
# Usage: scripts/fuzz_certify.py [--num N] [-j J] [--tout T] [--seed S]
import argparse
import os
import random
import re
import subprocess
import sys
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FUZZER = os.path.join(os.environ.get("COUNT_FUZZER", os.path.join(ROOT, "..", "count_fuzzer")))
BIERE = os.path.join(FUZZER, "generators", "biere-fuzz")
BLOCKS = os.path.join(FUZZER, "cnf-fuzz-blocks.py")
GANAK = os.path.join(ROOT, "build", "ganak")
BDNNF = os.path.join(ROOT, "build", "bdnnf")
OUT = os.path.join(ROOT, "fuzz-certify-out")


class Fail(Exception):
    pass


def random_cnf(rnd):
    """Few vars, clause density around where conflicts and many models mix."""
    n = rnd.randint(1, 60)
    cls = []
    for _ in range(int(n * rnd.uniform(0, 3.8))):
        k = min(n, rnd.choice([1, 2, 2, 3, 3, 3, 3, 4, 5]) if rnd.random() < 0.3 else 3)
        cls.append([v * rnd.choice([1, -1]) for v in rnd.sample(range(1, n + 1), k)])
    return n, cls


def generated_cnf(rnd):
    seed = str(rnd.randint(0, 10**6))
    cmd = [BIERE, seed] if rnd.random() < 0.5 else [BLOCKS, "-s", seed]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    n, cls = 0, []
    for line in out.splitlines():
        p = line.split()
        if not p or p[0] == "c":
            continue
        if p[0] == "p":
            n = int(p[2])
        else:
            cls.append([int(x) for x in p[:-1]])
    return n, cls


def write(path, n, cls):
    with open(path, "w") as f:
        f.write(f"p cnf {n} {len(cls)}\n")
        f.writelines(" ".join(map(str, c + [0])) + "\n" for c in cls)


def run(cmd, tout):
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=tout)
    return r.returncode, r.stdout + r.stderr


def count_of(out):
    m = re.findall(r"^c s exact arb int (\d+)", out, re.M)
    return int(m[-1]) if m else None


def plain_count(cnf, tout):
    cmd = [GANAK, "--arjun", "0", "--frontierstates", "0", "--groupedsweep", "0", "--vivif", "0", cnf]
    rc, out = run(cmd, tout)
    if rc != 0 or count_of(out) is None:
        raise Fail(f"ganak failed: {' '.join(cmd)}\n{out[-800:]}")
    return count_of(out)


def compile_circuit(cnf, bdnnf, opts, tout):
    cmd = [GANAK, "--arjun", "0", *opts, "--compile", bdnnf, cnf]
    rc, out = run(cmd, tout)
    if rc != 0:
        raise Fail(f"compile failed: {' '.join(cmd)}\n{out[-800:]}")


def certify(bdnnf, cnf, tout):
    cmd = [BDNNF, "certify", bdnnf, "--cnf", cnf]
    rc, out = run(cmd, tout)
    ok = "\ns CERTIFIED" in out
    if ok != (rc == 0) or (not ok and "s NOT CERTIFIED" not in out):
        raise Fail(f"certify gave no verdict: {' '.join(cmd)}\n{out[-800:]}")
    return ok, count_of(out), out


def one(seed, tout):
    rnd = random.Random(seed)
    f, g = (os.path.join(OUT, f"{seed}{x}.cnf") for x in "ab")
    cf, cg = (os.path.join(OUT, f"{seed}{x}.bdnnf") for x in "ab")
    opts = ["--td", rnd.choice("01"), "--polar", rnd.choice("0123"), "--cache", rnd.choice("0111"),
            "--rdbeveryn", rnd.choice(["100", "10000"]), "--maxcache", "500"]
    res = []
    try:
        n, cls = random_cnf(rnd) if rnd.random() < 0.7 else generated_cnf(rnd)
        write(f, n, cls)
        extra = [v * rnd.choice([1, -1]) for v in rnd.sample(range(1, n + 1), min(n, rnd.randint(1, 4)))]
        more = cls + [extra]
        rnd.shuffle(more)
        write(g, n, more)
        want, want_g = plain_count(f, tout), plain_count(g, tout)
        compile_circuit(f, cf, opts, tout)
        compile_circuit(g, cg, opts, tout)
        for circ, cnf, w in ((cf, f, want), (cg, g, want_g)):
            ok, got, out = certify(circ, cnf, tout)
            if not ok or got != w:
                raise Fail(f"{circ} vs {cnf}: want {w}\n{out[-800:]}")
            res.append("ok-unsat" if w == 0 else "ok")
        for circ, cnf, kind, msg in ((cg, f, "missing", "lacks a model"), (cf, g, "surplus", "is not implied")):
            ok, _, out = certify(circ, cnf, tout)
            if ok != (want == want_g) or (not ok and msg not in out):
                raise Fail(f"{kind}: {circ} vs {cnf}: {want} and {want_g} models\n{out[-800:]}")
            res.append("same" if ok else f"rejected-{kind}")
    except subprocess.TimeoutExpired:
        res.append("timeout")
    except Fail as e:
        return ["FAIL"], f"seed {seed}: {e}"
    for p in (f, g, cf, cg):
        if os.path.exists(p):
            os.unlink(p)
    return res, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--num", type=int, default=300)
    ap.add_argument("-j", type=int, default=os.cpu_count() // 2)
    ap.add_argument("--tout", type=float, default=5)
    ap.add_argument("--seed", type=int, default=int(time.time()) % 10**6 * 1000)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    tot, fails = Counter(), 0
    with ThreadPoolExecutor(a.j) as ex:
        for res, err in ex.map(lambda i: one(a.seed + i, a.tout), range(a.num)):
            tot.update(res)
            if err:
                fails += 1
                print(f"FAIL {err}", flush=True)
    print(f"seed {a.seed}: " + ", ".join(f"{k} {v}" for k, v in sorted(tot.items())))
    sys.exit(fails != 0)


if __name__ == "__main__":
    main()
