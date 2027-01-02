#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Fuzz `ganak --unicert` with the fast search's vivification and probabilistic hashing.

For random (also projected) CNFs and random options it checks that
  - the count with --unicert is that of the same run without it, and of a plain reference run;
  - check-arjun says PROVEN with that count;
  - a damaged certificate (a number changed, or a line dropped) never proves another count.
Vivification is made to fire often (--vivifevery 1..50). Prints how many vivified clauses went into the certificates.

Usage: fuzz_unicert.py GANAK CHECK_ARJUN [--num N] [-j J] [--seed S] [--damage P] [--keep DIR]
"""
import argparse
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor


def gen_cnf(rnd, path):
    n = rnd.randint(8, 55)
    w = min(n, rnd.randint(6, 16))
    ratio = rnd.uniform(2.0, 4.6)
    lens = rnd.choice([[3], [3, 3, 4], [3, 4, 5, 6], [2, 3, 4, 5]])
    cls = []
    for _ in range(int(n * ratio)):
        k = min(rnd.choice(lens), w)
        b = rnd.randint(1, n - w + 1)
        vs = rnd.sample(range(b, b + w), k)
        cls.append([v if rnd.random() < 0.5 else -v for v in vs])
    proj = None
    if rnd.random() < 0.4:
        proj = sorted(rnd.sample(range(1, n + 1), rnd.randint(0, n)))
    with open(path, "w") as f:
        f.write(f"p cnf {n} {len(cls)}\n")
        if proj is not None:
            f.write("c p show " + " ".join(map(str, proj + [0])) + "\n")
        for c in cls:
            f.write(" ".join(map(str, c + [0])) + "\n")
    return n, len(cls), proj is not None


def opts(rnd):
    o = {
        "vivifevery": rnd.choice(["1", "2", "5", "50"]),
        "vivifsubs": rnd.choice(["0", "1", "1"]),
        "vivifmult": rnd.choice(["0.01", "1", "10"]),
        "totusedcutoffvivif": rnd.choice(["0", "50"]),
        "prob": rnd.choice(["0", "1", "1"]),
        "arjun": rnd.choice(["0", "1"]),
        "td": rnd.choice(["0", "1"]),
        "lbd": rnd.choice(["1", "3"]),
        "rdbclstarget": rnd.choice(["50", "10000"]),
        "rdbeveryn": rnd.choice(["100", "10000"]),
        "seed": str(rnd.randint(1, 10**6)),
    }
    if rnd.random() < 0.2:
        o["maxcache"] = "1"  # MB: evictions
    return [x for k, v in o.items() for x in ("--" + k, v)]


def run(cmd):
    # a safety net for the harness only; ganak itself has no time limit here
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    return r.returncode, re.sub(r"\x1b\[[0-9;]*m", "", r.stdout) + r.stderr


def count(out):
    m = re.search(r"^c s exact arb int (\d+)$", out, re.M)
    return int(m[1]) if m else None


def stat(out, pat):
    m = re.search(pat, out, re.M)
    return int(m[1]) if m else 0


def one(args, i):
    rnd = random.Random(args.seed * 1000003 + i)
    d = tempfile.mkdtemp(prefix=f"fz{i}-", dir=args.tmp)
    cnf, cert = os.path.join(d, "f.cnf"), os.path.join(d, "cert")
    n, m, proj = gen_cnf(rnd, cnf)
    o = opts(rnd)
    res = {"i": i, "proj": proj, "viv": 0, "hits": 0, "refused": 0, "rejected": 0, "err": None}
    try:
        rc, out = run([args.ganak, "--arjun", "0", "--vivif", "0", "--prob", "0", cnf])
        want = count(out)
        rc2, out2 = run([args.ganak, *o, cnf])
        rc3, out3 = run([args.ganak, *o, "--verb", "1", "--unicert", cert, cnf])
        got = count(out3)
        if rc3 != 0 or got is None:
            raise RuntimeError(f"--unicert exit {rc3}\n{out3[-2000:]}")
        if got != want or count(out2) != want:
            raise RuntimeError(f"counts: reference {want}, without --unicert {count(out2)}, with {got}")
        res["viv"] = stat(out3, r"vivif lemmas in the proof\s+(\d+)")
        res["hits"] = stat(out3, r"\[unicert\] cache hits: (\d+)")
        res["refused"] = stat(out3, r"entries refused: (\d+)")
        rc4, out4 = run([args.checker, cert, cnf])
        if rc4 != 0 or not out4.startswith(f"PROVEN {want}\n"):
            raise RuntimeError(f"check-arjun exit {rc4}: {out4[:500]}")
        if rnd.random() < args.damage:
            with open(cert) as f:
                lines = f.read().splitlines()
            for k in range(1, len(lines), 1 + len(lines) // 6):
                last = re.search(r"\d+(?=\D*$)", lines[k])
                bads = [[]] + ([[lines[k][:last.start()] + str(int(last[0]) + 1) + lines[k][last.end():]]] if last else [])
                for bad in bads:
                    with open(cert + ".bad", "w") as f:
                        f.write("\n".join(lines[:k] + bad + lines[k + 1:]) + "\n")
                    rc5, out5 = run([args.checker, cert + ".bad", cnf])
                    if rc5 == 0:
                        p = int(out5.split()[1])
                        if p != want:
                            raise RuntimeError(f"a damaged certificate proves {p}, there are {want}")
                    else:
                        res["rejected"] += 1
    except Exception as e:  # noqa: BLE001
        res["err"] = f"{e}\nopts: {' '.join(o)}"
        keep = os.path.join(args.keep, f"fail-{args.seed}-{i}")
        shutil.copytree(d, keep, dirs_exist_ok=True)
        with open(os.path.join(keep, "why.txt"), "w") as f:
            f.write(res["err"] + "\n")
    shutil.rmtree(d, ignore_errors=True)
    return res


def main():
    p = argparse.ArgumentParser()
    p.add_argument("ganak")
    p.add_argument("checker")
    p.add_argument("--num", type=int, default=200)
    p.add_argument("-j", type=int, default=4)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--damage", type=float, default=0.1)
    p.add_argument("--keep", default="fuzz-unicert-out")
    p.add_argument("--tmp", default=None)
    args = p.parse_args()
    os.makedirs(args.keep, exist_ok=True)
    tot = {"runs": 0, "proj": 0, "with viv": 0, "viv lemmas": 0, "hits": 0, "refused": 0, "rejected": 0, "fail": 0}
    with ThreadPoolExecutor(args.j) as ex:
        for r in ex.map(lambda i: one(args, i), range(args.num)):
            tot["runs"] += 1
            tot["proj"] += r["proj"]
            tot["with viv"] += r["viv"] > 0
            tot["viv lemmas"] += r["viv"]
            tot["hits"] += r["hits"]
            tot["refused"] += r["refused"]
            tot["rejected"] += r["rejected"]
            if r["err"]:
                tot["fail"] += 1
                print(f"FAIL {r['i']}: {r['err']}", flush=True)
    print(tot)
    sys.exit(1 if tot["fail"] else 0)


if __name__ == "__main__":
    main()
