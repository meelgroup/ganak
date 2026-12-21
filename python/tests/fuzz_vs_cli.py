#!/usr/bin/env python3
"""Fuzz pyganak against the ganak binary.

Usage: fuzz_vs_cli.py [--ganak BIN] [--module DIR] [--count-fuzzer DIR] [-n NUM] [--seed S] [-j JOBS]
"""
import argparse
import os
import random
import re
import subprocess
import sys
import tempfile
from array import array
from collections import Counter as Tally
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
APIS = ["add_clause", "list", "tuple", "generator", "array", "mixed"]
DECLARE = ["first", "last"]
RUNS = ["once"] * 8 + ["twice", "threads"]


def parse_cnf(text):
    nvars, clauses, proj, weights = 0, [], None, []
    for line in text.splitlines():
        t = line.split()
        if t[:2] == ["p", "cnf"]:
            nvars = int(t[2])
        elif t[:3] == ["c", "p", "show"]:
            proj = [int(x) for x in t[3:-1]]
        elif t[:3] == ["c", "p", "weight"]:
            weights.append((int(t[3]), t[4]))
        elif t and t[0] != "c":
            clauses.append([int(x) for x in t[:-1]])
    return nvars, clauses, proj, weights


def write_cnf(path, nvars, clauses, proj, weights):
    with open(path, "w") as f:
        f.write(f"p cnf {nvars} {len(clauses)}\n")
        if proj is not None:
            f.write(" ".join(map(str, ["c p show"] + proj + [0])) + "\n")
        for lit, w in weights:
            f.write(f"c p weight {lit} {w} 0\n")
        for cl in clauses:
            f.write(" ".join(map(str, cl + [0])) + "\n")


def gen_edge_cases(rnd):
    """Small CNFs full of what the count_fuzzer generators never make."""
    nvars = rnd.choice((rnd.randint(1, 6), rnd.randint(1, 12), rnd.randint(5, 30), rnd.randint(20, 90)))

    def lits(k):
        return [v * rnd.choice((1, -1)) for v in rnd.sample(range(1, nvars + 1), min(k, nvars))]

    clauses = []
    for _ in range(rnd.randint(0, int(nvars * rnd.choice((0.2, 1, 2, 3))))):
        kind = rnd.random()
        if kind < 0.70:
            clauses.append(lits(rnd.choice((1, 2, 2, 3, 3, 3, 4, 8))))
        elif kind < 0.80 and nvars >= 3:
            a, b, c = lits(3)
            clauses += [[a, b, c], [a, -b, -c], [-a, b, -c], [-a, -b, c]]
        elif kind < 0.90 and nvars >= 3:
            out, a, b = lits(3)
            clauses += [[-out, a], [-out, b], [out, -a, -b]]
        elif kind < 0.93:
            a, b = (lits(2) * 2)[:2]
            clauses += [[a, -b], [-a, b]]
        elif kind < 0.96:
            cl = lits(3)
            clauses.append(cl + [rnd.choice(cl) * rnd.choice((1, 1, -1))])
        elif clauses:
            clauses.append(list(rnd.choice(clauses)))
    if rnd.random() < 0.01:
        clauses.append([])
    rnd.shuffle(clauses)
    return nvars, clauses


def gen_count_fuzzer(rnd, gens):
    cmd = rnd.choice(gens)(str(rnd.randrange(10**9)), rnd.random() < 0.5)
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    if p.returncode:
        raise RuntimeError(f"generator failed: {' '.join(cmd)}\n{p.stderr}")
    return parse_cnf(p.stdout)[:2]


def count_fuzzer_gens(cf_dir):
    """The generators of https://github.com/meelgroup/count_fuzzer that are there, as f(seed, small)"""
    gens = []
    py = [sys.executable]
    biere = [b for b in (cf_dir / "generators/biere-fuzz", cf_dir / "biere-fuzz") if os.access(b, os.X_OK)]
    if biere:
        gens.append(lambda s, small: [str(biere[0]), s, "0"] + (["5", "12", "1"] if small else ["15", "40", "2"]))
    for name, small_args, args in (
            ("brummayer", ["-i", "3", "-I", "12"], ["-i", "1", "-I", "50"]),
            ("csp", ["-n", "3", "-N", "10"], ["-n", "6", "-N", "35"]),
            ("blocks", ["-n", "6", "-N", "16"], ["-n", "15", "-N", "70"])):
        script = cf_dir / f"cnf-fuzz-{name}.py"
        if script.exists():
            gens.append(lambda s, small, script=script, a=small_args, b=args:
                        py + [str(script), "-s", s, "-T", "0"] + (a if small else b))
    return gens


def gen_projection(rnd, nvars):
    kind = rnd.random()
    if kind < 0.40 or nvars == 0:
        return None
    if kind < 0.43:
        return []
    if kind < 0.50:
        proj = list(range(1, nvars + 1))
    else:
        proj = rnd.sample(range(1, nvars + 1), rnd.randint(1, max(1, nvars // rnd.choice((1, 3, 8)))))
    rnd.shuffle(proj)
    if proj and rnd.random() < 0.1:
        proj.append(proj[0])
    return proj


def gen_weights(rnd, nvars):
    """Also one-sided weights, repeated ones, and ones outside of the projection"""
    kind = rnd.choice(("dyadic", "dyadic", "decimal"))
    lo = rnd.choice((0, 0, -16))

    def w():
        if kind == "dyadic":
            return str(rnd.randint(lo, 24) / 16)
        return str(rnd.randint(lo, 20) / 10)

    weights = []
    for v in range(1, nvars + 1):
        side = rnd.choice(("none", "pos", "neg", "both", "both", "equal", "prob"))
        if side in ("pos", "both"):
            weights.append((v, w()))
        if side in ("neg", "both"):
            weights.append((-v, w()))
        if side == "equal":
            weights += [(v, w())]
            weights.append((-v, weights[-1][1]))
        if side == "prob":
            p = rnd.randint(0, 16)
            weights += [(v, str(p / 16)), (-v, str((16 - p) / 16))]
    rnd.shuffle(weights)
    return weights or [(1, w())]


def gen_case(rnd, gens):
    nvars, clauses = gen_count_fuzzer(rnd, gens) if gens and rnd.random() < 0.5 else gen_edge_cases(rnd)
    nvars += rnd.choice((0, 0, 0, 1, 5))
    proj = gen_projection(rnd, nvars)
    weights = gen_weights(rnd, nvars) if nvars and rnd.random() < 0.5 else []
    opts = [rnd.choice((0, rnd.randrange(2**31))), rnd.choice((64, 128, 128, 256, 1000)),
            rnd.choice(APIS), rnd.choice(DECLARE), rnd.choice(RUNS)]
    return nvars, clauses, proj, weights, opts


def count_one(cnf, seed, prec, api, declare, runs):
    """Runs in a process of its own, so that a crash is only one case's"""
    import pyganak
    import threading
    nvars, clauses, proj, weights = parse_cnf(Path(cnf).read_text())

    def build():
        if weights:
            c = pyganak.WeightedCounter(seed=int(seed), prec=int(prec))
        else:
            c = pyganak.Counter(seed=int(seed))
        if declare == "first":
            c.new_vars(nvars)
        for lit, w in weights[::2]:
            c.set_lit_weight(lit, float(w))
        if api in ("add_clause", "mixed"):
            half = len(clauses) if api == "add_clause" else len(clauses) // 2
            for cl in clauses[:half]:
                c.add_clause(cl)
            c.add_clauses(clauses[half:])
        elif api == "list":
            c.add_clauses(clauses)
        elif api == "tuple":
            c.add_clauses(tuple(tuple(cl) for cl in clauses))
        elif api == "generator":
            c.add_clauses(iter(cl) for cl in clauses)
        elif api == "array":
            c.add_clauses(array("i", cl) for cl in clauses)
        for lit, w in weights[1::2]:
            c.set_lit_weight(lit, float(w))
        if proj is not None:
            c.set_sampling_set(proj)
        c.new_vars(nvars - c.nof_vars())
        assert c.nof_vars() == nvars and c.nof_clauses() == len(clauses)
        return c

    counters = [build() for _ in range({"once": 1, "twice": 2, "threads": 4}[runs])]
    res = [None] * len(counters)

    def count(i):
        res[i] = counters[i].count()

    if runs == "threads":
        threads = [threading.Thread(target=count, args=(i,)) for i in range(len(counters))]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
    else:
        for i in range(len(counters)):
            count(i)
    # hex: no limit on the digits, and floats exactly
    print("RESULT", *(r.hex() if isinstance(r, float) else hex(r) if isinstance(r, int) else r for r in res))


def same_float(got, want, nvars, proj, weights, prec):
    if got != got:
        return False
    if abs(got) == float("inf"):
        return abs(want) > Fraction(sys.float_info.max) and (got > 0) == (want > 0)
    # No partial sum is larger than the product of |w(v)| + |w(-v)|, so this bounds rounding and cancellation
    by_var = {}
    for lit, w in weights:
        w = Fraction(w)
        pair = by_var.setdefault(abs(lit), [w, 1 - w] if lit > 0 else [1 - w, w])
        pair[lit < 0] = w
    total = Fraction(1)
    for v in set(range(1, nvars + 1) if proj is None else proj):
        pos, neg = by_var.get(v, (1, 1))
        total *= max(abs(pos) + abs(neg), Fraction(1))
    exact = all(Fraction(w) == Fraction(float(w)) for _, w in weights)
    eps = Fraction(1, 2 ** (prec - 30)) + (0 if exact else Fraction(nvars, 2 ** 50))
    return abs(Fraction(got) - want) <= abs(want) / 2**50 + total * eps + Fraction(1, 2**1074)


def run(cmd, timeout, env=None):
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=env)
    except subprocess.TimeoutExpired:
        return "", "timeout"
    return p.stdout, None if p.returncode == 0 else f"exit code {p.returncode}: {(p.stdout + p.stderr)[-600:]}"


def run_case(i, args, env, gens, tmp):
    rnd = random.Random(f"{args.seed}-{i}")
    nvars, clauses, proj, weights, opts = gen_case(rnd, gens)
    cnf = Path(tmp) / f"{i}.cnf"
    write_cnf(cnf, nvars, clauses, proj, weights)
    cli_cmd = [args.ganak, "--mode", "1" if weights else "0", str(cnf)]
    py_cmd = [sys.executable, os.path.abspath(__file__), "--count-one", str(cnf)] + [str(o) for o in opts]

    kind = ("projected " if proj is not None else "") + ("weighted" if weights else "unweighted")
    cli_out, cli_err = run(cli_cmd, args.timeout)
    py_out, py_err = run(py_cmd, args.timeout, env)
    detail = ""
    cli_res = re.search(r"^c s exact arb (?:int|frac) (\S+)$", cli_out, re.M)
    py_res = re.search(r"^RESULT (.+)$", py_out, re.M)
    if "timeout" in (cli_err, py_err):
        status = "timeout (both)" if cli_err == py_err else "timeout (cli)" if cli_err == "timeout" else "timeout (python)"
    elif cli_err or py_err or not cli_res or not py_res:
        status, detail = "CRASH", f"cli: {cli_err or cli_res}\npython: {py_err or py_res}"
    else:
        want = Fraction(cli_res[1])
        if weights:
            got = [float.fromhex(r) for r in py_res[1].split()]
            same = all(same_float(g, want, nvars, proj, weights, opts[1]) for g in got)
        else:
            got = [int(r, 16) for r in py_res[1].split()]
            same = all(g == want for g in got)
        status = f"same: {kind}{', zero' if want == 0 else ''}" if same else "MISMATCH"
        detail = f"cli: {want}   python: {got}"

    if status in ("MISMATCH", "CRASH"):
        args.out.mkdir(parents=True, exist_ok=True)
        fd, saved = tempfile.mkstemp(prefix=f"{status.lower()}-{args.seed}-{i}-", suffix=".cnf", dir=args.out)
        with os.fdopen(fd, "w") as f:
            f.write(cnf.read_text())
        lines = [f"{status} case {i}, {kind}", detail[:2000]]
        lines += ["  " + " ".join(saved if c == str(cnf) else c for c in cmd) for cmd in (cli_cmd, py_cmd)]
        print("\n".join(lines), flush=True)
    cnf.unlink()
    return status


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ganak", default=str(ROOT / "build/ganak"), help="default: %(default)s")
    ap.add_argument("--module", help="directory of the built pyganak .so; default: the installed package")
    ap.add_argument("--count-fuzzer", type=Path, default=ROOT.parent / "count_fuzzer",
                    help="also use the generators of this count_fuzzer checkout, if it is there; default: %(default)s")
    ap.add_argument("-n", "--num", type=int, default=1000, help="number of cases; default: %(default)s")
    ap.add_argument("--seed", type=int, default=random.randrange(2**31), help="default: random")
    ap.add_argument("-j", "--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--timeout", type=float, default=10, help="seconds per run, never a failure; default: %(default)s")
    ap.add_argument("--out", type=Path, default=ROOT / "build/fuzz-python", help="where failing CNFs are saved")
    args = ap.parse_args()

    env = dict(os.environ)
    if args.module:
        env["PYTHONPATH"] = os.path.abspath(args.module)
    info = subprocess.run([sys.executable, "-c", "import pyganak as p; print(p.__file__, p.__version__)"],
                          env=env, capture_output=True, text=True)
    if info.returncode:
        sys.exit(f"cannot import pyganak, use --module or install it:\n{info.stderr}")
    if not os.access(args.ganak, os.X_OK):
        sys.exit(f"no ganak binary at {args.ganak}, use --ganak")
    gens = count_fuzzer_gens(args.count_fuzzer)
    print(f"python: {info.stdout.strip()}\ncli:    {args.ganak}\nseed:   {args.seed}\n"
          f"count_fuzzer generators: {len(gens)} of 4", flush=True)

    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(args.jobs) as pool:
        tally = Tally(pool.map(lambda i: run_case(i, args, env, gens, tmp), range(args.num)))
    for status, num in tally.most_common():
        print(f"{num:7d} {status}")
    compared = sum(num for status, num in tally.items() if status.startswith("same"))
    if compared < args.num * 0.5:
        sys.exit("ERROR: fewer than half of the cases were compared")
    sys.exit(1 if tally["MISMATCH"] or tally["CRASH"] else 0)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--count-one"]:
        count_one(*sys.argv[2:])
    else:
        main()
