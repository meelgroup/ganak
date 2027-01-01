# SPDX-License-Identifier: MIT
"""Shared solver and oracle checks for structural counter fuzzers."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import random
import re
import subprocess


def scramble(rng, nv, clauses, *, shuffle_literals):
    nv += rng.randint(0, 3)  # free variables
    if rng.random() < 0.15:
        clauses.append([rng.choice([-1, 1]) * rng.randint(1, nv)])
    if rng.random() < 0.05 and clauses:
        clauses.append(list(rng.choice(clauses)))
    perm = list(range(1, nv + 1))
    rng.shuffle(perm)
    sign = [rng.choice([-1, 1]) for _ in range(nv + 1)]
    clauses = [[(1 if l > 0 else -1) * sign[abs(l)] * perm[abs(l) - 1] for l in c] for c in clauses]
    if shuffle_literals:
        for row in clauses:
            rng.shuffle(row)
    rng.shuffle(clauses)
    return nv, clauses


def ordinary_search(enabled=()):
    """Disable competing root counters, except those explicitly enabled."""
    switches = ("--finitework", "--circuitwork", "--placementcnt", "--pricedwork",
                "--relationwork", "--composework", "--coveragework", "--groupedsweep",
                "--labelwork", "--controlwork", "--elimwork", "--starwork")
    return [arg for option in switches if option not in enabled for arg in (option, "0")]


def solve(binary, options, path, timeout, pattern=r"^c s exact arb int (\d+)$"):
    cmd = [binary, *options, str(path)]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return None, ""
    matches = re.findall(pattern, proc.stdout, re.M)
    if proc.returncode or len(matches) != 1:
        raise ValueError(f"exit {proc.returncode}, expected one exact count\n"
                         f"{proc.stdout[-500:]}{proc.stderr[-500:]}\n  {' '.join(cmd)}")
    return matches[0], proc.stdout


def fuzz(name, generate, default_num=500):
    parser = argparse.ArgumentParser()
    parser.add_argument("--num", type=int, default=default_num)
    parser.add_argument("--ganak", default="build/ganak")
    parser.add_argument("--seed", type=int, default=random.randrange(1 << 30))
    parser.add_argument("-j", type=int, default=16)
    parser.add_argument("-t", type=float, default=30)
    args = parser.parse_args()
    directory = Path(f"fuzz-{name}-out")
    directory.mkdir(exist_ok=True)
    tag = "finite-domain" if name == "finite" else name

    def one(seed):
        n, rows, options, must_decode = generate(random.Random(seed))
        path = directory / f"{name}-{seed}.cnf"
        with path.open("w") as stream:
            print("p cnf", n, len(rows), file=stream)
            for row in rows:
                print(*row, 0, file=stream)

        # Only the tested method changes between the two runs. Keep other
        # direct routes from masking its declines or answering both sides.
        common = ["--prob", "0", "--verb", "1"]
        if name == "placement":
            common += ["--frontierstates", "0"]
        candidate = common + ordinary_search(options) + options
        try:
            got, output = solve(args.ganak, candidate, path, args.t)
            ref, _ = solve(args.ganak, common + ordinary_search(), path, args.t)
            route = re.search(rf"\[{re.escape(tag)}\].*", output)
            if must_decode and got is not None and not route:
                raise ValueError("unmutated labeled exact cover was not recognized")
            if got is not None and ref is not None and got != ref:
                raise ValueError(f"{name} returned {got}, normal count was {ref}")
        except ValueError as error:
            print(f"seed {seed}: {error}\n  {args.ganak} {' '.join(candidate)} {path}", flush=True)
            return "failed", False, False
        path.unlink()
        outcome = "timeout" if got is None or ref is None else "matched"
        if outcome == "timeout":
            print(f"seed {seed}: timeout (candidate={got is None}, reference={ref is None})", flush=True)
        return outcome, bool(route), bool(route and "counted" in route[0])

    with ThreadPoolExecutor(args.j) as pool:
        results = list(pool.map(one, range(args.seed, args.seed + args.num)))
    outcomes = [r[0] for r in results]
    decoded = sum(r[1] for r in results)
    counted = sum(r[2] for r in results)
    print(f"{args.num} runs, {decoded} recognized, {counted} counted directly, "
          f"{outcomes.count('matched')} matched, {outcomes.count('timeout')} timeouts, "
          f"{outcomes.count('failed')} failures (base seed {args.seed})")
    raise SystemExit(int("failed" in outcomes))
