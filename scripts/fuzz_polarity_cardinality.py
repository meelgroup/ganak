#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check polynomial joins against visible enumeration and inclusion-exclusion.

    python3 scripts/fuzz_polarity_cardinality.py --ganak build/ganak --num 200

Use --stress for wide, sliced joins (up to 1 GiB of tables).
"""
import argparse
import math
from pathlib import Path
import random
import shutil
import subprocess
import tempfile

from check_polarity_sweeps import CAP, attempt
from fuzz_polarity_private import permute


def formula(lits, limit, clauses):
    # At most 'limit' selected literals. Internal unary gates need only be
    # forced one way. Include a forced visible bit and an unused visible bit.
    n = len(lits)
    rows = clauses + [[n + 1]]
    last = []
    top = n + 2
    for i, x in enumerate(lits):
        layer = []
        for j in range(min(i+1, limit+1)):
            top += 1
            layer.append(top)
            rows.append([-x, top] if not j else [-x, -last[j-1], top])
            if j < len(last):
                rows.append([-last[j], top])
        last = layer
    if limit:
        rows.append([-last[-1]])
    else:
        # Together these imply the same negative output unit, without
        # propagating every input to false before the join is tried.
        rows.extend([[-last[-1], lits[0]], [-last[-1], -lits[0]]])
    show = " ".join(map(str, range(1, n+3)))
    header = [f"p cnf {top} {len(rows)}", "c t pmc", f"c p show {show} 0"]
    return "\n".join(header + [" ".join(map(str, row+[0])) for row in rows]) + "\n"


def brute(lits, limit, clauses):
    def bit(v):
        return bool(bits & (1 << (abs(v)-1))) == (v > 0)

    count = 0
    for bits in range(1 << len(lits)):
        if sum(map(bit, lits)) <= limit and all(any(map(bit, row)) for row in clauses):
            count += 2
    return count


def overlap_case(n, k, shared, own, m):
    # Positive clauses with a common intersection. If a clause fails,
    # all its variables are false and never use the cardinality limit.
    def mass(fixed):
        return sum(math.comb(n-fixed, d) for d in range(k+1))

    xs = list(range(1, n+1))
    clauses = [xs[:shared] + xs[shared+i*own:shared+(i+1)*own] for i in range(m)]
    want = 2 * (mass(0) + sum((-1)**i * math.comb(m, i) * mass(shared+i*own)
                             for i in range(1, m+1)))
    return formula(xs, k, clauses), want


def check_prediction(ganak, path, prefix):
    # Four 20-bit boundaries alone cost at least 2^20 predicted units.
    # The ordinary sweep can finish in less than half that budget.
    text, want = overlap_case(40, 5, 20, 5, 4)
    path.write_text(text)
    budget = 500000
    predicted = []
    row = attempt(ganak, path, 0, budget, prefix=prefix, predictions=predicted)
    route, status, prior, total, _, answer = row
    if (len(predicted) != 1 or predicted[0] <= budget or route != "sweep-fallback"
            or status != "counted" or int(answer) != want or not 0 < int(prior) < int(total) <= budget):
        raise RuntimeError(f"expected over-budget prediction then exact sweep: {predicted}, {row}")
    # Isolate the independent prediction cap with plenty of actual work.
    capped = attempt(ganak, path, 0, 2500000000, prefix=prefix, join_work=predicted[0]-1)
    if capped[:4] != row[:4] or capped[-1] != answer:
        raise RuntimeError(f"prediction cap changed sweep work or result: {capped}, {row}")
    # No headroom left after certification. The forecast must still hand
    # off; only the sweep should decline on its first charged operation.
    empty = attempt(ganak, path, 0, int(prior), prefix=prefix)
    if empty[:3] != (route, "work limit", prior):
        raise RuntimeError(f"expected sweep with no work left after {prior}: {empty}")
    print(f"Predicted {predicted[0]} > {budget}, sweep {prior}..{total}, matched {answer}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ganak", default="build/ganak")
    parser.add_argument("--num", type=int, default=100)
    parser.add_argument("--seed", type=int, default=233)
    parser.add_argument("--stress", action="store_true")
    args = parser.parse_args()
    rng = random.Random(args.seed)
    # The small CTest fixtures also run on systems without Linux prlimit.
    prefix = CAP if shutil.which("prlimit") else ()
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "card.cnf"

        def run(text, want, low=False, sliced=False):
            path.write_text(text)
            cmd = [*prefix, args.ganak, "--mode", "0", "--seed", "0",
                   "--threads", "1", "--prob", "0", "--verb", "2", "--thresholdwork", "0",
                   "--circuitwork", "0", "--polaritywork", "1" if low else "2500000000",
                   "--polaritydec", "0", str(path)]
            out = subprocess.check_output(cmd, text=True, timeout=180)
            got = next((int(s.split()[-1]) for s in out.splitlines() if s.startswith("c s exact arb int ")), None)
            used = next((s for s in out.splitlines() if "[polarity] counted" in s and " polynomial" in s), "")
            if got != want or (low and used):
                raise RuntimeError(f"got {got} expected {want} budget={low}\n{text}\n{out}")
            if sliced and (not used or int(used.split(" slices ")[1].split()[0]) < 2):
                raise RuntimeError(f"expected slices\n{out}")
            counted = any("[polarity] counted" in s for s in out.splitlines())
            fallback = any("[polarity] counted" in s and " sweep-fallback" in s for s in out.splitlines())
            return bool(used), counted, fallback

        # A single negative input breaks symmetry. The split-plan gate
        # fails and the polynomial join must hand off to the sweep. Give
        # it exactly the work it had spent at handoff to force a decline.
        lits = [-1, 2, 3, 4, 5, 6]
        extra = [[1, 2], [1, 3]]
        path.write_text(formula(lits, 3, extra))
        route, status, prior, total, _, answer = attempt(args.ganak, path, 0, 2500000000, prefix=prefix)
        if (route != "sweep-fallback" or status != "counted" or int(answer) != brute(lits, 3, extra)
                or not 0 < int(prior) < int(total)):
            raise RuntimeError(f"missing fallback or bad work counters: {route} {status} {prior} {total}")
        limited = attempt(args.ganak, path, 0, int(prior), prefix=prefix)
        if limited[:3] != (route, "work limit", prior):
            raise RuntimeError(f"expected a sweep decline after {prior} units, got {limited}")

        check_prediction(args.ganak, path, prefix)
        # Degree zero admits only the all-false assignment. Test both a
        # nonzero constant coefficient and an empty product row. At degree
        # one, the only satisfying shared assignment leaves zero room.
        xs = list(range(1, 7))
        for limit, clauses in ((0, [[-1, -2], [-1, -3]]), (0, extra), (1, extra)):
            text = formula(xs, limit, clauses)
            want = brute(xs, limit, clauses)
            for trial in (text, permute(text, random.Random(args.seed))):
                if not run(trial, want)[0]:
                    raise RuntimeError(f"degree {limit} missed the polynomial route\n{trial}")
            print(f"Degree {limit}, matched {want} in both orders", flush=True)

        hits = fallbacks = 0
        for i in range(args.num):
            n = rng.randint(6, 12)
            lits = list(range(1, n+1))
            rng.shuffle(lits)
            if i % 4 == 3:
                # A non-symmetric near miss must not be reduced to a degree.
                lits[0] = -lits[0]
            limit = rng.randint(1, n-2)
            clauses = []
            for _ in range(rng.randint(2, 6)):
                vs = [1] + rng.sample(range(2, n+1), rng.randint(1, min(5, n-2)))
                clauses.append([rng.choice((-v, v)) for v in vs])
            text = formula(lits, limit, clauses)
            want = brute(lits, limit, clauses)
            for shuffled, low in ((False, False), (True, False), (True, True)):
                used, counted, fallback = run(permute(text, rng) if shuffled else text, want, low)
                hits += used
                fallbacks += fallback
                # A declined polynomial join must still be counted by the
                # sweep rather than left to the search.
                if not low and not counted:
                    raise RuntimeError(f"case {i} not counted by the polarity counter\n{text}")
        if args.num >= 10 and not hits:
            raise RuntimeError("no polynomial join hit")
        print(f"{args.num} cases x 3 comparisons, {hits} polynomial joins, {fallbacks} sweep fallbacks", flush=True)

        def overlap(n, k, shared, own, sliced):
            m = 4 if sliced else 2
            text, want = overlap_case(n, k, shared, own, m)
            for trial in (text, permute(text, rng)):
                if not run(trial, want, sliced=sliced)[0]:
                    raise RuntimeError("inclusion-exclusion test missed the route")
            print(f"{m} overlapping clauses on {n} bits, matched {want} in both orders", flush=True)

        overlap(100, 36, 2, 38, False)
        # Interleaved separators spanning multiple low blocks. For
        # inclusion-exclusion, falsifying a clause fixes each of its
        # literals. Two contradictory fixes leave no assignments.
        xs = list(range(1, 49))
        clauses = []
        for i in range(4):
            common = [(-v if (v+i) % 5 == 0 else v) for v in xs[:20]
                      if (v+i) % 4 < 2 or v % 7 == 0]
            clauses.append(common + xs[20+7*i:27+7*i])
        for limit in (1, 3, 10):
            want = 0
            for mask in range(1 << len(clauses)):
                off = {v for i, row in enumerate(clauses) if mask >> i & 1 for v in row}
                if any(-v in off for v in off):
                    continue
                left = limit - sum(v < 0 for v in off)
                ways = sum(math.comb(len(xs) - len(off), j) for j in range(left+1))
                want += (-1)**bin(mask).count("1") * ways
            text = formula(xs, limit, clauses)
            for trial in (text, permute(text, rng)):
                if not run(trial, 2 * want)[0]:
                    raise RuntimeError("interleaved join missed the route")
            print(f"Interleaved clauses, degree {limit}, matched {2 * want} in both orders", flush=True)

        if args.stress:
            overlap(54, 10, 22, 8, True)
            # A true sliced bit alone exhausts the degree. This slice
            # has cap == 0 even though the unsliced degree is positive.
            overlap(56, 1, 24, 8, True)


if __name__ == "__main__":
    main()
