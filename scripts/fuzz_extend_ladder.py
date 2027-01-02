#!/usr/bin/env python3
"""Fuzz the extend ladder (--arjunextendladder) against brute force.

Random projected CNFs made of 2 to 5 blocks without a common var, so the count is the product
of the blocks' brute-force counts. A block has 4 to 8 projection vars, hidden vars defined over
them by gates, by parities of other hidden vars and by clause sets that are no gate, free hidden
vars and random clauses. Puura's BVE is off, otherwise it removes every hidden var of such
small formulas and the extension has nothing to test. Unweighted and with rational weights on the
projection. Every route must give the brute-force count: ladder off, on, all rounds, with tiny
and large conflict limits so that the rounds end with different supports. A non-zero exit code
of ganak counts as a failure.
usage: fuzz_extend_ladder.py <ganak> [--num N] [--seed S]"""
import argparse, itertools, random, re, subprocess, sys, tempfile
from fractions import Fraction as Q
from pathlib import Path

# every direct counter off: the formula must reach Arjun
DIRECT_OFF = [x for o in ("groupedsweep", "frontierstates", "composework", "labelwork", "controlwork", "conditionwork",
                          "elimwork", "relationwork", "pricedwork", "finitework", "coveragework", "circuitwork",
                          "placementcnt", "comparisonwork", "projectwork", "thresholdwork", "hammingwork")
              for x in ("--" + o, "0")]
# and no elimination of the hidden vars, or the extension has nothing left to test
KEEP = ["--puurabve", "0", "--arjunsamplcutoff", "0"]
ROUTES = (["--arjunextendladder", "0"], [], ["--arjunextendladder", "2"],
          ["--arjunextendmaxconfl", "1"], ["--arjunextendmaxconfl", "3"],
          ["--arjunextendladder", "2", "--arjunextendmaxconfl", "20"],
          ["--arjunextendmaxconfl", "250"],
          ["--arjunextendladder", "2", "--arjunextendmaxconfl", "2"])


def block(rng, first, weighted):
    """One block on vars first..: (number of vars, clauses, shown vars, weights)."""
    nshow = rng.randrange(4, 9)
    n = nshow
    show = list(range(1, nshow + 1))
    rows = []
    for _ in range(rng.randrange(2, 7)):  # hidden vars: defined, half defined or free
        ins = rng.sample(range(1, n + 1), min(n, rng.randrange(1, 6)))
        ins = [v * rng.choice((-1, 1)) for v in ins]
        n += 1
        kind = rng.randrange(6)
        if kind == 0:  # y = AND(ins)
            rows += [[-n, x] for x in ins] + [[n] + [-x for x in ins]]
        elif kind in (1, 2):  # y = XOR(ins), also of earlier hidden vars: the test needs conflicts
            for bits in itertools.product((0, 1), repeat=len(ins)):
                parity = sum(bits) % 2
                rows.append([x if not b else -x for x, b in zip(ins, bits)] + [n if parity else -n])
        elif kind == 3:  # y implied one way only
            rows += [[-n, x] for x in ins]
        elif kind == 4:  # defined, but by clauses that are no gate: y = a on c, y = b on -c
            a, b, c = (ins + ins + ins)[:3]
            rows += [[-c, -a, n], [-c, a, -n], [c, -b, n], [c, b, -n], [-a, -b, n], [a, b, -n]]
        # kind 5: free
    for _ in range(rng.randrange(n // 3, n)):
        clause = rng.sample(range(1, n + 1), rng.randrange(2, 5))
        rows.append([v * rng.choice((-1, 1)) for v in clause])
    weights = {}
    if weighted:
        kind = rng.randrange(3)

        def num():
            if kind == 0:
                return Q(rng.randrange(-3, 4))
            if kind == 1:
                return Q(rng.randrange(1, 8), 8)
            return Q(rng.randrange(-6, 7), rng.randrange(1, 8))
        for v in show:
            if rng.randrange(4):
                weights[v], weights[-v] = num(), num()
    count = expected(n, rows, show, weights)
    move = lambda x: (abs(x) + first) * (1 if x > 0 else -1)
    return (n, [[move(x) for x in row] for row in rows], [v + first for v in show],
            {move(x): w for x, w in weights.items()}, count)


def case(rng, k):
    """Blocks without a common var: the count is the product of the blocks' brute-force counts."""
    weighted = k % 2
    n, rows, show, weights, want = 0, [], [], {}, Q(1)
    for _ in range(rng.randrange(2, 6)):
        bn, brows, bshow, bweights, count = block(rng, n, weighted)
        n += bn
        rows += brows
        show += bshow
        weights.update(bweights)
        want *= count
    rng.shuffle(rows)
    return weighted, n, rows, show, weights, want


def expected(n, rows, show, weights):
    seen, total = set(), Q(0)
    for bits in itertools.product((False, True), repeat=n):
        if not all(any(bits[abs(x) - 1] == (x > 0) for x in row) for row in rows):
            continue
        model = tuple(v if bits[v - 1] else -v for v in show)
        if model in seen:
            continue
        seen.add(model)
        w = Q(1)
        for lit in model:
            w *= weights.get(lit, Q(1))
        total += w
    return total


def encode(n, rows, show, weights, weighted):
    out = [f"p cnf {n} {len(rows)}", "c t " + ("pwmc" if weighted else "pmc"), "c p show " + " ".join(map(str, show)) + " 0"]
    for lit, w in sorted(weights.items()):
        out.append(f"c p weight {lit} {w.numerator}/{w.denominator} 0")
    out += [" ".join(map(str, row)) + " 0" for row in rows]
    return "\n".join(out) + "\n"


def run(ganak, path, weighted, route):
    cmd = [ganak, "--mode", str(weighted), "--verb", "1", *DIRECT_OFF, *KEEP, *route, str(path)]
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    text = re.sub(r"\x1b\[[0-9;]*m", "", p.stdout)
    rounds = len(re.findall(r"\[extend-ladder\] round", text))
    if p.returncode != 0:
        return None, rounds, f"exit code {p.returncode}: {p.stderr[-300:]}"
    m = re.search(r"^c s exact arb (?:int|frac) (\S+)", text, re.M)
    if not m:
        return None, rounds, "no count line"
    return Q(m.group(1)), rounds, ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ganak")
    ap.add_argument("--num", type=int, default=300)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    out = Path("fuzz-extend-ladder-out")
    bad = runs = with_rounds = many_rounds = 0
    with tempfile.TemporaryDirectory() as tmp:
        for k in range(args.num):
            weighted, n, rows, show, weights, want = case(rng, k)
            text = encode(n, rows, show, weights, weighted)
            path = Path(tmp) / "f.cnf"
            path.write_text(text)
            for route in ROUTES:
                got, rounds, err = run(args.ganak, path, weighted, route)
                runs += 1
                with_rounds += rounds > 0
                many_rounds += rounds > 1
                if got != want:
                    bad += 1
                    out.mkdir(exist_ok=True)
                    (out / f"seed{args.seed}-{k}.cnf").write_text(text)
                    print(f"FAIL case {k} route {' '.join(route) or '(default)'}: got {got} want {want} {err}")
    print(f"{args.num} formulas, {runs} runs, {with_rounds} with a ladder round, {many_rounds} with more than one, {bad} failures")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
