#!/usr/bin/env python3
# Fuzz the star counter (--starwork) against normal counting: a centre of shown variables and
# several leaves that share only the centre, unprojected and projected.
# Usage: scripts/fuzz_star.py [--num N] [--ganak build/ganak] [-j 16]
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import random
import re

if __package__:
    from .fuzz_direct import ordinary_search, solve
else:
    from fuzz_direct import ordinary_search, solve


def gate(rows, out, inputs, f):
    """out = f(inputs), one clause per row of the truth table."""
    for m in range(1 << len(inputs)):
        bits = [(m >> i) & 1 for i in range(len(inputs))]
        rows.append([-x if b else x for x, b in zip(inputs, bits)] + [out if f(*bits) else -out])


class Builder:
    def __init__(self, rng):
        self.rng, self.n, self.rows, self.hidden = rng, 0, [], set()

    def word(self, width, hidden=False):
        out = list(range(self.n + 1, self.n + width + 1))
        self.n += width
        if hidden:
            self.hidden.update(out)
        return out

    def less(self, x, y, strict):
        """Ripple comparison x < y (or <=) from the lowest bit."""
        carry = None
        for a, b in zip(x, y):
            (c,) = self.word(1, True)
            if carry is None:
                gate(self.rows, c, [a, b], lambda a, b: (not a and b) or (a == b and not strict))
            else:
                gate(self.rows, c, [a, b, carry], lambda a, b, p: (not a and b) or (a == b and p))
            carry = c
        return carry

    def select(self, s, x, y):
        out = self.word(len(x))
        for o, a, b in zip(out, x, y):
            gate(self.rows, o, [s, a, b], lambda s, a, b: a if s else b)
        return out

    def add(self, x, y):
        out, carry = self.word(len(x)), None
        for o, a, b in zip(out, x, y):
            if carry is None:
                gate(self.rows, o, [a, b], lambda a, b: a ^ b)
                (carry,) = self.word(1, True)
                gate(self.rows, carry, [a, b], lambda a, b: a & b)
            else:
                gate(self.rows, o, [a, b, carry], lambda a, b, c: a ^ b ^ c)
                (nxt,) = self.word(1, True)
                gate(self.rows, nxt, [a, b, carry], lambda a, b, c: a + b + c >= 2)
                carry = nxt
        return out


def words(rng):
    """Leaves that combine the centre word with a word of their own."""
    b = Builder(rng)
    width = rng.randint(2, 5)
    x = b.word(width)
    for _ in range(rng.randint(2, 5)):
        if b.n > 70:
            break
        y = b.word(width, rng.random() < 0.6)
        kind = rng.choice(("min", "max", "add", "equal", "bitwise"))
        if kind in ("min", "max"):
            s = b.less(x, y, rng.random() < 0.5)
            m = b.select(s, x, y) if kind == "min" else b.select(s, y, x)
        elif kind == "add":
            m = b.add(x, y)
        elif kind == "equal":
            diff = b.word(width, True)
            for d, p, q in zip(diff, x, y):
                gate(b.rows, d, [p, q], lambda p, q: p ^ q)
            (e,) = b.word(1, True)
            b.rows.append(diff + [e])  # a wide clause
            b.rows += [[-d, -e] for d in diff]
            m = b.select(e, x, y)
        else:
            f = rng.choice((lambda p, q: p & q, lambda p, q: p | q, lambda p, q: p ^ q))
            m = b.word(width)
            for o, p, q in zip(m, x, y):
                gate(b.rows, o, [p, q], f)
        if rng.random() < 0.3:  # an observed output
            b.rows += [[v if rng.random() < 0.5 else -v] for v in m]
        if rng.random() < 0.3:
            b.rows.append([rng.choice((-1, 1)) * v for v in rng.sample(m + y, 2)])
    return b


def random_leaves(rng):
    b = Builder(rng)
    centre = b.word(rng.randint(1, 4))
    for _ in range(rng.randint(2, 6)):
        own = b.word(rng.randint(2, 6))
        b.hidden.update(v for v in own if rng.random() < 0.3)
        for p, q in zip(own, own[1:]):
            b.rows.append([rng.choice((-1, 1)) * p, rng.choice((-1, 1)) * q])
        pool = own + centre
        for _ in range(len(own) + 3):
            b.rows.append([rng.choice((-1, 1)) * v for v in rng.sample(pool, min(len(pool), rng.randint(2, 3)))])
    return b


FAMILIES = {"words": words, "random": random_leaves}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--num", type=int, default=500)
    parser.add_argument("--family", choices=sorted(FAMILIES), action="append")
    parser.add_argument("--ganak", default="build/ganak")
    parser.add_argument("--seed", type=int, default=random.randrange(1 << 30))
    parser.add_argument("-j", type=int, default=16)
    parser.add_argument("-t", type=float, default=60)
    args = parser.parse_args()
    families = args.family or sorted(FAMILIES)
    directory = Path("fuzz-star-out")
    directory.mkdir(exist_ok=True)

    def one(seed):
        rng = random.Random(seed)
        family = rng.choice(families)
        b = FAMILIES[family](rng)
        n, rows = b.n + rng.randint(0, 2), b.rows
        projected = rng.random() < 0.6
        show = [v for v in range(1, n + 1) if v not in b.hidden] if projected else None
        if rng.random() < 0.1:
            rows.append(list(rng.choice(rows)))
        perm = list(range(1, n + 1))
        rng.shuffle(perm)
        sign = [rng.choice((-1, 1)) for _ in range(n + 1)]
        rows = [[(1 if l > 0 else -1) * sign[abs(l)] * perm[abs(l) - 1] for l in r] for r in rows]
        for r in rows:
            rng.shuffle(r)
        rng.shuffle(rows)
        path = directory / f"{family}-{seed}.cnf"
        with path.open("w") as stream:
            print("p cnf", n, len(rows), file=stream)
            if show is not None:
                print("c t pmc", file=stream)
                print("c p show", *sorted(perm[v - 1] for v in show), 0, file=stream)
            for r in rows:
                print(*r, 0, file=stream)
        common = ["--mode", "0", "--prob", "0", "--verb", "1"]
        candidate = common + ordinary_search(["--starwork"])
        cmd = f"{args.ganak} {' '.join(candidate)} {path}"
        try:
            got, output = solve(args.ganak, candidate, path, args.t)
            ref, _ = solve(args.ganak, common + ordinary_search(), path, args.t)
            counted = bool(re.search(r"\[star\] counted", output))
            if got is not None and ref is not None and got != ref:
                raise ValueError(f"{family}: with the star counter {got}, without {ref}")
        except ValueError as error:
            print(f"seed {seed}: {error}\n  {cmd}", flush=True)
            return family, "failed", False
        outcome = "timeout" if got is None or ref is None else "matched"
        if outcome == "timeout":
            print(f"seed {seed}: {family} timeout (candidate={got is None}, reference={ref is None})", flush=True)
        path.unlink()
        return family, outcome, counted

    with ThreadPoolExecutor(args.j) as pool:
        results = list(pool.map(one, range(args.seed, args.seed + args.num)))
    for family in sorted({r[0] for r in results}):
        mine = [r for r in results if r[0] == family]
        print(f"  {family:8} {len(mine):4} runs, {sum(r[2] for r in mine):4} counted by the star counter, "
              f"{sum(r[2] and r[1] == 'matched' for r in mine):4} of them checked, "
              f"{sum(r[1] == 'timeout' for r in mine)} timeouts, {sum(r[1] == 'failed' for r in mine)} failures")
    outcomes = [r[1] for r in results]
    print(f"{args.num} runs, {outcomes.count('matched')} matched, {outcomes.count('timeout')} timeouts, "
          f"{outcomes.count('failed')} failures (base seed {args.seed})")
    raise SystemExit(int("failed" in outcomes))


if __name__ == "__main__":
    main()
