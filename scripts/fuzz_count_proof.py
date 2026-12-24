#!/usr/bin/env python3
# SPDX-License-Identifier: MIT

# Fuzz the proofs of the direct counters (ganak --certify without --compile) with the Lean checker.
# Usage: scripts/fuzz_count_proof.py [--num N] [--seed S] [--family F] [-j 12]
"""Every accepted proof must have the count of a plain run, also when the proof or the CNF was changed."""
import argparse
import itertools
import collections
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import random
import re
import subprocess

if __package__:
    from . import fuzz_circuit, fuzz_finite, fuzz_placement, fuzz_structure, fuzz_sweep
    from .fuzz_direct import scramble
else:
    import fuzz_circuit
    import fuzz_finite
    import fuzz_placement
    import fuzz_structure
    import fuzz_sweep
    from fuzz_direct import scramble


def scrambled(gen):
    return lambda rng: scramble(rng, *gen(rng), shuffle_literals=True)


def small_random(rng):
    nv = rng.randint(1, 12)
    return nv, [[v * rng.choice([-1, 1]) for v in rng.choices(range(1, nv + 1), k=rng.randint(1, 4))]
                for _ in range(rng.randint(0, 2 * nv))]


def selectors(rng):
    rows, nv = fuzz_sweep.selectors(rng, 0)
    return nv, rows


def colorings(rng):
    """One-hot; a third are off by one clause or one variable."""
    n, q = rng.randint(2, 9), rng.randint(2, 6)
    var = lambda v, c: v * q + c + 1
    rows = [[var(v, c) for c in range(q)] for v in range(n)]
    rows += [[-var(v, a), -var(v, b)] for v in range(n) for a in range(q) for b in range(a)]
    density = rng.choice([0.2, 0.4, 0.8])
    edges = [(v, w) for v in range(n) for w in range(v) if rng.random() < density]
    rows += [[-var(v, c), -var(w, c)] for v, w in edges for c in range(q)]
    if rng.random() < 0.33:
        v, w = rng.sample(range(n), 2)
        rng.choice([lambda: rows.pop(), lambda: rows.append([-var(v, 0), -var(w, 1)]),
                    lambda: rows.append([-var(v, 0), -var(w, 0)]), lambda: rows.append([-var(v, 0)])])()
    head, tail = rows[:n], rows[n:]
    rng.shuffle(head)
    rng.shuffle(tail)
    return n * q, head + tail


def binary_colorings(rng):
    n, bits = rng.randint(3, 8), rng.choice([2, 2, 3])
    q = rng.randint(2, 2 ** bits)
    names = rng.sample(range(1, n * bits + 1), n * bits)
    # the clause "v does not have value c"
    no = lambda v, c: [names[v * bits + b] * (-1 if c >> b & 1 else 1) for b in range(bits)]
    rows = [no(v, c) for v in range(n) for c in range(q, 2 ** bits)]
    density = rng.choice([0.3, 0.6, 1])
    rows += [no(v, c) + no(w, c) for v in range(n) for w in range(v) if rng.random() < density for c in range(q)]
    if rng.random() < 0.33 and rows:
        v, w = rng.sample(range(n), 2)
        rng.choice([lambda: rows.pop(rng.randrange(len(rows))), lambda: rows.append(no(v, 0) + no(w, 1)),
                    lambda: rows.append(no(v, 0)), lambda: rows.append(no(v, 0) + no(w, 0)[1:])])()
    rng.shuffle(rows)
    return n * bits, rows


def equations(rng):
    """Parity equations with few solutions, enough of them for CryptoMiniSat to use its matrix, and some clauses."""
    n = rng.randint(60, 90)
    rows = []
    for _ in range(int(n * 0.7)):
        vs, odd = rng.sample(range(1, n + 1), rng.choice([3, 3, 4])), rng.random() < 0.5
        rows += [c for signs in itertools.product([1, -1], repeat=len(vs))
                 if (sum(s < 0 for s in signs) % 2 == 0) == odd and (c := [s * v for s, v in zip(signs, vs)])]
    rows += [[v * rng.choice([1, -1]) for v in rng.sample(range(1, n + 1), 3)] for _ in range(int(n * 1.7))]
    rng.shuffle(rows)
    return n, rows


def joined(rng):
    """Circuits that share some of their inputs, each with a constraint; a third also have one that needs all inputs."""
    shared, rows = list(range(1, rng.randint(1, 5) + 1)), []
    nv = len(shared)

    def gate(a, b, c):
        nonlocal nv
        nv += 1
        table = rng.randrange(1, 255)
        rows.extend([nv if table >> i & 1 else -nv, *(-v if i >> j & 1 else v for j, v in enumerate((a, b, c)))] for i in range(8))
        return nv

    inputs = list(shared)
    for _ in range(rng.randint(2, 5)):
        own = list(range(nv + 1, nv + rng.randint(0, 5) + 1))
        nv += len(own)
        inputs += own
        nodes = rng.sample(shared, rng.randint(1, len(shared))) + own
        for _ in range(rng.randint(1, 6)):
            if len(nodes) > 2:
                nodes.append(gate(*rng.sample(nodes, 3)))
        rows += [[v * rng.choice([1, -1]) for v in rng.sample(nodes, min(len(nodes), 3))] for _ in range(rng.randint(0, 2))]
        rows.append([nodes[-1]])
    if rng.random() < 0.33 and len(inputs) > 2:
        carry = inputs[0]
        for a, b in zip(inputs[1::2], inputs[2::2]):
            carry = gate(carry, a, b)
        rows.append([carry, *inputs[-1:]])
    return nv, rows


FAMILIES = {
    "joined": scrambled(joined),
    "equations": equations,
    "binary": binary_colorings,
    "colorings": colorings,
    "parity": scrambled(fuzz_circuit.gen_parity),
    "gates": scrambled(fuzz_circuit.gen_gates),
    "words": scrambled(fuzz_circuit.gen_words),
    "mixed": scrambled(fuzz_circuit.gen_mixed),
    "random": scrambled(small_random),
    "finite": lambda rng: fuzz_finite.generate(rng)[:2],
    "placement": lambda rng: fuzz_placement.generate(rng)[:2],
    "selectors": selectors,  # scrambled they are not recognized
    **{name: lambda rng, gen=gen: gen(rng)[:2] for name, gen in fuzz_structure.FAMILIES.items()},
}


PROVERS = ["sat", "blocks", "domains", "labels", "placement", "circuit", "control", "parity", "inputs", "join", "relations", "solutions"]


def projection(rng, nv):
    """The shown variables: none, few or most of them."""
    share = rng.choice([0, 0.2, 0.5, 0.8, 0.95])
    return [v for v in range(1, nv + 1) if rng.random() < share]


def write_cnf(path, nv, rows, shown=None):
    with path.open("w") as f:
        print("p cnf", nv, len(rows), file=f)
        if shown is not None:
            print("c p show", *shown, 0, file=f)
        for row in rows:
            print(*row, 0, file=f)


def damage(rng, text):
    """One token or line changed."""
    lines = text.splitlines()
    i = rng.randrange(len(lines))
    how = rng.choice(["token", "token", "drop", "swap", "line", "cut"])
    toks = lines[i].split()
    if how == "line":
        del lines[i]
    elif how == "cut":
        del lines[i:]
    elif how == "drop":
        del toks[rng.randrange(len(toks))]
        lines[i] = " ".join(toks)
    elif how == "swap" and len(toks) > 1:
        a, b = rng.sample(range(len(toks)), 2)
        toks[a], toks[b] = toks[b], toks[a]
        lines[i] = " ".join(toks)
    else:
        nums = [j for j, t in enumerate(toks) if t.isdigit()]
        if nums:
            j = rng.choice(nums)
            toks[j] = str(max(0, int(toks[j]) + rng.choice([-1, 1])))
        else:
            toks[0] = rng.choice("tfesmp")
        lines[i] = " ".join(toks)
    return "".join(x + "\n" for x in lines)


class Fail(Exception):
    pass


class Timeout(Exception):
    pass


def call(cmd, timeout):
    try:
        return subprocess.run([str(c) for c in cmd], capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        raise Timeout from None


def count_of(out):
    m = re.search(r"^c s exact arb int (\d+)$", out, re.M)
    return int(m[1]) if m else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--num", type=int, default=500)
    ap.add_argument("--seed", type=int, default=random.randrange(1 << 30))
    ap.add_argument("--family", choices=FAMILIES)
    ap.add_argument("--prover", choices=PROVERS + ["all"])
    ap.add_argument("--proj", type=int, default=50, help="percent of the CNFs that are projected")
    ap.add_argument("--ganak", default="build/ganak")
    ap.add_argument("--checker", default="lean/.lake/build/bin/certify")
    ap.add_argument("-j", type=int, default=12)
    ap.add_argument("-t", type=float, default=10)
    args = ap.parse_args()
    out_dir = Path("fuzz-count-proof-out")
    out_dir.mkdir(exist_ok=True)

    def plain(cnf):
        r = call([args.ganak, "--verb", "0", "--arjun", "0", cnf], args.t)
        got = count_of(r.stdout)
        if r.returncode or got is None:
            raise Fail(f"plain run, exit {r.returncode}: {(r.stdout + r.stderr)[-500:]}")
        return got

    def check(cnf, proof):
        r = call([args.checker, "--count", cnf, proof], 3 * args.t)
        yes = "s CERTIFIED COUNT\n" in r.stdout
        no = "s NOT CERTIFIED\n" in r.stdout
        # a damaged file may also be refused as unreadable
        if r.returncode < 0 or yes != (r.returncode == 0) or (yes and no):
            raise Fail(f"no verdict, exit {r.returncode}: {(r.stdout + r.stderr)[-500:]}")
        return count_of(r.stdout) if yes else None

    tally = collections.Counter()

    def one(seed):
        rng = random.Random(seed)
        family = args.family or rng.choice(list(FAMILIES))
        nv, rows = FAMILIES[family](rng)
        prover = args.prover or rng.choice(PROVERS + ["all"])
        shown = projection(rng, nv) if rng.randrange(100) < args.proj else None
        base = out_dir / f"{family}-{seed}"
        cnf, proof, bad, other = (base.with_suffix(s) for s in (".cnf", ".proof", ".bad", ".other.cnf"))
        write_cnf(cnf, nv, rows, shown)
        res = "?"
        try:
            proof.unlink(missing_ok=True)
            r = call([args.ganak, "--verb", "1", "--arjun", "0", "--certify", proof,
                      *([] if prover == "all" else ["--prover", prover]), cnf], args.t)
            if r.returncode < 0 or "Assertion" in r.stderr:
                raise Fail(f"ganak --certify, exit {r.returncode}: {(r.stdout + r.stderr)[-500:]}")
            if r.returncode:
                if proof.exists():
                    raise Fail("a proof file is left behind though ganak failed")
                res = "declined"
            else:
                want = plain(cnf)
                if count_of(r.stdout) != want:
                    raise Fail(f"ganak --certify counts {count_of(r.stdout)}, a plain run {want}")
                got = check(cnf, proof)
                if got != want:
                    raise Fail(f"the checker proves {got}, ganak counts {want}")
                res, text = "certified", proof.read_text()
                for _ in range(4):
                    bad.write_text(damage(rng, text))
                    got = check(cnf, bad)
                    if got is not None and got != want:
                        raise Fail(f"a damaged proof proves {got}, there are {want}")
                    tally["damaged proof " + ("rejected" if got is None else "still right")] += 1
                if rows:
                    changed = [list(row) for row in rows]
                    i = rng.randrange(len(changed))
                    if rng.random() < 0.5:
                        del changed[i]
                    else:
                        j = rng.randrange(len(changed[i]))
                        changed[i][j] = -changed[i][j]
                    write_cnf(other, nv, changed, shown)
                    got = check(other, proof)
                    if got is not None and got != plain(other):
                        raise Fail(f"with a changed CNF the proof proves {got}")
                    tally["changed CNF " + ("rejected" if got is None else "still right")] += 1
                if nv:
                    v = rng.randint(1, nv)
                    now = sorted({*(range(1, nv + 1) if shown is None else shown)} ^ {v})
                    write_cnf(other, nv, rows, now)
                    got = check(other, proof)
                    if got is not None and got != plain(other):
                        raise Fail(f"with another projection the proof proves {got}")
                    tally["changed projection " + ("rejected" if got is None else "still right")] += 1
        except Timeout:
            res = res + ", timeout"
        except Fail as e:
            print(f"FAIL {family} seed {seed} prover {prover}: {e}\n  {cnf}", flush=True)
            return family, prover, "FAILED", shown is not None
        for f in (cnf, proof, bad, other):
            f.unlink(missing_ok=True)
        return family, prover, res, shown is not None

    with ThreadPoolExecutor(args.j) as pool:
        results = collections.Counter(pool.map(one, range(args.seed, args.seed + args.num)))
    for column in (0, 1, 3):
        table = collections.Counter()
        for key, k in results.items():
            name = key[column] if column < 3 else "projected" if key[3] else "all shown"
            table[name, key[2]] += k
        for (what, res), k in sorted(table.items()):
            print(f"{what:12} {res:20} {k}")
    for what, k in sorted(tally.items()):
        print(f"{what:31} {k}")
    failed = sum(k for (_, _, res, _), k in results.items() if res == "FAILED")
    print(f"{args.num} runs, {failed} failures (base seed {args.seed})")
    raise SystemExit(int(failed > 0))


if __name__ == "__main__":
    main()
