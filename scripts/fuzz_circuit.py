#!/usr/bin/env python3
# Fuzz the circuit counter (--circuitcnt) against brute force.
# Random circuits over up to 12 inputs (gates given by full truth tables or by
# the compact AND/OR encoding) with a few constraint clauses on random signals,
# then renamed, sign-flipped, shuffled, and sometimes with duplicate clauses.
# Usage: scripts/fuzz_circuit.py [--num N] [--ganak build/ganak] [-j 16]
import argparse, itertools, os, random, subprocess, sys
from multiprocessing.pool import ThreadPool as Pool  # workers only wait on subprocesses

def build(rng):
    """(n, clauses, model count) of a random circuit CNF."""
    n, cls, fn = 0, [], {}
    k = rng.randint(2, 12)
    ins = list(range(1, k + 1))
    n = k
    sig = ins[:]
    for _ in range(rng.randint(1, 40)):
        n += 1
        src = rng.sample(sig, rng.randint(1, min(3, len(sig))))
        if rng.random() < 0.3:  # o <-> AND of literals: (-o | l) for each l, (o | -l...)
            lits = [s * rng.choice([1, -1]) for s in src]
            cls += [[-n, l] for l in lits] + [[n] + [-l for l in lits]]
            fn[n] = lambda val, lits=lits: all(val[abs(l)] == (l > 0) for l in lits)
        else:
            tab = [rng.randint(0, 1) for _ in range(1 << len(src))]
            for row in itertools.product([0, 1], repeat=len(src)):
                idx = sum(b << i for i, b in enumerate(row))
                cls.append([-s if b else s for s, b in zip(src, row)] + [n if tab[idx] else -n])
            fn[n] = lambda val, src=src, tab=tab: tab[sum(val[s] << i for i, s in enumerate(src))]
        sig.append(n)
    cons = [[rng.choice(sig) * rng.choice([1, -1]) for _ in range(rng.randint(1, 3))]
            for _ in range(rng.randint(0, 4))]
    cls += cons
    count = 0
    for bits in range(1 << k):
        val = {v: (bits >> (v - 1)) & 1 for v in ins}
        for o in sig[k:]: val[o] = int(fn[o](val))
        count += all(any(val[abs(l)] == (l > 0) for l in c) for c in cons)
    perm = list(range(1, n + 1)); rng.shuffle(perm)
    ren = {v: perm[v - 1] * rng.choice([1, -1]) for v in range(1, n + 1)}
    cls = [[ren[l] if l > 0 else -ren[-l] for l in c] for c in cls]
    for c in cls: rng.shuffle(c)
    if rng.random() < 0.3: cls += rng.sample(cls, max(1, len(cls) // 10))
    rng.shuffle(cls)
    return n, cls, count

def run(args, seed):
    n, cls, want = build(random.Random(seed))
    path = os.path.join(args.out, f"circuit-{seed}.cnf")
    with open(path, "w") as f:
        f.write(f"c fuzz_circuit seed {seed}: {want} models\np cnf {n} {len(cls)}\n")
        for c in cls: f.write(" ".join(map(str, c)) + " 0\n")
    out = subprocess.run([args.ganak, "--verb", "1", path], capture_output=True, text=True).stdout
    got = [l.split()[-1] for l in out.splitlines() if l.startswith("c s exact arb int")]
    used = any("[circuit]" in l and "counted T" in l for l in out.splitlines())
    ok = got == [str(want)]
    if ok: os.remove(path)
    return seed, ok, used, want, got

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--num", type=int, default=300)
    ap.add_argument("--seed", type=int, default=random.randrange(1 << 30))
    ap.add_argument("--ganak", default="build/ganak")
    ap.add_argument("--out", default="fuzz-circuit-out")
    ap.add_argument("-j", type=int, default=os.cpu_count())
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    with Pool(args.j) as p:
        res = p.map(lambda s: run(args, s), range(args.seed, args.seed + args.num))
    bad = [r for r in res if not r[1]]
    for seed, _, used, want, got in bad:
        print(f"WRONG seed {seed}: expected {want}, got {got}, circuit counter used: {used}")
    print(f"seed {args.seed}: {args.num} CNFs, {sum(r[2] for r in res)} counted by the circuit "
          f"counter, {len(bad)} wrong (in {args.out}/)")
    sys.exit(1 if bad else 0)

if __name__ == "__main__":
    main()
