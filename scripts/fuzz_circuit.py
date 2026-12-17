#!/usr/bin/env python3
# Fuzz the circuit and parity counter (--circuitwork) against normal counting.
# Usage: scripts/fuzz_circuit.py [--num N] [--ganak build/ganak] [-j 16]
#
# Generators build random gate networks in several CNF encodings (one
# clause per truth-table row, merged rows, wide AND/OR definitions), ripple
# adders with word comparisons, and parity systems with a few other
# clauses. They add constraints on random signals, duplicated signals
# asserted equal, free variables and units, then rename and complement all
# variables and shuffle clauses and literals. Each input is counted once
# with the circuit counter, with a random budget so that some runs stop
# midway, and once without it.
import argparse, itertools, os, random, re, subprocess, sys
from multiprocessing import Pool


class Net:
    def __init__(self):
        self.nv, self.cls = 0, []

    def new(self):
        self.nv += 1
        return self.nv

    def table(self, rng, ins, tab):
        """o <-> tab(ins); bit r of tab is the output for row r (input j = bit j)."""
        o, k = self.new(), len(ins)
        rows = [r for r in range(1 << k)]
        if rng.random() < 0.5:  # one clause per row
            for r in rows:
                self.cls.append([-ins[j] if r >> j & 1 else ins[j] for j in range(k)]
                                + [o if tab >> r & 1 else -o])
            return o
        # Prime cubes of the output and its complement: a smaller encoding.
        for value in (0, 1):
            on = [r for r in rows if (tab >> r & 1) == value]
            for care in sorted(range(1 << k), key=lambda m: bin(m).count("1")):
                for r in on:
                    cube = r & care
                    if all((tab >> s & 1) == value for s in rows if s & care == cube):
                        c = [-ins[j] if cube >> j & 1 else ins[j] for j in range(k) if care >> j & 1]
                        c.append(o if value else -o)
                        if c not in self.cls:
                            self.cls.append(c)
        return o

    def wide_and(self, lits):
        o = self.new()
        self.cls += [[-o, l] for l in lits] + [[o] + [-l for l in lits]]
        return o


def lit(rng, signals):
    return rng.choice(signals) * rng.choice([-1, 1])


def gen_gates(rng):
    """A random network of mixed gates with constraints on random signals."""
    net = Net()
    signals = [net.new() for _ in range(rng.randint(3, 14))]
    for _ in range(rng.randint(5, 60)):
        kind = rng.random()
        if kind < 0.2:
            o = net.wide_and([lit(rng, signals) for _ in range(rng.randint(2, 5))])
        elif kind < 0.4:
            ins = rng.sample(signals, min(len(signals), rng.randint(2, 4)))
            o = net.table(rng, ins, sum(bin(r).count("1") % 2 << r for r in range(1 << len(ins))) ^
                          (rng.randrange(2) * ((1 << (1 << len(ins))) - 1)))
        else:
            ins = rng.sample(signals, min(len(signals), rng.randint(1, 3)))
            o = net.table(rng, ins, rng.randrange(1 << (1 << len(ins))))
        signals.append(o)
    for _ in range(rng.randint(0, 5)):
        net.cls.append([lit(rng, signals) for _ in range(rng.randint(1, 3))])
    if rng.random() < 0.3:  # one signal computed twice, the copies asserted equal
        a, b = rng.sample(signals, 2)
        x, y = net.table(rng, [a, b], 0x8), net.table(rng, [b, a], 0x8)
        net.cls += [[-x, y], [x, -y]]
    return net.nv, net.cls


def gen_words(rng):
    """x + y compared with z through ripple adders, with narrow word constraints."""
    net, w = Net(), rng.randint(2, 6)
    x, y, z = ([net.new() for _ in range(w)] for _ in range(3))
    z.append(net.new())
    s, carry = [], None
    for i in range(w):
        t = net.table(rng, [x[i], y[i]], 0x6)
        s.append(net.table(rng, [t, carry], 0x6) if carry else t)
        carry = net.table(rng, [x[i], y[i], carry], 0xE8) if carry else net.table(rng, [x[i], y[i]], 0x8)
    s.append(carry)
    lt = None
    for i in range(w + 1):  # s < z, least significant bit first
        bit_lt, eq = net.table(rng, [s[i], z[i]], 0x4), net.table(rng, [s[i], z[i]], 0x9)
        lt = net.table(rng, [bit_lt, eq, lt], 0xEA) if lt else bit_lt
    net.cls.append([lt if rng.random() < 0.7 else -lt])
    for word in (x, y, z):
        if rng.random() < 0.5:
            net.cls.append([v * rng.choice([-1, 1]) for v in rng.sample(word, min(2, len(word)))])
    return net.nv, net.cls


def gen_parity(rng):
    """Parity equations as complete clause families, plus a few other clauses."""
    nv = rng.randint(4, 40)
    cls = []
    for _ in range(rng.randint(1, nv)):
        scope = rng.sample(range(1, nv + 1), rng.randint(2, min(6, nv)))
        parity = rng.randrange(2)
        for signs in itertools.product([1, -1], repeat=len(scope)):
            if signs.count(-1) % 2 == parity:
                cls.append([s * v for s, v in zip(signs, scope)])
    for _ in range(rng.choice([0, 0, rng.randint(1, 12)])):
        cls.append([v * rng.choice([-1, 1]) for v in rng.sample(range(1, nv + 1), rng.randint(1, 4))])
    return nv, cls


def gen_mixed(rng):
    """A circuit and a parity system side by side, as separate components."""
    n1, c1 = rng.choice([gen_gates, gen_words])(rng)
    n2, c2 = gen_parity(rng)
    return n1 + n2, c1 + [[l + n1 if l > 0 else l - n1 for l in c] for c in c2]


GENERATORS = [gen_gates, gen_gates, gen_words, gen_parity, gen_mixed]


def scramble(rng, nv, cls):
    nv += rng.randint(0, 3)  # free variables
    if rng.random() < 0.15:
        cls.append([rng.choice([-1, 1]) * rng.randint(1, nv)])
    if rng.random() < 0.05 and cls:
        cls.append(list(rng.choice(cls)))
    perm = list(range(1, nv + 1))
    rng.shuffle(perm)
    sign = [rng.choice([-1, 1]) for _ in range(nv + 1)]
    cls = [[(1 if l > 0 else -1) * sign[abs(l)] * perm[abs(l) - 1] for l in c] for c in cls]
    for c in cls:
        rng.shuffle(c)
    rng.shuffle(cls)
    return nv, cls


def run(ganak, opts, fname, timeout):
    try:
        out = subprocess.run([ganak] + opts + [fname], capture_output=True, text=True,
                             timeout=timeout).stdout
    except subprocess.TimeoutExpired:
        return None, ""
    m = re.search(r"^c s exact arb int (\d+)", out, re.M)
    return (int(m.group(1)) if m else "NOCOUNT"), out


def one(args):
    seed, ganak, tmpdir, timeout = args
    rng = random.Random(seed)
    nv, cls = scramble(rng, *rng.choice(GENERATORS)(rng))
    fname = os.path.join(tmpdir, f"circuit-{seed}.cnf")
    with open(fname, "w") as f:
        f.write(f"p cnf {nv} {len(cls)}\n")
        for c in cls:
            f.write(" ".join(map(str, c)) + " 0\n")
    # The root counters that run first would take most of these small inputs.
    opts = ["--circuitwork", str(rng.choice([300, 30000, 5000000, 500000000, 500000000])), "--verb", "1",
            "--groupedsweep", "0", "--finitework", "0", "--placementcnt", "0"]
    got, out = run(ganak, opts, fname, timeout)
    ref, _ = run(ganak, ["--circuitwork", "0"], fname, timeout)
    counted = "[circuit] counted" in out
    msg = None
    if got == "NOCOUNT" or ref == "NOCOUNT":
        msg = f"no count / crash: {out[-500:]}"
    elif got is not None and ref is not None and got != ref:
        msg = f"WRONG: circuit {got} vs normal {ref}"
    if msg is None:
        os.unlink(fname)
        return seed, None, counted
    return seed, f"{msg}\n  ganak {' '.join(opts)} {fname}", counted


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--num", type=int, default=500)
    p.add_argument("--ganak", default="build/ganak")
    p.add_argument("--seed", type=int, default=random.randrange(1 << 30))
    p.add_argument("-j", type=int, default=16)
    p.add_argument("-t", type=float, default=30)
    a = p.parse_args()
    tmpdir = "fuzz-circuit-out"
    os.makedirs(tmpdir, exist_ok=True)
    fails = counted = 0
    with Pool(a.j) as pool:
        jobs = [(a.seed + i, a.ganak, tmpdir, a.t) for i in range(a.num)]
        for seed, err, cnt in pool.imap_unordered(one, jobs):
            counted += cnt
            if err:
                fails += 1
                print(f"seed {seed}: {err}", flush=True)
    print(f"{a.num} runs, {counted} counted directly, {fails} failures (base seed {a.seed})")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
