#!/usr/bin/env python3
# Fuzz definition completion (--defcomplete) against brute force and against
# --defcomplete 0. Random projected CNFs made of one-sided definitions of
# auxiliary variables (rule clauses "body -> head": totalizer merges, one-sided
# AND/OR, chains), constraints that use the auxiliaries in the other polarity,
# plus noise that must make the completion decline for some variables: two
# heads in a clause, cycles, undefined auxiliaries in bodies, two-sided gates,
# heads used in both polarities. Projected, sometimes weighted (mode 1).
# Usage: scripts/fuzz_defcomplete.py [--num N] [--seed S] [--ganak build/ganak] [-j 8]
import argparse, itertools, os, random, re, subprocess, sys, tempfile
from fractions import Fraction
from multiprocessing.pool import ThreadPool as Pool
if __package__:
    from .fuzz_direct import ordinary_search
else:
    from fuzz_direct import ordinary_search

def gen(rng):
    nx = rng.randint(2, 7)
    xs = list(range(1, nx + 1))
    cls, aux = [], []
    nv = nx
    def new():
        nonlocal nv
        nv += 1
        aux.append(nv)
        return nv
    def pool():
        return xs + aux
    for _ in range(rng.randint(1, 4)):
        kind = rng.choice(["tot", "and", "or", "chain", "rules"])
        if kind == "tot" and len(pool()) >= 2:
            # one-sided totalizer merge of two unary numbers
            a = rng.sample(pool(), rng.randint(1, 2))
            b = rng.sample(pool(), rng.randint(1, 2))
            out = [new() for _ in range(len(a) + len(b))]
            for i in range(len(a) + 1):
                for j in range(len(b) + 1):
                    if i + j == 0: continue
                    c = [out[i + j - 1]]
                    if i: c.append(-a[i - 1])
                    if j: c.append(-b[j - 1])
                    cls.append(c)
        elif kind == "and":
            ins = rng.sample(pool(), min(len(pool()), rng.randint(1, 3)))
            y = new()
            cls.append([y] + [-v * rng.choice([1, 1, 1, -1]) if v in xs else -v for v in ins])
        elif kind == "or":
            ins = rng.sample(pool(), min(len(pool()), rng.randint(1, 3)))
            y = new()
            for v in ins: cls.append([y, -v])
        elif kind == "chain":
            prev = rng.choice(xs)
            for _ in range(rng.randint(1, 4)):
                y = new()
                cls.append([y, -prev, rng.choice(xs) * rng.choice([1, -1])])
                prev = y
        else:
            y = new()
            for _ in range(rng.randint(0, 4)):
                body = rng.sample(pool()[:-1], min(len(pool()) - 1, rng.randint(0, 3)))
                cls.append([y] + [-v if v in aux else v * rng.choice([1, -1]) for v in body])
    # constraints: auxiliaries negative, projection either way
    for _ in range(rng.randint(0, 5)):
        vs = rng.sample(pool(), min(len(pool()), rng.randint(1, 3)))
        cls.append([-v if v in aux else v * rng.choice([1, -1]) for v in vs])
    # noise
    for _ in range(rng.randint(0, 3)):
        r = rng.random()
        if r < 0.2 and len(aux) >= 2:      # two heads
            a, b = rng.sample(aux, 2)
            cls.append([a, b, rng.choice(xs) * rng.choice([1, -1])])
        elif r < 0.4 and len(aux) >= 2:    # possible cycle
            a, b = rng.sample(aux, 2)
            cls.append([a, -b]); cls.append([b, -a])
        elif r < 0.6:                      # free auxiliary in a body
            z = new()
            if aux[:-1]: cls.append([rng.choice(aux[:-1]), -z, rng.choice(xs)])
            if rng.random() < 0.5: cls.append([z, rng.choice(xs) * rng.choice([1, -1])])
        elif r < 0.8 and aux:              # reverse direction of a gate
            y = rng.choice(aux)
            cls.append([-y, rng.choice(pool()) * rng.choice([1, -1])])
        else:                              # random clause over everything
            vs = rng.sample(range(1, nv + 1), min(nv, rng.randint(1, 3)))
            cls.append([v * rng.choice([1, -1]) for v in vs])
    if rng.random() < 0.5:                 # heads negative instead
        flip = set(aux)
        cls = [[-l if abs(l) in flip else l for l in c] for c in cls]
    if rng.random() < 0.3:                 # random renaming of single auxiliaries
        flip = set(v for v in aux if rng.random() < 0.3)
        cls = [[-l if abs(l) in flip else l for l in c] for c in cls]
    show = xs if rng.random() < 0.8 else rng.sample(xs, rng.randint(1, nx))
    # the rest of the projection variables are then auxiliaries too
    weights = {}
    if rng.random() < 0.4:
        for v in show:
            if rng.random() < 0.7:
                weights[v] = (Fraction(rng.randint(0, 5), rng.randint(1, 4)), Fraction(rng.randint(-2, 5), rng.randint(1, 4)))
    perm = list(range(1, nv + 1)); rng.shuffle(perm)
    m = {v: perm[v - 1] for v in range(1, nv + 1)}
    mp = lambda l: m[abs(l)] * (1 if l > 0 else -1)
    cls = [sorted(set(mp(l) for l in c), key=abs) for c in cls]
    cls = [c for c in cls if not any(-l in c for l in c)]
    if rng.random() < 0.3 and len(xs) >= 4:
        # two auxiliaries that support each other: only acyclic rules may be completed
        a, b = new(), new()
        x = rng.sample(xs, 4)
        cls += [[a, -b, -x[0]], [b, -a, -x[1]], [-a, x[2]], [-b, x[3]]]
    rng.shuffle(cls)
    return nv, cls, sorted(m[v] for v in show), {m[v]: w for v, w in weights.items()}

def brute(nv, cls, show, weights):
    seen = set()
    for bits in itertools.product([False, True], repeat=nv):
        if all(any(bits[abs(l) - 1] == (l > 0) for l in c) for c in cls):
            seen.add(tuple(bits[v - 1] for v in show))
    total = Fraction(0)
    for a in seen:
        w = Fraction(1)
        for v, val in zip(show, a):
            if v in weights: w *= weights[v][0] if val else weights[v][1]
        total += w
    return total

def write(path, nv, cls, show, weights):
    with open(path, "w") as f:
        f.write(f"p cnf {nv} {len(cls)}\n")
        f.write("c t pwmc\n" if weights else "c t pmc\n")
        f.write("c p show " + " ".join(map(str, show)) + " 0\n")
        for v, (p, n) in weights.items():
            f.write(f"c p weight {v} {p} 0\nc p weight -{v} {n} 0\n")
        for c in cls: f.write(" ".join(map(str, c)) + " 0\n")

def run(ganak, path, weighted, opts):
    # the root counters would answer these small inputs before Arjun runs
    cmd = [ganak] + (["--mode", "1"] if weighted else []) + ordinary_search() + opts + [path]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    m = re.search(r"^c s exact arb (?:int|frac) (\S+)", r.stdout, re.M)
    if not m: return None, r.stdout[-2000:] + r.stderr[-2000:]
    done = re.search(r"\[defcomplete\].* completed: (\d+) .* applied: 1", r.stdout)
    return Fraction(m.group(1)), int(done.group(1)) if done else 0

def undetermined(path):
    """Does the CNF that ganak counts (--arjundebugcnf) have two models that
    agree on 'c p show' and differ on a 'c p optshow' variable? The counter
    branches on the optional variables, so they must be functions of the rest."""
    nv, cls, show, opt = 0, [], [], []
    for l in open(path):
        if l.startswith("p cnf"): nv = int(l.split()[2])
        elif l.startswith("c p show"): show = [int(x) for x in l.split()[3:-1]]
        elif l.startswith("c p optshow"): opt = [int(x) for x in l.split()[3:-1]]
        elif l[0] not in "cp" and l.strip(): cls.append([int(x) for x in l.split()[:-1]])
    used = sorted(set(abs(l) for c in cls for l in c) | set(show) | set(opt))
    if len(used) > 22: return False
    idx = {v: i for i, v in enumerate(used)}
    seen = {}
    for bits in itertools.product([False, True], repeat=len(used)):
        if all(any(bits[idx[abs(l)]] == (l > 0) for l in c) for c in cls):
            key = tuple(bits[idx[v]] for v in show)
            val = tuple(bits[idx[v]] for v in opt)
            if seen.setdefault(key, val) != val: return True
    return False

def one(args):
    seed, ganak, outdir = args
    rng = random.Random(seed)
    nv, cls, show, weights = gen(rng)
    if nv > 20: return seed, "skip", 0
    want = brute(nv, cls, show, weights)
    path = os.path.join(outdir, f"dc-{seed}.cnf")
    write(path, nv, cls, show, weights)
    extra = rng.choice([[], [], ["--arjun", "1", "--puura", "0"], ["--td", "0"], ["--arjunextend", "0"]])
    extra = extra + rng.choice([[], ["--defcompletejoin", "0"], ["--defcompletejoin", "0"]])
    # under 10 sampling variables ganak skips Puura: force it half of the time
    extra = extra + rng.choice([[], ["--arjunsamplcutoff", "0"]])
    # 1 and 2 make the "too many optional vars, start again" path common
    extra = extra + rng.choice([[], ["--defcompletemaxopt", "0"], ["--defcompletemaxopt", "1"], ["--defcompletemaxopt", "2"]])
    # the early probe gives up often at 1 and 2
    extra = extra + rng.choice([[], ["--defcompleteprobe", "0"], ["--defcompleteprobe", "1"], ["--defcompleteprobe", "2"]])
    dump = path + ".arjun"
    got, done = run(ganak, path, bool(weights), ["--defcomplete", "1", "--arjundebugcnf", dump] + extra)
    if os.path.exists(dump):
        if undetermined(dump):
            return seed, f"UNDETERMINED optional variable ({path}, {dump}, opts {extra})", 0
        os.remove(dump)
    off, _ = run(ganak, path, bool(weights), ["--defcomplete", "0"])
    if got != want or off != want:
        return seed, f"MISMATCH brute {want} on {got} off {off} ({path}, opts {extra}, {done})", 0
    os.remove(path)
    return seed, "ok", done

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--num", type=int, default=300)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--ganak", default="build/ganak")
    ap.add_argument("-j", type=int, default=4)
    a = ap.parse_args()
    outdir = "fuzz-defcomplete-out"
    os.makedirs(outdir, exist_ok=True)
    bad = fired = vars_done = ran = 0
    with Pool(a.j) as p:
        for seed, res, done in p.imap_unordered(one, [(a.seed * 1000003 + i, a.ganak, outdir) for i in range(a.num)]):
            if res == "skip": continue
            ran += 1
            if res != "ok":
                bad += 1
                print(seed, res, flush=True)
            fired += done > 0
            vars_done += done
    print(f"ran {ran} completion fired on {fired} completed vars {vars_done} mismatches {bad}")
    sys.exit(1 if bad else 0)
