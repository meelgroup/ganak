"""Cross-check the opt-in Ganak header on real and randomized encodings."""

import itertools
import random
import subprocess
import sys
from collections import Counter
from pathlib import Path

rng = random.Random(38491)


def raw_count(n, cs):
    # Evaluate all 2^n assignments bit-parallel. Does not use any graph interpretation.
    N = 1 << n
    full = (1 << N) - 1
    truth = {}
    for i in range(n):
        step = 1 << i
        segment = ((1 << step) - 1) << step
        truth[i + 1] = segment * (full // ((1 << (2 * step)) - 1))
        truth[-i - 1] = full ^ truth[i + 1]
    result = full
    for clause in cs:
        r = 0
        for lit in clause:
            r |= truth[lit]
        result &= r
    return result.bit_count()


def direct(n, k, dom, edges):
    allowed = [[c for c in range(k) if d >> c & 1] for d in dom]
    return sum(all(t[u] != t[v] for u, v in edges) for t in itertools.product(*allowed))


def gen():
    onehot = rng.random() < 0.35
    b = rng.choice([2, 3])
    k = rng.randrange(2, 7) if onehot else 1 << b
    num = rng.randrange(2, 1 + min(6, 14 // (k if onehot else b)))
    strided = rng.choice([True, False])
    edges = [
        pair for pair in itertools.combinations(range(num), 2) if rng.random() < 0.5
    ]
    cs = []
    if onehot:
        n = num * k
        vars = list(range(1, n + 1))
        rng.shuffle(vars)
        for v in range(num):
            a = vars[v * k : (v + 1) * k]
            cs.append(a)
            cs.extend([[-x, -y] for x, y in itertools.combinations(a, 2)])
        for u, v in edges:
            cs.extend([[-vars[u * k + c], -vars[v * k + c]] for c in range(k)])
    else:
        n = num * b

        def block(u, c):
            return [
                (1 + j * num + u if strided else 1 + u * b + j)
                * (-1 if c >> j & 1 else 1)
                for j in range(b)
            ]

        for u in range(num):
            cs.extend([block(u, c) for c in range(k) if rng.random() < 0.3])
        for u, v in edges:
            cs.extend([block(u, c) + block(v, c) for c in range(k)])
        for c in cs:
            rng.shuffle(c)
    for _ in range(rng.randrange(4)):
        cs.append([rng.randrange(1, n + 1) * rng.choice([-1, 1])])
    if cs and rng.random() < 0.3:
        copy = rng.choice(cs)
        if not onehot or min(copy) < 0:
            cs.append(copy[:])
    rng.shuffle(cs)
    return n, cs


seed = 692403
r = random.Random(seed)
exe = Path(sys.argv[1]).resolve()


def run(raw, dump=False, budget=1500000000, timeout=30):
    args = [str(exe), "3", str(budget)]
    if dump:
        args.append("dump")
    return subprocess.run(args, input=raw, capture_output=True, timeout=timeout)


def encode(n, cs):
    return (
        f"c t mc\np cnf {n} {len(cs)}\n"
        + "".join(" ".join(map(str, c)) + " 0\n" for c in cs)
    ).encode()


def permute(n, cs):
    # Signed bijection preserves the entire model count; independently
    # permute the clauses and all their literals as well.
    tag = [v * r.choice([-1, 1]) for v in range(1, n + 1)]
    r.shuffle(tag)
    out = []
    for c in cs:
        t = [tag[abs(lit) - 1] * (1 if lit > 0 else -1) for lit in c]
        r.shuffle(t)
        out.append(t)
    r.shuffle(out)
    return tag, out


def small():
    stats = Counter()
    for i in range(360):
        n, clauses = gen()
        for case in range(2):
            tag, cs = permute(n, clauses)
            if case and cs:
                if i % 2:
                    r.choice(cs)[0] *= -1
                else:
                    cs.pop(r.randrange(len(cs)))
            p = run(encode(n, cs), budget=200000)
            prefix = "edited" if case else "clean"
            if p.returncode == 2:
                stats[prefix + "_declined"] += 1
                continue
            assert p.returncode == 0, (i, case, p.stderr)
            expect = raw_count(n, cs)
            assert int(p.stdout) == expect, (i, case, cs, p.stdout, expect, p.stderr)
            stats[prefix + "_checked"] += 1
            if b"canonical=1" in p.stderr:
                stats[prefix + "_canonical"] += 1
    # A cycle with inconsistent pairwise permutations is not an ordinary
    # coloring problem. Missing AMO or one edge row is also inadmissible.
    groups = [list(range(a, a + 3)) for a in (1, 4, 7)]
    basic = groups + [[-x, -y] for g in groups for x, y in itertools.combinations(g, 2)]
    good = basic + [
        [-groups[u][i], -groups[w][i]]
        for u, w in [(0, 1), (1, 2), (0, 2)]
        for i in range(3)
    ]
    p = run(encode(9, good))
    assert p.returncode == 0 and int(p.stdout) == 6
    wrong = good[:-3] + [[-groups[0][i], -groups[2][(i + 1) % 3]] for i in range(3)]
    for bad in (wrong, good[:-1], good[:3] + good[4:]):
        p = run(encode(9, bad))
        assert p.returncode == 2 and not p.stdout
        stats["reject_invalid_structure"] += 1
    # Full AMO still implies exactly one chosen value per vertex, even if
    # arbitrary independent permutations replace the edge matchings.
    for i in range(80):
        blocks = [r.sample(g, len(g)) for g in groups]
        shuffled = basic + [
            [-blocks[u][j], -blocks[w][j]]
            for u, w in [(0, 1), (1, 2), (0, 2)]
            for j in range(3)
        ]
        _, trial = permute(9, shuffled)
        p = run(encode(9, trial))
        assert p.returncode == 0 and int(p.stdout) == 6 and b"canonical=1" in p.stderr
        stats["permuted_onehot_triangle"] += 1
    # Likewise, edge tables can encode arbitrary permutations of four local
    # codes, a larger class than signed permutations of two Boolean bits.
    for i in range(80):
        code = [r.sample(range(4), 4) for _ in range(3)]

        def block(v, x):
            return [(2 * v + 1 + j) * (1 - 2 * (code[v][x] >> j & 1)) for j in range(2)]

        shuffled = [
            block(u, j) + block(w, j)
            for u, w in [(0, 1), (1, 2), (0, 2)]
            for j in range(4)
        ]
        _, trial = permute(6, shuffled)
        p = run(encode(6, trial))
        assert p.returncode == 0 and int(p.stdout) == 24 and b"canonical=1" in p.stderr
        stats["permuted_bit_triangle"] += 1
    return stats


if __name__ == "__main__":
    print(small())
    # A product outside the machine-word range must never wrap around.
    groups = [[2 * i + 1, 2 * i + 2] for i in range(64)]
    p = run(encode(128, groups + [[-a, -b] for a, b in groups]), budget=200000)
    assert p.returncode == 2 and not p.stdout and b"decline=solver" in p.stderr
    p = run(
        encode(
            9,
            [[1, 2, 3], [4, 5, 6], [7, 8, 9]]
            + [
                [-a, -b]
                for i in (1, 4, 7)
                for a, b in itertools.combinations(range(i, i + 3), 2)
            ],
        ),
        budget=1,
    )
    assert p.returncode == 2 and not p.stdout
