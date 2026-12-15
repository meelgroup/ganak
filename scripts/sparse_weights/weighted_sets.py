"""Lift the set-valued coloring reduction to literal-weighted counting.
Uses the same full-CNF decoder and clique reducer as the separate unweighted
implementation. It does not import any reference solutions."""

import functools
import json
import math
import pathlib
import resource
import sys
import tempfile
import time
from collections import Counter
from fractions import Fraction as Q

from condition import digest, read

sys.dont_write_bytecode = True
D = pathlib.Path(__file__).resolve().parent
from set_core import Reject, anchor_domains, components, find_anchor, need, read_cnf


def integers(w, k):
    """Factor all rational weights into a global scale and primitive integer pairs."""
    fac = Q(1)
    nz = {}
    for i in sorted(x for x in w if x > 0):
        pos, neg = w[i], w[-i]
        if pos == neg:
            fac *= pos
            continue
        d = math.lcm(pos.denominator, neg.denominator)
        a, b = int(pos * d), int(neg * d)
        r = math.gcd(a, b)
        fac *= Q(r, d)
        v, j = divmod(i - 1, k)
        nz.setdefault(v, {})[j] = (a // r, b // r)
    return fac, nz


def terms(g, q, deadline, dom, W, stats):
    # Terminal coefficients multiply already summed rows. Unweighted deadline
    # q allows any nonempty submask on a residual isolated row.
    def glue(P, R):
        need(len(P) * len(R) <= 5000, "term limit")
        ans = Counter()
        for a, x in P.items():
            for b, y in R.items():
                ans[tuple(sorted(a + b))] += x * y
        return ans

    def eliminate(d):
        stats["branches"] += 1
        need(stats["branches"] <= 100000, "branch limit")
        fixed = []
        fac = 1
        todo = [v for v in d if d[v].bit_count() == 1]
        while todo:
            u = todo.pop()
            m = d.pop(u)
            if u in W or deadline[u] < q:
                fixed.append((u, m, False))
            for v in g[u] & d.keys():
                if d[v] & m:
                    d[v] ^= m
                    if not d[v]:
                        return Counter()
                    if d[v].bit_count() == 1:
                        todo.append(v)
        chunks = []
        for c in components(g, d):
            if len(c) > 1:
                chunks.append(c)
                continue
            u = c[0]
            if u in W or deadline[u] < q:
                fixed.append((u, d[u], True))
            else:
                fac *= 2 ** d[u].bit_count() - 1
        result = Counter({tuple(sorted(fixed)): fac})
        for c in chunks:
            result = glue(result, split(tuple(sorted((v, d[v]) for v in c))))
        return result

    @functools.lru_cache(maxsize=10000)
    def split(t):
        d = dict(t)
        u = min(
            d,
            key=lambda x: (
                d[x].bit_count(),
                -sum((d[x] & d[y]).bit_count() for y in g[x] & d.keys()),
                x,
            ),
        )
        k = d.pop(u)
        m = k
        need(k.bit_count() <= 15, "large domain")
        z = Counter()
        while m:
            nxt = d.copy()
            for v in g[u] & d.keys():
                nxt[v] &= ~m
                if not nxt[v]:
                    break
            else:
                local = eliminate(nxt)
                if u in W or deadline[u] < q:
                    local = glue(local, {((u, m, False),): 1})
                z.update(local)
                need(len(z) <= 5000, "term limit")
            m = (m - 1) & k
        return z

    return eliminate(dict(enumerate(dom)))


def bindings(q, term, b, W, stats):
    """Subset DP over exact labelled slot permutations and an alternating sum
    for the weighted isolated rows. All arithmetic here is integer."""
    tested = [(u, m) for u, m, f in term if f and u in W]
    need(len(tested) <= 10, "too many free weighted rows")
    stats["max_free"] = max(stats["max_free"], len(tested))
    steps = q * (1 << (q - 1)) * (1 << len(tested))
    stats["step_bound"] += steps
    need(stats["step_bound"] <= 80000000, "step bound")
    guards = [[] for _ in range(q)]
    factors = [[1] * q for _ in range(q)]
    for u, m, free in term:
        if not (free and u in W):
            guards[b[u] - 1].append((m, free))
        if not free and u in W:
            for j, (p, n) in W[u].items():
                for slot in range(q):
                    factors[j][slot] *= p if m & (1 << slot) else n
    ans = 0
    for omitted in range(1 << len(tested)):
        edge = [list(v) for v in factors]
        for k, (u, m) in enumerate(tested):
            for j in range(q):
                p, n = W[u].get(j, (1, 1))
                for slot in range(q):
                    if m & (1 << slot) and not (omitted & (1 << k) and j < b[u]):
                        edge[j][slot] *= p + n
                    else:
                        edge[j][slot] *= n
        a = [0] * (1 << q)
        a[0] = 1
        for S in range(1, 1 << q):
            j = S.bit_count() - 1
            w = 1
            for m, free in guards[j]:
                if not (m & S):
                    w = 0
                    break
                if free:
                    w *= (1 << m.bit_count()) - (1 << (m & ~S).bit_count())
            if not w:
                continue
            v = 0
            z = S
            while z:
                s = z & -z
                z ^= s
                v += a[S ^ s] * edge[j][s.bit_length() - 1]
            a[S] = v * w
        ans += (-1 if omitted.bit_count() % 2 else 1) * a[-1]
    return ans


def solve(p, stats):
    with open(p, "rb") as f:
        hdr = next((x for x in f if x.startswith(b"p cnf ")), b"").split()
        need(
            len(hdr) == 4 and int(hdr[2]) <= 16384 and int(hdr[3]) <= 1000000,
            "raw size limit",
        )
    n, clauses, w = read(p)
    with tempfile.TemporaryDirectory() as d:
        path = pathlib.Path(d) / "body.cnf"
        path.write_bytes(
            ("p cnf %s %s\n" % (n, len(clauses))).encode() + b"".join(clauses)
        )
        g, q, b = read_cnf(path)
    need(q <= 18, "slot limit")
    scale, W = integers(w, q)
    stats.update({"rows": len(g), "slots": q, "weighted_rows": len(W)})
    if not scale:
        return Q(0)
    K = find_anchor(g, q)
    stats["clique"] = K
    d = anchor_domains(g, q, K)
    if d is None:
        return Q(0)
    poly = terms(g, q, b, d, W, stats)
    stats["terms"] = len(poly)
    result = sum(mult * bindings(q, t, b, W, stats) for t, mult in poly.items())
    need(result >= 0, "negative result")
    return scale * result


if __name__ == "__main__":
    sys.set_int_max_str_digits(100000)
    for name in sys.argv[1:]:
        p = pathlib.Path(name)
        stats = Counter()
        t = time.monotonic()
        cpu = time.process_time()
        out = dict(input=p.name, sha256=digest(p), stats=stats)
        try:
            out.update(status="exact", value=str(solve(p, stats)))
        except (Reject, ValueError, ZeroDivisionError) as e:
            out.update(status="decline", reason=str(e))
        out.update(
            wall_s=time.monotonic() - t,
            cpu_s=time.process_time() - cpu,
            maxrss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        )
        print(json.dumps(out), flush=True)
