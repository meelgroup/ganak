"""One-sided witness construction and projected support counting. Python 3, dd.cudd."""

import collections
import functools
import heapq


class Decline(Exception):
    pass


def check(ok, reason):
    if not ok:
        raise Decline(reason)


def read(p):
    n = None
    P = []
    C = []
    nc = 0
    listed = False
    with open(p) as f:
        for line in f:
            a = line.split()
            if not a:
                continue
            if a[0] == "c":
                if a[1:3] == ["p", "show"]:
                    check(a[-1] == "0", "support")
                    P.extend(map(int, a[3:-1]))
                    listed = True
                else:
                    check(
                        a[1:2]
                        not in (["weight"], ["ind"], ["p"], ["show"], ["project"])
                        and (a[1:2] != ["t"] or a[2:] == ["pmc"]),
                        "annotation",
                    )
            elif a[0] == "p":
                check(n is None and len(a) == 4 and a[1] == "cnf", "header")
                n, m = map(int, a[2:])
                check(0 < n <= 150000 and 0 <= m <= 450000, "dimension cap")
            else:
                check(n and a[-1] == "0", "layout")
                ns = tuple(dict.fromkeys(map(int, a[:-1])))
                nc += 1
                check(all(1 <= abs(l) <= n for l in ns), "range")
                if not any(-l in ns for l in ns):
                    C.append(ns)
    check(
        n is not None
        and nc == m
        and listed
        and len(P) == len(set(P))
        and all(1 <= x <= n for x in P),
        "malformed",
    )
    return n, P, C


def units(C):
    O = collections.defaultdict(list)
    Q = collections.deque()
    U = set()
    for i, c in enumerate(C):
        if not c:
            return None, None
        if len(c) == 1:
            Q.append(c[0])
        for x in c:
            O[x].append(i)
    live = [True] * len(C)
    while Q:
        x = Q.popleft()
        if -x in U:
            return None, None
        if x in U:
            continue
        U.add(x)
        for i in O[x]:
            live[i] = False
        for i in O[-x]:
            if live[i]:
                ys = tuple(y for y in C[i] if -y not in U)
                if not ys:
                    return None, None
                if len(ys) == 1:
                    Q.append(ys[0])
    return U, [tuple(x for x in c if -x not in U) for i, c in enumerate(C) if live[i]]


def compile_plan(C, P, maxcut=10, gates=True, policy="short"):
    # Each rule chooses a value by one polarity, or by a subformula forcing
    # the output in both directions. Cyclic dependencies become existential roots.
    T = set(P)
    H = {abs(x) for c in C for x in c} - T
    O = collections.defaultdict(list)
    E = set()
    for i, c in enumerate(C):
        for x in c:
            if abs(x) in H:
                O[x].append(i)
        if len(c) == 2:
            E.add(c)
            E.add(c[::-1])
    rules = []
    deps = []
    rev = collections.defaultdict(list)
    ready = []

    def priority(j):
        x, rs, kind = rules[j]
        if policy == "asc":
            return abs(x)
        if policy == "desc":
            return -abs(x)
        if policy == "long":
            return -len(rs)
        if policy == "neg":
            return int(x > 0)
        if policy == "pos":
            return int(x < 0)
        return len(rs)

    def rule(x, cs, kind):
        j = len(rules)
        rs = tuple(tuple(y for y in C[i] if y != x) for i in cs)
        D = {abs(y) for c in rs for y in c if abs(y) in H}
        rules.append((x, rs, kind))
        deps.append(len(D))
        for d in D:
            rev[d].append(j)
        if not D:
            heapq.heappush(ready, (priority(j), j))

    for v in sorted(H):
        for x in [v, -v]:
            rule(x, O[x], "side")
            if gates and len(O[x]) >= 2:
                for i in O[x]:
                    if all((-x, -y) in E for y in C[i] if y != x):
                        rule(x, [i], "gate")
    out = []
    extra = []
    precut = None
    while H:
        if ready:
            _, r = heapq.heappop(ready)
            v = abs(rules[r][0])
            if v not in H:
                continue
            out.append(rules[r])
        else:
            if precut is None:
                precut = len(H)
            if len(extra) >= maxcut:
                return out, extra, precut, len(H)
            v = max(
                H,
                key=lambda v: (
                    sum(deps[r] == 1 and abs(rules[r][0]) in H for r in rev[v]),
                    len(rev[v]),
                    -v,
                ),
            )
            extra.append(v)
        H.remove(v)
        for i in rev[v]:
            deps[i] -= 1
            if not deps[i] and abs(rules[i][0]) in H:
                heapq.heappush(ready, (priority(i), i))
    return out, extra, precut or 0, 0


def calculate(
    n,
    P,
    C,
    stat,
    scan=False,
    maxcut=12,
    order="asc",
    gates=True,
    manager=None,
    truth=False,
):
    stat.update(n=n, clauses=len(C), projected=len(P))
    U, C = units(C)
    if U is None:
        stat["conflict"] = True
        return set() if truth else 0
    fixed = set(map(abs, U))
    PP = sorted(set(P) - fixed)
    stat.update(units=len(U), active_clauses=len(C), unfixed_projected=len(PP))
    if len(PP) > 3000:
        raise Decline("visible dimension")
    plan, extra, precut, remaining = compile_plan(C, PP, maxcut, gates)
    stat.update(
        peel=len(plan),
        gates=sum(k == "gate" for x, rs, k in plan),
        before_cut=precut,
        cut=len(extra),
        remain=remaining,
    )
    if remaining:
        raise Decline("cut cap")
    if scan:
        raise Decline("plan accepted")
    from dd.cudd import BDD

    b = manager or BDD(memory_estimate=400 * 2**20)
    b.configure(reordering=False)
    if order == "desc":
        PP.reverse()
    elif order == "support":
        PP = [i for i in P if i not in fixed]
    elif order == "occ":
        freq = collections.Counter(abs(x) for c in C for x in c)
        PP.sort(key=lambda i: -freq[i])
    b.declare(*map(str, PP + extra))
    V = {x: b.var(str(x)) for x in PP + extra}

    def lit(x):
        return V[x] if x > 0 else ~V[-x]

    def disj(c):
        a = b.false
        for y in c:
            a = a | lit(y)
            if a == b.true:
                break
        return a

    def limit():
        if len(b) > 1800000:
            raise Decline("BDD nodes")

    for j, (x, rs, kind) in enumerate(plan):
        val = b.true
        for c in rs:
            val = val & disj(c)
            if val == b.false:
                break
        V[abs(x)] = ~val if x > 0 else val
        if j % 128 == 0:
            limit()
    # Retain ALL original simplified clauses. Only a support-preserving
    # substitution is used, including for the gate subformula recognition.
    root = b.true
    for j, c in enumerate(C):
        root = root & disj(c)
        if j % 128 == 0:
            limit()
        if root == b.false:
            break
    stat["pre_exist_nodes"] = len(root)
    if extra:
        root = b.exist(list(map(str, extra)), root)
    stat["support_nodes"] = len(root)
    if truth:
        return {
            tuple(int(r[str(i)]) if i not in fixed else int(i in U) for i in P)
            for r in b.pick_iter(root, care_vars=set(map(str, PP)))
        }
    # Never use the library floating point count. Exact signed-edge traversal.
    L = len(PP)

    def depth(f):
        return L if f == b.false or f == b.true else f.level

    @functools.lru_cache(None)
    def models(f):
        if f == b.true:
            return 1
        if f == b.false:
            return 0
        if f.negated:
            return (1 << (L - depth(f))) - models(~f)
        i = f.level
        check(i < L, "auxiliary escaped abstraction")
        lo, hi = f.low, f.high
        return (models(lo) << (depth(lo) - i - 1)) + (models(hi) << (depth(hi) - i - 1))

    z = models(root) << (depth(root))
    models.cache_clear()
    return z
