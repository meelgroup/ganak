"""Only build reachable Skolem graph nodes. Remove satisfied witness clauses by proof."""

import functools
import json
import os
import resource
import sys
import time
from collections import Counter
from pathlib import Path

from projected import Decline, check, compile_plan, read, units


def graph(C, P, extra, plan, stats):
    # Signed integer DAG. Internal nodes are n-ary conjunctions.
    nv = max(P + extra + [0])
    true = nv + 1
    lookup = {}
    nodes = {}
    V = {v: v for v in P + extra}
    known = set()

    def AND(xs):
        terms = set()
        for x in xs:
            if x == -true or -x in terms:
                return -true
            if x != true:
                terms.add(x)
        if not terms:
            return true
        if len(terms) == 1:
            return next(iter(terms))
        key = tuple(sorted(terms))
        if key not in lookup:
            z = true + len(nodes) + 1
            nodes[z] = key
            lookup[key] = z
        return lookup[key]

    def lit(x):
        return V[x] if x > 0 else -V[-x]

    for x, rs, kind in plan:
        for c in rs:
            known.add(frozenset((x,) + c))
            if kind == "gate":
                for y in c:
                    known.add(frozenset((-x, -y)))
        pos = AND(-AND(-lit(y) for y in c) for c in rs)
        V[abs(x)] = pos if x < 0 else -pos
    checks = [c for c in C if frozenset(c) not in known]
    root = AND(-AND(-lit(y) for y in c) for c in checks)
    stats.update(unresolved_clauses=len(checks), dag_nodes=len(nodes))
    refs = Counter({abs(root): 1})
    freq = Counter({abs(root): 1})
    for x in reversed(nodes):
        if x in refs:
            for y in nodes[x]:
                refs[abs(y)] += 1
                freq[abs(y)] = min(10**60, freq[abs(y)] + freq[x])
    stats.update(live=len(refs))
    return true, nodes, root, refs, freq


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
    policy="short",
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
    if order in ["first", "last"]:
        first = list(dict.fromkeys(abs(x) for c in C for x in c))
        orderkey = {v: j for j, v in enumerate(first)}
        PP.sort(key=lambda i: orderkey.get(i, 10**9), reverse=order == "last")
    plan, extra, precut, remaining = compile_plan(C, PP, maxcut, gates, policy)
    if policy == "auto" and not remaining:

        def covered(plan):
            return sum(
                len(rs) + (len(rs[0]) if kind == "gate" else 0) for x, rs, kind in plan
            )

        best = covered(plan)
        stat["selected"] = "short"
        for name in ["neg", "pos"]:
            proposed, newextra, prec, remain = compile_plan(C, PP, maxcut, gates, name)
            if not remain and covered(proposed) > best:
                plan, extra, precut = proposed, newextra, prec
                best = covered(plan)
                stat["selected"] = name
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
    true, nodes, root, refs, freq = graph(C, PP, extra, plan, stat)
    del C, plan
    from dd.cudd import BDD

    b = manager or BDD(memory_estimate=350 * 2**20)
    b.configure(reordering=False)
    if order == "desc":
        PP.reverse()
    elif order == "support":
        PP = [i for i in P if i not in fixed]
    elif order == "occ":
        PP.sort(key=lambda i: -refs[i])
    elif order == "path":
        PP.sort(key=lambda i: -freq[i])
    elif order == "rare":
        PP.sort(key=lambda i: freq[i])
    elif order == "dfs":
        todo = [abs(root)]
        seen = set()
        seq = []
        while todo:
            x = todo.pop()
            if x in seen:
                continue
            seen.add(x)
            if x in nodes:
                todo.extend(sorted(map(abs, nodes[x])))
            elif x in PP:
                seq.append(x)
        PP = seq + [i for i in PP if i not in seq]
    b.declare(*map(str, PP + extra))
    V = {x: b.var(str(x)) for x in PP + extra}
    V[true] = b.true

    def lit(x):
        return V[x] if x > 0 else ~V[-x]

    peak = 0
    for x, c in nodes.items():
        if x not in refs:
            continue
        y = b.true
        for v in c:
            y = y & lit(v)
            refs[abs(v)] -= 1
            if not refs[abs(v)]:
                del V[abs(v)]

        V[x] = y
        if x % 2048 == 0:
            peak = max(peak, len(b))
            if peak > 1800000:
                raise Decline("BDD nodes")
    stat["sampled_peak_live"] = peak
    z = lit(root)
    del V
    stat["pre_exist_nodes"] = len(z)
    if extra:
        z = b.exist(list(map(str, extra)), z)
    stat["support_nodes"] = len(z)
    if truth:
        return {
            tuple(int(r[str(i)]) if i not in fixed else int(i in U) for i in P)
            for r in b.pick_iter(z, care_vars=set(map(str, PP)))
        }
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

    ans = models(z) << (depth(z))
    models.cache_clear()
    return ans


def run(p, **opts):
    d = dict(file=Path(p).name, **opts)
    t = time.perf_counter()
    cpu = time.process_time()
    try:
        z = calculate(*read(p), d, **opts)
        d.update(count=str(z), status="exact")
    except (Decline, RecursionError, MemoryError, ValueError) as e:
        d.update(status="decline", reason=str(e))
    d.update(
        wall=time.perf_counter() - t,
        cpu=time.process_time() - cpu,
        maxrss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    return d


if __name__ == "__main__":
    sys.setrecursionlimit(20000)
    for p in sys.argv[1:]:
        print(
            json.dumps(
                run(
                    p,
                    scan="SCAN" in os.environ,
                    maxcut=int(os.environ.get("CUT", "12")),
                    order=os.environ.get("ORDER", "asc"),
                    gates="NOGATE" not in os.environ,
                    policy=os.environ.get("POLICY", "auto"),
                )
            ),
            flush=True,
        )
