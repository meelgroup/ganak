"""Exact counting of nonempty set-valued graph colorings with nested allowed prefixes.
No use of instance names, expected values, or comment metadata for solving.
The parser accepts unweighted unprojected DIMACS only (one clause per line).
"""


class Reject(Exception):
    pass


def need(test, msg):
    if not test:
        raise Reject(msg)


def read_cnf(path):
    # All positive clauses must be one nonempty prefix per row.
    # All negatives must be full matching edges between two distinct rows.
    # Infer width from number of positive requirements. Clause order is immaterial.
    def clauses():
        with open(path, "rb") as f:
            header = False
            n = 0
            for line in f:
                a = line.split()
                if not a:
                    continue
                if a[0] == b"c":
                    need(
                        a[1:2]
                        not in ([b"p"], [b"ind"], [b"weight"], [b"show"], [b"project"])
                        and (a[1:2] != [b"t"] or a[2:] == [b"mc"]),
                        "annotations",
                    )
                    continue
                if a[0] == b"p":
                    need(not header and len(a) == 4 and a[1] == b"cnf", "header")
                    header = True
                    nv, nc = map(int, a[2:])
                    need(0 < nv <= 2000000 and 0 < nc <= 100000000, "size")
                    yield nv, nc
                    continue
                need(header and len(a) >= 2 and a[-1] == b"0", "layout")
                row = list(map(int, a[:-1]))
                need(all(1 <= abs(x) <= nv for x in row), "range")
                n += 1
                yield row
            need(header and n == nc, "length")

    it = clauses()
    nv, nc = next(it)
    pos = []
    neg = []
    need(nc <= 4000000, "use streaming front end for larger CNFs")
    for row in it:
        if row[0] > 0:
            pos.append(row)
        else:
            need(len(row) == 2 and row[1] < 0, "negative shape")
            neg.append((-row[0] - 1, -row[1] - 1))
    n = len(pos)
    need(n and nv % n == 0 and n <= 2000, "rows")
    q = nv // n
    need(q <= 64, "width")
    b = []
    for i, x in enumerate(sorted(map(sorted, pos))):
        need(len(x) <= q and x == list(range(i * q + 1, i * q + 1 + len(x))), "prefix")
        b.append(len(x))
    edge = {}
    for x, y in neg:
        u, c = divmod(x, q)
        v, d = divmod(y, q)
        need(c == d and u != v, "edge shape")
        if u > v:
            u, v = v, u
        edge[u, v] = edge.get((u, v), 0) | (1 << c)
    g = [set() for _ in range(n)]
    for (u, v), m in edge.items():
        need(m == (1 << q) - 1, "missing edge")
        g[u].add(v)
        g[v].add(u)
    return g, q, b


def find_anchor(g, q, reverse=False):
    for a in reversed(range(len(g))) if reverse else range(len(g)):
        if len(g[a]) < q - 1:
            continue
        X = set(g[a])
        cl = [a]
        while X and len(cl) < q:
            b = max(X, key=lambda x: (len(g[x] & X), x if reverse else -x))
            cl.append(b)
            X &= g[b]
        if len(cl) == q:
            return tuple(cl)
    raise Reject("no saturating clique found")


def bits(x):
    while x:
        t = x & -x
        yield t
        x -= t


def anchor_domains(g, q, cl):
    domains = [(1 << q) - 1 for _ in g]
    todo = list(cl)
    for i, u in enumerate(cl):
        domains[u] = 1 << i
    while todo:
        u = todo.pop()
        m = domains[u]
        for v in g[u]:
            d = domains[v]
            if d & m:
                domains[v] = d & ~m
                if not domains[v]:
                    return None
                if domains[v].bit_count() == 1:
                    todo.append(v)
    return domains


def components(g, D):
    avail = set(D)
    while avail:
        comp = [avail.pop()]
        for u in comp:
            for v in g[u] & avail:
                if D[u] & D[v]:
                    comp.append(v)
                    avail.remove(v)
        yield comp
