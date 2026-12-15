"""Recognize complete Boolean lattices with literal switches and arbitrary pins.
Input language is ordinary model-counting CNF, with no projection or weights.
"""

import collections
import json
import pathlib
import sys


class Unsupported(Exception):
    pass


def cnf(path):
    n = m = None
    clauses = []
    curr = []
    with open(path) as stream:
        for line in stream:
            words = line.split()
            if not words:
                continue
            if words[0] == "c":
                if len(words) >= 2 and words[1] in (
                    "ind",
                    "p",
                    "project",
                    "show",
                    "weight",
                ):
                    raise Unsupported("semantics")
                if len(words) >= 2 and words[1] == "t" and words[2:] != ["mc"]:
                    raise Unsupported("track")
                continue
            if words[0] == "p":
                if n is not None or len(words) != 4 or words[1] != "cnf":
                    raise Unsupported("header")
                n, m = map(int, words[2:])
                if not 1 <= n <= 4096:
                    raise Unsupported("size")
                continue
            if n is None:
                raise Unsupported("missing header")
            for s in words:
                x = int(s)
                if abs(x) > n:
                    raise Unsupported("range")
                if not x:
                    clauses.append(set(curr))
                    curr = []
                else:
                    curr.append(x)
    if curr or m != len(clauses):
        raise Unsupported("clause count")
    return n, clauses


def indices(bits):
    while bits:
        bit = bits & -bits
        bits ^= bit
        yield bit.bit_length() - 1


def parse(path):
    n, clauses = cnf(path)
    if n & (n - 1):
        raise Unsupported("order is not a power of 2")
    d = n.bit_length() - 1
    links = [[] for i in range(n)]
    units = []
    for c in clauses:
        if any(-x in c for x in c):
            continue
        if len(c) == 1:
            units.append(next(iter(c)))
        elif len(c) == 2:
            x, y = c
            i, j = abs(x) - 1, abs(y) - 1
            q = int((x < 0) == (y < 0))
            links[i].append((j, q))
            links[j].append((i, q))
        else:
            raise Unsupported("non-binary")
    flip = [None] * n
    flip[0] = 0
    q = [0]
    for i in q:
        for j, z in links[i]:
            if flip[j] is None:
                flip[j] = flip[i] ^ z
                q.append(j)
            if flip[j] != flip[i] ^ z:
                raise Unsupported("not switchable")
    if len(q) != n:
        raise Unsupported("disconnected")
    # Directed edges i -> j are interpreted as i true forcing j true in an upset.
    preds = [set() for i in range(n)]
    for c in clauses:
        if len(c) != 2:
            continue
        a, b = c
        if a == -b:
            continue
        if (a > 0) ^ flip[abs(a) - 1]:
            a, b = b, a
        preds[abs(b) - 1].add(abs(a) - 1)
    # Derive a bit mask from the atoms below each element. Confirm all order
    # covers and reject incomparable edges even if layer sizes match perfectly.
    masks = [None] * n
    roots = [x for x in range(n) if not preds[x]]
    if len(roots) != 1:
        raise Unsupported("root")
    root = roots[0]
    masks[root] = 0
    atoms = [x for x in range(n) if preds[x] == {root}]
    if len(atoms) != d:
        raise Unsupported("atoms")
    for j, x in enumerate(atoms):
        masks[x] = 1 << j
    unknown = set(i for i in range(n) if masks[i] is None)
    while unknown:
        prev = len(unknown)
        for i in list(unknown):
            if all(masks[j] is not None for j in preds[i]):
                masks[i] = 0
                for j in preds[i]:
                    masks[i] |= masks[j]
                unknown.remove(i)
        if len(unknown) == prev:
            raise Unsupported("cycle")
    if len(set(masks)) != n:
        raise Unsupported("bad labels")
    for i, p in enumerate(preds):
        m = masks[i]
        links = {masks[j] for j in p}
        if any(x & ~m for x in links) or any(
            m ^ (1 << j) not in links for j in indices(m)
        ):
            raise Unsupported("missing or spurious edge")
    lo, hi = set(), set()
    for x in units:
        i = abs(x) - 1
        m = masks[i]
        if (x > 0) ^ flip[i]:
            hi.update(j for j in range(n) if m & ~j == 0)
        else:
            lo.update(j for j in range(n) if j & ~m == 0)
    return dict(
        d=d,
        forced_false=sorted(lo),
        forced_true=sorted(hi),
        free=sorted(set(range(n)) - lo - hi),
        masks=masks,
        flip=flip,
        unsat=bool(lo & hi),
    )


def describe(a):
    d = a["d"]
    free = a["free"]
    import itertools

    print("dimension", d, "residual", len(free), "unsat", a["unsat"])
    for k in ["free", "forced_false", "forced_true"]:
        print(k, sorted(collections.Counter(m.bit_count() for m in a[k]).items()))
    lo, hi = a["forced_false"], a["forced_true"]
    print("max_false", [x for x in lo if not any(x != y and x & ~y == 0 for y in lo)])
    print("min_true", [x for x in hi if not any(x != y and y & ~x == 0 for y in hi)])
    for i in range(d):
        print(
            i,
            "free if set",
            sum(bool(m & (1 << i)) for m in free),
            "flippable",
            sum(m | (1 << i) in free for m in free if not m & (1 << i)),
        )
    print(
        "indistinguishable variables",
        [
            (i, j)
            for i, j in itertools.combinations(range(d), 2)
            if all(
                (x & ~(1 << i)) | (1 << j) in v
                for v in [lo, hi]
                for x in v
                if x & (1 << i) and not x & (1 << j)
            )
        ],
    )


if __name__ == "__main__":
    a = parse(sys.argv[1])
    describe(a)
    if len(sys.argv) > 2:
        pathlib.Path(sys.argv[2]).write_text(json.dumps(a, sort_keys=True))
