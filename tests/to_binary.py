# SPDX-License-Identifier: MIT

"""From the text of `bdnnf dump` and `bdnnf dump-proof` back to the binary files, to test the checker
on damaged ones. Also used by count_fuzzer."""


def varint(x):
    out = bytearray()
    while x > 127:
        out.append(x & 127 | 128)
        x >>= 7
    return bytes(out) + bytes([x])


def varints(xs):
    return b"".join(map(varint, xs))


def frame(kind, nodes, data):
    size = len(data).to_bytes(4, "little")
    return bytes([kind, 0, 0, 0]) + nodes.to_bytes(4, "little") + size * 2 + bytes(4) + data + size


def circuit(lines):
    """Uncompressed, in one frame, without the checksums (the Lean checker does not look at them)."""
    def gaps(xs):
        xs = sorted(set(xs))
        return varints([len(xs)] + [x - y - 1 if i else x for i, (x, y) in enumerate(zip(xs, [0] + xs))])

    def lits(ls):
        nonlocal nvars
        ls = list(map(int, ls))
        nvars = max([nvars, *map(abs, ls)])
        return gaps(2 * abs(x) + (x < 0) for x in ls)

    def child(me, c):
        return varint({"F": 0, "T": 1}[c] if c in "FT" else me - int(c) + 1)
    nodes = []
    root = None
    nvars = 0
    for t in map(str.split, lines):
        if t[0] == "root":
            root = {"F": 0, "T": 1}.get(t[1]) if t[1] in "FT" else int(t[1])
        elif t[1:2] == ["or"]:
            arcs = [a.split("->") for a in " ".join(t[2:]).split(";")]
            nodes.append(varints([1, len(arcs)]) + b"".join(lits(ls.split()) + child(int(t[0]), c.strip()) for ls, c in arcs))
        elif t[1:2] == ["and"]:
            part = {"kids": [], "units": [], "free": []}
            to = "kids"
            for w in t[2:]:
                if w in part:
                    to = w
                else:
                    part[to].append(w)
            nodes.append(varints([4 * bool(part["units"]) + 8 * bool(part["free"]), len(part["kids"])])
                         + b"".join(child(int(t[0]), c) for c in part["kids"])
                         + (lits(part["units"]) if part["units"] else b"")
                         + (gaps(map(int, part["free"])) if part["free"] else b""))
            nvars = max([nvars, *map(int, part["free"])])
    head = varints([nvars, 0])
    return (b"\x89BDNNF\r\n" + bytes([2, 0, 0, 0, len(head), 0, 0, 0]) + head + frame(1, len(nodes), b"".join(nodes))
            + frame(2, 0, varints([len(nodes), 0, 0, root])))


def proof(lines, nvars, nclauses):
    """For a CNF with nvars variables and nclauses clauses. The steps get new IDs, without holes."""
    ids = {i: i for i in range(1, nclauses + 1)}
    last, node = nclauses, 0
    out = [b"GNKPROOF", varints([nvars, nclauses])]

    def diff(to):
        nonlocal node
        d, node = to - node, to
        return 2 * d if d >= 0 else -2 * d - 1

    def id_list(now, xs):  # one that does not exist becomes the ID of the step itself
        xs = [ids.get(int(x), now) for x in xs]
        return varints([len(xs)] + [2 * x + 1 if x <= nclauses else 2 * (now - x) for x in xs])
    for t in map(str.split, lines):
        if t[1] == "d":
            out.append(varint(3) + id_list(last + 1, t[2:-1]))
            continue
        last += 1
        if t[1] == "n":
            out.append(varints([4 * diff(int(t[2])) + 1, int(t[3])]))
        elif t[1] == "r":
            out.append(varint(2))
        else:
            end = t.index("0", 1)
            out.append(varint(4 * (end - 1)))
            before = 0
            for x in sorted(map(int, t[1:end]), key=abs):
                v = abs(x)
                out.append(varint((4 * (v - before) if v <= nvars else 4 * diff(v - nvars + 1) + 1) + 2 * (x < 0)))
                before = v
            out.append(id_list(last, t[end + 1:-1]))
        ids[int(t[0])] = last
    return b"".join(out)
