"""Recognize complete ordinary grid DIMACS.
Input language is ordinary model-counting CNF, with no projection or weights.
"""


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
                    "project",
                    "p",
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
