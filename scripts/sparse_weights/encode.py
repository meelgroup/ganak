"""One-call ordinary #SAT reduction of exact nonnegative paired rational WMC."""

import math
import pathlib
import tempfile
from fractions import Fraction as Q


def lt(bits, limit, guard):
    """Emit conjunction enforcing guard => binary(bits, little endian) < limit."""
    if limit == 0:
        yield [-guard]
        return
    if limit >= 1 << len(bits):
        return
    prefix = [-guard]
    m = limit - 1
    for j in reversed(range(len(bits))):
        if (m >> j) & 1:
            prefix.append(-bits[j])
        else:
            yield prefix + [-bits[j]]


def reduce_weights(n, clauses, w, max_aux=2048):
    out = list(clauses)
    last = n
    scale = Q(1)
    for x in sorted(v for v in w if v > 0):
        pos, neg = w[x], w[-x]
        if pos == neg:
            scale *= pos
            continue
        denom = math.lcm(pos.denominator, neg.denominator)
        a, b = int(pos * denom), int(neg * denom)
        d = math.gcd(a, b)
        a //= d
        b //= d
        scale *= Q(d, denom)
        bits = (max(a, b) - 1).bit_length()
        if last + bits - n > max_aux:
            raise ValueError("auxiliary bit cap exceeded")
        fresh = list(range(last + 1, last + bits + 1))
        last += bits
        for sign, bound in ((x, a), (-x, b)):
            for row in lt(fresh, bound, sign):
                out.append((" ".join(map(str, row)) + " 0\n").encode())
    return last, out, scale


def single(path, deadline, max_bits, rec):
    from condition import invoke, read

    n, clauses, w = read(path)
    nv, rows, scale = reduce_weights(n, clauses, w)
    rec.update(aux=nv - n, extra_clauses=len(rows) - len(clauses), scale=str(scale))
    if not scale:
        return Q(0)
    with tempfile.TemporaryDirectory() as d:
        target = pathlib.Path(d) / "compiled.cnf"
        target.write_bytes(
            ("p cnf %s %s\n" % (nv, len(rows))).encode() + b"".join(rows)
        )
        return scale * invoke(target, 0, deadline, rec["arms"])
