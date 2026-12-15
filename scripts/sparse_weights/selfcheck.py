"""Small independent exhaustive controls of three ways to count paired rational weights."""

import json
import math
import pathlib
import random
import tempfile
import time
from fractions import Fraction as Q

from condition import read, run
from encode import lt, reduce_weights


def truth(clause, b):
    return any(bool(b & (1 << (abs(x) - 1))) == (x > 0) for x in clause)


def sat(clauses, b):
    return all(truth(c, b) for c in clauses)


def brute(n, clauses, w):
    return sum(
        (
            math.prod(
                w.get(i if b & (1 << (i - 1)) else -i, Q(1)) for i in range(1, n + 1)
            )
            for b in range(1 << n)
            if sat(clauses, b)
        ),
        Q(0),
    )


def write(path, n, clauses, w):
    body = ["c t wmc", f"p cnf {n} {len(clauses)}"] + [
        " ".join(map(str, c)) + " 0" for c in clauses
    ]
    for x, v in w.items():
        # Controls have exact binary fractions with <=3 fractional bits.
        body.append(f"c p weight {x} {float(v):.3f} 0")
    path.write_text("\n".join(body) + "\n")


def quick(maxbits=7):
    ntests = 0
    for b in range(maxbits + 1):
        for lim in range(1 + (1 << b)):
            for sign in (-1, 1):
                clauses = list(lt(list(range(2, b + 2)), lim, sign))
                for assignment in range(1 << (b + 1)):
                    expected = (bool(assignment & 1) != (sign == 1)) or (
                        (assignment >> 1) < lim
                    )
                    assert sat(clauses, assignment) == expected, (b, lim, assignment)
                    ntests += 1
    return ntests


def main():
    t = time.monotonic()
    rng = random.Random(23673)
    summary = dict(
        comparator_rows=quick(),
        synthetic=0,
        all_equal=0,
        declined=[],
        variants=0,
        solver_calls=0,
    )
    with tempfile.TemporaryDirectory() as d:
        path = pathlib.Path(d) / "control.cnf"
        for i in range(80):
            n = rng.randrange(3, 8)
            clauses = [
                [
                    x * rng.choice([-1, 1])
                    for x in rng.sample(range(1, n + 1), rng.randint(1, min(3, n)))
                ]
                for _ in range(rng.randint(1, 9))
            ]
            labels = rng.sample(range(1, n + 1), rng.randint(1, min(n, 4)))
            w = {
                x * sign: Q(rng.choice([0, 1, 2, 3, 4, 5, 7, 8, 11]), 8)
                for x in labels
                for sign in (-1, 1)
            }
            for x in range(1, n + 1):
                if x not in w:
                    w[x] = w[-x] = Q(1)
            write(path, n, clauses, w)
            nr, body, weights = read(path)
            assert nr == n and w == weights
            target = brute(n, clauses, w)
            summary["synthetic"] += 1
            r = {arm: run(path, arm, 4, 4) for arm in ["condition", "single", "direct"]}
            for key, rec in r.items():
                summary["solver_calls"] += len(rec["arms"])
                if rec["status"] == "exact":
                    if Q(rec["value"]) != target:
                        summary["declined"].append(
                            [i, key, rec["value"], str(target), path.read_text()]
                        )
                else:
                    summary["declined"].append([i, key, rec.get("reason")])
            summary["all_equal"] += int(
                all(
                    rec["status"] == "exact" and Q(rec["value"]) == target
                    for rec in r.values()
                )
            )
            if i < 40:
                # The full number of assignments over the fresh bits is checked separately.
                nv, rows, scale = reduce_weights(nr, body, w)
                if nv <= 14:
                    z = [list(map(int, l.split()[:-1])) for l in rows]
                    assert scale * sum(sat(z, a) for a in range(1 << nv)) == target
                    summary["variants"] += 1
        for line in [
            "c p show 1 0",
            "c ind 1 0",
            "c p weight 1 0.5 0",
            "c p weight 1 0.5 0\nc p weight 1 0.5 0\nc p weight -1 0.5 0",
            "c p weight 1 -0.5 0\nc p weight -1 0.5 0",
        ]:
            path.write_text("p cnf 2 1\n1 2 0\n" + line + "\n")
            try:
                read(path)
            except ValueError:
                pass
            else:
                raise AssertionError(line)
        summary["invalid_rejected"] = 5
    assert not summary["declined"], summary
    summary["wall_s"] = time.monotonic() - t
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
