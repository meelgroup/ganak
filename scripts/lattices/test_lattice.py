"""Compare interval, direct implication and closure counts with Boolean enumeration."""

import io
import json
import random
import subprocess
import tempfile
from contextlib import redirect_stdout
from pathlib import Path

import bounds
import closure
import poset
from recognize import closure_clauses, pair_clauses, recognize


def brute(n, clauses):
    return sum(
        all(any(bool(x & (1 << (abs(v) - 1))) == (v > 0) for v in c) for c in clauses)
        for x in range(1 << n)
    )


def test(folder):
    rng = random.Random(891)
    source = folder / "input.cnf"
    for i in range(50):
        n = 4 if i % 2 else 8
        mask = list(range(1, n + 1))
        rng.shuffle(mask)
        mask = [rng.choice([-x, x]) for x in mask]
        clauses = [
            (-mask[x], mask[x | k])
            for x in range(n)
            for k in (1, 2, 4)
            if k < n and not x & k
        ]
        if i % 3:
            clauses.append((rng.choice(mask) * rng.choice([-1, 1]),))
        rng.shuffle(clauses)
        bounds.write_dimacs(source, n, clauses)
        expected = brute(n, clauses)
        for exe in ["fast", "residual"]:
            out = subprocess.check_output([bounds.ROOT / exe, source, "10"], text=True)
            assert int(dict(x.split() for x in out.splitlines())["count"]) == expected
        parsed = poset.parse(source)
        if parsed["free"]:
            target = folder / f"bounds-{i}"
            with redirect_stdout(io.StringIO()):
                bounds.run(source, target, 3, 3, 8, 10)
            summary = json.loads((target / "summary.json").read_text())
            assert int(summary["lower"]) == expected == int(summary["upper"]), summary
    for d in (2, 3):
        n = (1 << d) - 1
        for _ in range(10):
            clauses = list(closure_clauses(n)) + [
                (rng.choice([-1, 1]) * rng.randint(1, n),)
            ]
            bounds.write_dimacs(source, n, clauses)
            assert int(recognize(source)["count"]) == brute(n, clauses)
    # A missing orientation or arbitrary extra constraint invalidates a match.
    for n, body in [(7, list(closure_clauses(7))), (8, list(pair_clauses(8)))]:
        bounds.write_dimacs(source, n, body)
        recognize(source)
        for altered in [body[1:], body + [(1, 2)]]:
            bounds.write_dimacs(source, n, altered)
            try:
                recognize(source)
            except poset.Unsupported:
                pass
            else:
                raise AssertionError("alteration accepted")
    print("50 signed implication systems and 20 pinned closure inputs checked")


if __name__ == "__main__":
    closure.run()
    with tempfile.TemporaryDirectory() as tmp:
        test(Path(tmp))
