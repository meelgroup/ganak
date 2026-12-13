import os
import random
import re
import subprocess
import sys
import tempfile
from pathlib import Path


def test(binary):
    rng = random.Random(92077)
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / "relabel.cnf"
        for trial in range(10):
            n = 14
            clauses = [[i, i + 1] for i in range(1, n)] + [
                rng.sample(range(1, n + 1), 3) for _ in range(12)
            ]
            count = sum(
                all(any(x & 1 << (i - 1) for i in c) for c in clauses) for x in range(1 << n)
            )
            data = []
            for j in range(20):
                v = [rng.choice([-1, 1]) * (j * n + i + 1) for i in range(n)]
                rng.shuffle(v)
                data.extend([[v[k - 1] for k in c] for c in clauses])
            rng.shuffle(data)
            f.write_text(
                f"p cnf {n * 20} {len(data)}\n"
                + "".join(" ".join(map(str, c)) + " 0\n" for c in data)
            )
            t = subprocess.check_output(
                [
                    binary,
                    "--mode",
                    "0",
                    "--prob",
                    "0",
                    "--threads",
                    "1",
                    "--verb",
                    "1",
                    "--arjun",
                    "0",
                    "--groupedsweep",
                    "0",
                    "--colorcnt",
                    "0",
                    "--tditers",
                    "4",
                    str(f),
                ],
                stderr=subprocess.STDOUT,
                timeout=30,
                env=dict(os.environ, GANAK_RESIDUAL_MEMO="1"),
            )
            m = re.search(rb"^c s exact arb int (\d+)$", t, re.M)
            if not m or int(m[1]) != count**20:
                raise ValueError("Incorrect relabel count")
            metrics = re.findall(rb"residual-memo\] probes (\d+) hits (\d+)", t)
            print(trial, count, metrics, flush=True)
            if not metrics or tuple(map(int, metrics[-1])) != (20, 19):
                raise ValueError("Expected 19 hits in 20 probes")


if __name__ == "__main__":
    test(sys.argv[1])
