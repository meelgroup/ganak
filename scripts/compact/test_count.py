"""Exhaustive end-to-end checks using an external Ganak binary."""

import os
from pathlib import Path
import random
import subprocess
import tempfile
import unittest

from count import count, DENSE


class Compaction(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.path = self.root / "source.cnf"

    def test_counts(self):
        rng = random.Random(218)
        for n in range(10):
            for i in range(12):
                ids = rng.sample(range(1, n + 1), rng.randrange(n + 1))
                clauses = []
                for _ in range(rng.randrange(9)):
                    width = rng.randint(int(bool(ids)), min(4, len(ids)))
                    clauses.append(
                        [v * rng.choice([-1, 1]) for v in rng.sample(ids, width)]
                    )
                expected = sum(
                    all(
                        any(bool(x & (1 << (abs(v) - 1))) == (v > 0) for v in row)
                        for row in clauses
                    )
                    for x in range(1 << n)
                )
                data = [str(x) for row in clauses for x in row + [0]]
                self.path.write_text(
                    f"c t mc\np cnf {n} {len(clauses)}\n" + " \n ".join(data)
                )
                info, decimal = count(self.path, os.getenv("GANAK", "ganak"), self.root)
                self.assertEqual(
                    info["active"], len({abs(v) for row in clauses for v in row})
                )
                self.assertEqual(int(decimal), expected)

    def test_reject(self):
        for text in [
            "c p show 1 0\n",
            "c ind 1 0\n",
            "c t wmc\n",
            "c p weight 1 0.1 0\n",
            "p cnf 2 1\n3 0",
            "p cnf 2 1\n1",
            "p cnf 2 0\n0",
            "p cnf 1 2\n0",
        ]:
            if text.startswith("c"):
                text += "p cnf 1 0\n"
            self.path.write_text(text)
            p = subprocess.run(
                [DENSE, "compact", self.path, self.root / "out"], capture_output=True
            )
            self.assertNotEqual(p.returncode, 0)


if __name__ == "__main__":
    unittest.main()
