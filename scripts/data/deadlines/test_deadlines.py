import json
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

from deadlines import score


class TestDeadlines(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)
        (self.out / "plan.csv").write_text("name,arm\nx,stock\nx,cap\n")
        (self.out / "logs/x").mkdir(parents=True)

    def record(self, arm, seconds, status="solved", digest="abc"):
        row = dict(
            name="x",
            arm=arm,
            status=status,
            wall_s=seconds,
            count_sha256=digest if status == "solved" else "",
            reference_count_sha256="abc",
        )
        (self.out / "logs/x" / (arm + ".json")).write_text(json.dumps(row))

    def results(self):
        with redirect_stdout(StringIO()):
            return score(self.out)

    def test_deadlines(self):
        self.record("stock", 7200)
        self.record("cap", 3600)
        first, second = self.results()
        self.assertEqual(first["verified_gain"], 1)
        self.assertEqual(second["net"], 0)
        self.assertEqual(second["control_solved"], 1)

    def test_partial(self):
        self.record("stock", 3000)
        self.assertEqual(self.results()[0]["missing"], 1)
        self.record("cap", 3600, "timeout")
        first, second = self.results()
        self.assertEqual(first["loss"], 1)
        self.assertEqual(second["missing"], 1)
        self.record("cap", 20, "error")
        self.assertEqual(self.results()[0]["errors"], 1)

    def test_mismatch(self):
        self.record("stock", 800)
        self.record("cap", 500, digest="different")
        with self.assertRaises(ValueError):
            self.results()
