"""Count plain DIMACS after omitting unused variable IDs. The last line is the restored count."""

import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile

DENSE = Path(__file__).with_name("dense").resolve()


def count(source, ganak, directory):
    compact = directory / "active.cnf"
    stats = json.loads(subprocess.check_output([DENSE, "compact", source, compact]))
    if stats["active"] == 0:
        # The only clauses possible in a zero-variable CNF are empty clauses.
        digits = b"0" if stats["clauses"] else b"1"
    else:
        raw = subprocess.check_output(
            [
                ganak,
                "--mode",
                "0",
                "--threads",
                "1",
                "--prob",
                "0",
                "--seed",
                "0",
                "--verb",
                "0",
                compact,
            ]
        )
        values = re.findall(rb"^c s exact arb int ([0-9]+)\s*$", raw, re.MULTILINE)
        if len(values) != 1:
            raise ValueError("expected one exact integer from Ganak")
        digits = values[0]
    # GMP handles decimal outputs beyond Python's conversion limit.
    result = directory / "answer"
    subprocess.run(
        [DENSE, "restore", str(stats["free"]), result], input=digits, check=True
    )
    return stats, result.read_text()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cnf", type=Path)
    parser.add_argument("--ganak", default="ganak")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        info, value = count(args.cnf, args.ganak, Path(tmp))
        print("c", json.dumps(info))
        print("s mc", value)
