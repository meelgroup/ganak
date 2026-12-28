#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Compare exact Ganak answers on two orders of an MCC weighted CNF."""

import argparse
import lzma
from pathlib import Path
import random
import re
import subprocess
import tempfile


def shuffle(text, seed):
    """Renumber variables and randomize literal and clause order.

    Accept one clause per line, preserving every price exactly as supplied.
    In particular a missing opposite price must remain unspecified.
    """
    lines = text.splitlines()
    headers = [x.split() for x in lines if x.startswith("p ")]
    if len(headers) != 1 or headers[0][:2] != ["p", "cnf"]:
        raise ValueError("expected one DIMACS header")
    n, m = map(int, headers[0][2:])
    rng = random.Random(seed)
    perm = list(range(1, n + 1))
    rng.shuffle(perm)
    perm.insert(0, 0)

    def literal(token):
        x = int(token)
        if not 1 <= abs(x) <= n:
            raise ValueError("bad DIMACS literal")
        return str(perm[x] if x > 0 else -perm[-x])

    comments = []
    clauses = []
    for line in lines:
        words = line.split()
        if not words or words[0] == "p":
            continue
        if words[0] == "c":
            if words[:3] == ["c", "p", "weight"]:
                words[3] = literal(words[3])
            elif words[:3] == ["c", "p", "show"] and words[-1] == "0":
                words[3:-1] = map(literal, words[3:-1])
            elif words[:2] == ["c", "p"]:
                raise ValueError("unsupported DIMACS directive")
            comments.append(" ".join(words))
            continue
        if words[-1] != "0":
            raise ValueError("expected one clause per line")
        row = words[:-1]
        rng.shuffle(row)
        clauses.append(" ".join([*map(literal, row), "0"]))
    if len(clauses) != m:
        raise ValueError("clause count does not match the header")
    rng.shuffle(clauses)
    return "\n".join([" ".join(headers[0]), *comments, *clauses]) + "\n"


def solve(binary, source, mode, alternate):
    cmd = [binary, "--threads", "1", "--seed", "0", "--mode", str(mode),
           "--verb", "1", "--prob", "0"]
    if alternate:
        cmd.extend(["--td", "0"])
    result = subprocess.run(cmd + [str(source)], check=True, stdout=subprocess.PIPE, text=True)
    statuses = re.findall(r"^s (.+)$", result.stdout, re.M)
    counts = re.findall(r"^c s exact arb frac (.+)$", result.stdout, re.M)
    if len(statuses) != 1 or len(counts) != 1:
        raise RuntimeError("expected one status and one exact fraction")
    for line in result.stdout.splitlines():
        if "[priced]" in line:
            print(line)
    return statuses[0], counts[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary")
    parser.add_argument("input", type=Path)
    parser.add_argument("--seed", type=int, default=501)
    parser.add_argument("--mode", type=int, default=1, choices=[1, 2])
    args = parser.parse_args()
    opener = lzma.open if args.input.suffix == ".xz" else open
    with opener(args.input, "rt") as source:
        original = source.read()
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "input.cnf"
        path.write_text(original)
        before = solve(args.binary, path, args.mode, False)
        path.write_text(shuffle(original, args.seed))
        after = solve(args.binary, path, args.mode, True)
    if after != before:
        raise RuntimeError(f"mismatched answers {before} and {after}")
    print("Both orders agree", *before)


if __name__ == "__main__":
    main()
