#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Require guarded to count a projected CNF again with three unused variables.

Run on both original guarded successes, e.g.
  scripts/check_guarded_padding.py build/ganak t05-bayes/{80df*,ab41f*}.cnf.xz
"""

import argparse
import lzma
from pathlib import Path
import re
import subprocess
import tempfile


def append_unused(text):
    """Leave every clause intact. Project the first and third fresh variables."""
    lines = text.splitlines(keepends=True)
    header = next(i for i, line in enumerate(lines) if line.startswith('p cnf '))
    show = next(i for i, line in enumerate(lines) if line.startswith('c p show '))
    _, _, variables, clauses = lines[header].split()
    n = int(variables)
    lines[header] = f'p cnf {n + 3} {clauses}\n'
    lines[show] = f'c p show {n + 1} {n + 3} ' + lines[show][len('c p show '):]
    return ''.join(lines)


def solve(binary, path):
    command = [binary, '--mode', '0', '--threads', '1', '--seed', '0',
               '--prob', '0', '--verb', '1', str(path)]
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, check=True)
    route = re.search(r'^c o \[guarded\] (words|schedule) ', result.stdout, re.M)
    count = re.search(r'^c s exact arb int (\d+)$', result.stdout, re.M)
    if not route or not count:
        raise AssertionError((path, result.stdout))
    return route[1], int(count[1])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary')
    parser.add_argument('inputs', type=Path, nargs='+')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp) / 'base.cnf'
        padded = Path(tmp) / 'padded.cnf'
        for path in args.inputs:
            if path.suffix == '.xz':
                base.write_bytes(lzma.decompress(path.read_bytes()))
            else:
                base.write_bytes(path.read_bytes())
            padded.write_text(append_unused(base.read_text()))
            route, count = solve(args.binary, base)
            new_route, new_count = solve(args.binary, padded)
            if (new_route, new_count) != (route, 4 * count):
                raise AssertionError((path, route, count, new_route, new_count))
            print(path, route, count, new_count, flush=True)
