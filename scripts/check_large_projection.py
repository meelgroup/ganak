#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check large unweighted MCC projections in two distinct variable orders."""
import argparse
import lzma
from pathlib import Path
import re
import subprocess
import tempfile


def transform(source, dest):
    # The release format has one clause per line. Relabel the visible
    # variables while leaving the visible set and its declared order intact.
    with lzma.open(source, 'rt') as stream:
        show = [int(x) for line in stream if line.startswith('c p show ')
                for x in line.split()[3:-1]]
    if not show or len(set(show)) != len(show):
        raise ValueError('Expected a nonempty projection without duplicates')
    rename = {str(s*a): str(s*b) for a, b in zip(show, show[len(show)//2:] + show[:len(show)//2]) for s in (1, -1)}
    with lzma.open(source, 'rt') as stream, dest.open('w') as out:
        for line in stream:
            if line.startswith('c p weight'):
                raise ValueError('Only unweighted inputs are supported')
            if line.startswith(('c', 'p')):
                out.write(line)
            else:
                print(*(rename.get(x, x) for x in line.split()), file=out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('solver')
    parser.add_argument('inputs', type=Path, nargs='+')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / 'projection.cnf'
        for source in args.inputs:
            answers = []
            for alternate in (False, True):
                if alternate:
                    transform(source, path)
                else:
                    path.write_bytes(lzma.decompress(source.read_bytes()))
                out = subprocess.check_output([args.solver, '--mode', '0', '--threads', '1',
                    '--prob', '0', '--seed', '0', '--verb', '2', '--td', str(int(not alternate)),
                    str(path)], text=True)
                match = re.search(r'^c s exact arb int (\d+)$', out, re.M)
                if not match:
                    raise RuntimeError(f'Missing exact result for {source}')
                answers.append(match[1])
                print(source.name, alternate, match[1], flush=True)
            if answers[0] != answers[1]:
                raise RuntimeError(f'Projection order discrepancy for {source}')


if __name__ == '__main__':
    main()
