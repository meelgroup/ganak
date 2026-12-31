#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Replay one producer route without a whole solver build, recording exact results.

These timings cover conversion and the specified direct method only. They are
not CLI benchmarks and do not test root selection. The verifier is separate.

From the repo root, for --route color:
  c++ -O3 -std=c++20 -mpopcnt scripts/replay197.cpp src/direct_count/finite_domain/color_projection.cpp -lgmpxx -lgmp -o replay197
For all routes after building the ganak-direct target:
  c++ -O3 -std=c++20 -DREPLAY_DIRECT scripts/replay197.cpp build/lib/libganak-direct.a -lgmpxx -lgmp -o replay197

  python3 scripts/replay197.py --route color --out runs file.cnf.xz
  python3 scripts/certify197.py --count file.cnf.xz runs/file.proof
"""
import argparse
import csv
from fractions import Fraction
import lzma
from pathlib import Path
import subprocess
import time


def convert(path):
    # The release files use one clause per line and paired rational weights.
    n = m = shown = kind = None
    clauses, weights = [], {}
    with (lzma.open if path.suffix == '.xz' else open)(path, 'rt') as f:
        for line in f:
            a = line.split()
            if not a:
                continue
            if a[:2] == ['p', 'cnf'] and n is None:
                n, m = map(int, a[2:])
            elif a[:2] == ['c', 't']:
                if kind is not None or len(a) != 3 or a[2] not in ('mc', 'pmc', 'wmc', 'pwmc'):
                    raise ValueError('bad or duplicate task')
                kind = a[2]
            elif a[:3] == ['c', 'p', 'show'] and a[-1] == '0':
                shown = ([] if shown is None else shown) + a[3:-1]
            elif a[:3] == ['c', 'p', 'weight'] and len(a) == 6 and a[-1] == '0':
                x = int(a[3])
                if not x or x in weights:
                    raise ValueError('bad weight literal')
                weights[x] = Fraction(a[4])
            elif a[:2] in (['c', 'p'], ['c', 'ind']):
                raise ValueError('unsupported directive')
            elif a[0] != 'c':
                if a[-1] != '0' or any(int(x) == 0 for x in a[:-1]):
                    raise ValueError('expected one clause per line')
                clauses.append(line.strip())
    if len(clauses) != m or any(-x not in weights for x in weights):
        raise ValueError('bad clause count or incomplete weight pair')
    if (kind in ('pwmc', 'pmc') and shown is None) or (kind in ('mc', 'pmc') and weights):
        raise ValueError('inconsistent task')
    if shown is None:
        shown = list(map(str, range(1, n + 1)))
    if any(int(x) <= 0 for x in shown) or (kind in ("mc", "wmc") and len(shown) != n):
        raise ValueError('bad projection literal')
    return '\n'.join([f'{n} {m}', *clauses, ' '.join(shown + ['0']),
                      *(f'{x} {w}' for x, w in weights.items()), '0', ''])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--runner', type=Path, default=Path('replay197'))
    parser.add_argument('--route', choices=['color', 'flat', 'onehot', 'choices', 'products'], required=True)
    parser.add_argument('--work', type=int, default=100_000_000_000)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('inputs', nargs='+', type=Path)
    args = parser.parse_args()
    if not 0 <= args.work < 1 << 64:
        parser.error('expected an unsigned 64-bit work limit')
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out/'results.csv').open('x') as out:
        report = csv.writer(out)
        report.writerow(['id', 'route', 'wall_s', 'work', 'count', 'proof', 'detail'])
        for path in args.inputs:
            name = path.name.removesuffix('.xz').removesuffix('.cnf')
            start = time.monotonic()
            cmd = ['prlimit', '--as=3758096384', str(args.runner.resolve()), args.route, str(args.work)]
            try:
                p = subprocess.run(cmd, input=convert(path), capture_output=True, text=True, timeout=900)
                elapsed = round(time.monotonic() - start, 3)
                work, _, detail = p.stderr.strip().partition(' ')
                if p.returncode:
                    report.writerow([name, 'declined', elapsed, work, '', '', detail or f'exit {p.returncode}'])
                else:
                    value, cert = p.stdout.split('\n', 1)
                    proof = args.out/(name+'.proof')
                    with proof.open('x') as f:
                        f.write(cert)
                    report.writerow([name, cert.split()[2], elapsed, work, value, proof, detail])
            except subprocess.TimeoutExpired:
                report.writerow([name, 'timeout', round(time.monotonic() - start, 3), '', '', '', ''])
            out.flush()


if __name__ == '__main__':
    main()
