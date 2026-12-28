#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Large projection controls. Pass --reference to compare an older build."""
import argparse
from collections import Counter
from pathlib import Path
import re
import subprocess
import tempfile
import time


def gate_count():
    # In each of eight passes the same 60 input bits are read, in the
    # same order. Track both outputs of the one-bit map for a pass.
    # Guess the start of the final pass, and check it against the map
    # composed seven times. Store only outstanding OR requirements.
    pairs = {tuple(sorted((i - 480, 60 - i % 19))) for i in range(511, 530)}
    total = 0
    for start in range(2):
        paths = Counter({(0, 1, None, 0): 1})
        for i in range(1, 61):
            following = Counter()
            x = 1 + 7 * (i - 1) % 60
            future = sum(1 << v for u, v in pairs if u == i)
            for (lo, hi, last, pending), count in paths.items():
                for bit in (0, 1):
                    a, b = (lo & bit, hi & bit) if i % 2 else (lo ^ bit, hi ^ bit)
                    required = pending & (1 << i)
                    keep = pending ^ required
                    if not (a, b)[start]:
                        if required:
                            continue
                        keep |= future
                    following[a, b, bit if x == 60 else last, keep] += count
            paths = following
        for (lo, hi, v, pending), count in paths.items():
            assert not pending
            for _ in range(7):
                v = (lo, hi)[v]
            if v == start:
                total += count
    return total


def instances():
    def mismatch(i, c):
        return [(2 * i + b + 1) * (-1 if c >> b & 1 else 1) for b in range(2)]

    # Show the low bit on 15 consecutive vertices. For distance two,
    # exclude three identical bits in a row (2*F_16). For distance
    # three every consecutive quartet uses the four distinct colors.
    for name, distance, expected in [('ring', 1, 32768), ('square', 2, 1974), ('cubic', 3, 6)]:
        rows = [mismatch(u, c) + mismatch((u + j) % 60, c)
                for u in range(60) for j in range(1, distance + 1) for c in range(4)]
        yield name, 120, range(1, 31, 2), rows, expected
    for name in ('gates', 'stall'):
        rows = []
        for i in range(61, 541):
            a, b = i - 1, 1 + (i - 61) * 7 % 60
            if name == 'stall':
                b = i + 1 if i < 540 else 61
            if i % 2:
                rows.extend([[-i, a], [-i, b], [i, -a, -b]])
            else:
                rows.extend([[i, a, -b], [i, -a, b], [-i, a, b], [-i, -a, -b]])
        rows.extend([[i, 540 - i % 19] for i in range(511, 530)])
        yield name, 540, range(1, 61), rows, gate_count() if name == 'gates' else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ganak', default='build/ganak')
    parser.add_argument('--reference')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        for name, n, show, rows, expected in instances():
            path = Path(temp) / (name + '.cnf')
            with path.open('w') as stream:
                print('p cnf', n, len(rows), file=stream)
                print('c t pmc', file=stream)
                print('c p show', *show, 0, file=stream)
                for clause in rows:
                    print(*clause, 0, file=stream)
            for binary in filter(None, [args.reference, args.ganak]):
                start = time.monotonic()
                cmd = [binary, '--mode', '0', '--threads', '1', '--seed', '0', '--prob', '0',
                       '--verb', '2', '--arjun', '0', str(path)]
                out = subprocess.check_output(cmd, text=True)
                result = re.search(r'^c s exact arb int (\d+)$', out, re.M)
                if not result or int(result[1]) != expected:
                    raise AssertionError((name, binary, expected, out[-1200:]))
                if binary == args.ganak:
                    required = {'gates': '[symbolic-projection] counted',
                                'stall': 'no first-round certificate',
                                'ring': '[projected CSP] declined work limit'}
                    if required.get(name, '') not in out:
                        raise AssertionError((name, 'missing route', out[-1200:]))
                print(binary, name, expected, round(time.monotonic() - start, 4), flush=True)


if __name__ == '__main__':
    main()
