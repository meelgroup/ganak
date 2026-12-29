#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Independent count 2 verifier: certify197.py --count FORMULA PROOF.

The original count 1 checker is still Lean's certify --count. This extension
trusts only DIMACS, the explicit checked rules and Python/GMP arithmetic.
The producer's displayed count is not an input to verification.
"""
import argparse
from fractions import Fraction
from math import lcm
from pathlib import Path
import gzip
import lzma
import subprocess
import sys
import time

# Exact benchmark rational counts can exceed Python 3.11's decimal print cap.
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def dimacs(path):
    path = Path(path)
    opener = lzma.open if path.suffix == '.xz' else gzip.open if path.suffix == '.gz' else open
    n = m = None
    rows, pending, weights = [], [], {}
    shown, kind = None, None
    work = 0
    with opener(path, 'rt', encoding='ascii') as f:
        for line in f:
            x = line.split()
            if not x:
                continue
            work += len(x)
            if x[0] == 'c':
                if x[:3] == ['c', 'p', 'weight']:
                    require(len(x) == 6 and x[-1] == '0', 'invalid weight syntax')
                    lit = int(x[3]); w = Fraction(x[4])
                    require(lit != 0 and lit not in weights and w >= 0, 'duplicate, negative or zero-literal weight')
                    weights[lit] = w
                elif x[:3] == ['c', 'p', 'show']:
                    require(len(x) >= 4 and x[-1] == '0', 'invalid projection syntax')
                    if shown is None:
                        shown = set()
                    for v in map(int, x[3:-1]):
                        require(v > 0 and v not in shown, 'invalid or duplicate projection variable')
                        shown.add(v)
                elif x[:2] == ['c', 't']:
                    require(len(x) == 3 and x[2] in ('mc', 'pmc', 'wmc', 'pwmc') and kind is None,
                            'unsupported/duplicate DIMACS type')
                    kind = x[2]
                elif x[:2] in (['c', 'p'], ['c', 'ind']):
                    raise ValueError('unsupported semantic DIMACS directive')
                continue
            if x[0] == 'p':
                require(n is None and len(x) == 4 and x[1] == 'cnf', 'invalid CNF header')
                n, m = map(int, x[2:]); require(0 <= n <= 10_000_000 and 0 <= m <= 10_000_000, 'invalid CNF size')
                continue
            require(n is not None, 'clause before CNF header')
            for lit in map(int, x):
                require(-n <= lit <= n, 'literal out of range')
                if lit:
                    pending.append(lit)
                else:
                    rows.append(pending); pending = []
                    require(len(rows) <= m, 'too many clauses')
    require(n is not None and not pending and len(rows) == m, 'CNF clause count mismatch')
    if shown is None:
        require(kind not in ('pmc', 'pwmc'), 'missing projection list')
        shown = set(range(1, n + 1))
    require(all(v <= n for v in shown), 'projection variable out of range')
    require(kind not in ('mc', 'wmc') or len(shown) == n, 'projection conflicts with count type')
    require(not weights or kind not in ('mc', 'pmc'), 'weights conflict with unweighted count type')
    for lit, w in weights.items():
        require(abs(lit) <= n and -lit in weights, 'weight out of range or missing opposite literal')
        require(abs(lit) in shown or w == 1, 'non-unit hidden weight unsupported')
    return n, rows, shown, weights, work


def tw(n, rows, shown, weights, limit, backend):
    require(1 <= n <= 96 and 1 <= len(rows) <= 320 and len(shown) == n and
            all(len(row) == 3 and len(set(map(abs, row))) == 3 for row in rows), 'TW requires visible ternary CNF')
    den = 1
    inp = [f'{n} {len(rows)} {limit}']
    for v in range(1, n+1):
        neg, pos = (Fraction(weights.get(x, 1)) for x in (-v, v))
        require(neg > 0 and pos > 0, 'TW requires positive weights')
        d = lcm(neg.denominator, pos.denominator)
        den *= d
        inp.append(f'{int(neg*d)} {int(pos*d)}')
    inp += [' '.join(map(str, row)) for row in rows]
    p = subprocess.run([str(backend)], input='\n'.join(inp)+'\n', text=True, capture_output=True)
    require(p.returncode == 0, 'TW backend declined: '+p.stderr.strip())
    sat, num, cost = map(int, p.stdout.split())
    require(sat in (0, 1) and num >= 0 and (num != 0) == bool(sat) and 0 <= cost <= limit, 'bad TW result')
    return Fraction(num, den), cost


def verify(formula, proof, limit, backend, ternary, transfer=None, choices_kernel=None):
    """Returns checked Fraction and work; any malformed/unsupported step raises."""
    n, rows, shown, weights, parsing_cost = dimacs(formula)
    tokens = Path(proof).read_text(encoding='ascii').split()
    require(tokens[:2] == ['count', '2'] and len(tokens) >= 3, 'expected count 2 certificate')
    kind = tokens[2]
    data = tokens[3:]
    base_cost = parsing_cost + len(tokens)
    require(base_cost < limit, 'input/proof work limit')
    remaining = limit - base_cost
    if kind in ('KW', 'DW'):
        import certify197_domains as domains
        xs = iter(map(int, data))
        size = next(xs)
        require(1 <= size <= n, 'invalid domain count')
        if kind == 'KW':
            blocks = []
            for _ in range(size):
                k = next(xs)
                require(1 <= k <= 3, 'invalid KW width')
                blocks.append([next(xs) for _ in range(k)])
        else:
            blocks = [next(xs) for _ in range(size)]
        require(next(xs, None) is None, 'trailing domain proof data')
        _, value, cost = domains.verify(kind, blocks, n, rows, shown, weights, remaining, backend)
    elif kind == 'TW':
        require(not data, 'trailing TW proof data')
        value, cost = tw(n, rows, shown, weights, remaining, ternary)
    elif kind == 'SW':
        import certify197_choices
        value, cost = certify197_choices.verify(data, n, rows, shown, weights, remaining, transfer)
    elif kind == 'CW':
        import certify197_choices
        value, cost = certify197_choices.verify_choices(data, n, rows, shown, weights, remaining, choices_kernel)
    elif kind in ('P', 'Q', 'X'):
        import certify197_projection
        value, cost = certify197_projection.verify(kind, data, n, rows, shown, weights, remaining)
    else:
        raise ValueError('unknown count 2 step: '+kind)
    require(0 <= cost <= remaining, 'work limit exceeded')
    return Fraction(value), base_cost + cost


def main():
    here = Path(__file__).resolve().parents[1]
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--count', nargs=2, required=True, metavar=('CNF', 'PROOF'))
    p.add_argument('--backend', type=Path, default=here/'build'/'certify197_domains')
    p.add_argument('--ternary-backend', type=Path, default=here/'build'/'certify197_ternary')
    p.add_argument('--transfer-backend', type=Path, default=here/'build'/'certify197_transfer')
    p.add_argument('--choices-kernel',type=Path,default=here/'build'/'certify197_choices_kernel')
    p.add_argument('--work-limit', type=int, default=1 << 34)
    p.add_argument('--expect', type=Fraction, help='optional independently printed solver count')
    args = p.parse_args()
    started = time.monotonic()
    try:
        value, work = verify(*args.count, args.work_limit, args.backend.resolve(), args.ternary_backend.resolve(), args.transfer_backend.resolve(), args.choices_kernel.resolve())
    except (ValueError, StopIteration, KeyError, TypeError, IndexError, OSError, ArithmeticError, MemoryError, RecursionError, ImportError) as e:
        print(f's REJECTED COUNT\nc reason {type(e).__name__}: {e}', file=sys.stderr)
        return 1
    print('c checker work', work)
    print('c checker seconds', f'{time.monotonic()-started:.6f}')
    print('c s exact arb frac', value)
    if args.expect is not None and args.expect != value:
        print('s DISAGREEMENT')
        return 2
    print('s CERTIFIED COUNT')
    return 0


if __name__ == '__main__':
    sys.exit(main())
