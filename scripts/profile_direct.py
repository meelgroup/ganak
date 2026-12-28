#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Profile root attempts and fallback on given CNFs, or generate priced Latin grids.

Examples (Linux):
    python3 scripts/profile_direct.py --generate /tmp/grids
    python3 scripts/profile_direct.py --binary build/ganak --pricedwork 1 --timeout 3 /tmp/grids/*.cnf
    python3 scripts/profile_direct.py --binary build/ganak --reference develop/ganak --repeat 5 *.cnf.xz

Reported times are process CPU seconds. outside_root_s includes parsing and
teardown as well as any normal fallback. Blank phase fields mean unavailable.
The timeout controls the measurement only. A timeout is never a solution.
"""
import argparse
import csv
from itertools import combinations
import lzma
from pathlib import Path
import re
import resource
import shutil
import subprocess
import sys
import tempfile


def latin(path, k, clues):
    def v(i, j, d):
        return 1 + (i * k + j) * k + d

    rows = []
    for i in range(k):
        for j in range(k):
            rows.append([v(i, z, j) for z in range(k)])
            rows.append([v(z, i, j) for z in range(k)])
            for a, b in combinations(range(k), 2):
                rows.append([-v(i, j, b), -v(i, j, a)])
            if i * k + j < clues:
                rows.append([v(i, j, (i + j) % k)])
    with path.open('x') as out:
        print('p cnf', k**3, len(rows), file=out)
        print('c t wmc', file=out)
        print('c p weight', k**3 - 1, '1/3 0', file=out)
        print('c p weight', 1 - k**3, '2/3 0', file=out)
        for row in rows:
            print(*row, 0, file=out)


def mode(path):
    with path.open(errors='replace') as source:
        for line in source:
            if re.match(r'^c (?:t p?wmc|p weight )', line):
                return 1
    return 0


def limits():
    cap = 3758096384
    resource.setrlimit(resource.RLIMIT_AS, (cap, cap))


def cpu():
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_stime + usage.ru_utime


def decline(output):
    """Select one reason per attempt, preferring specific diagnostics."""
    for marker, reason in [
        ('estimated join too large', 'placement estimate'),
        ('domain limit', 'placement domain cap'),
        ('[priced] declined priced work limit', 'priced work limit'),
        ('[priced] declined', 'unsupported prices or shape'),
        ('too many hidden roots', 'too many hidden roots'),
        ('[cliques] declined', 'clique recognition'),
        ('unsupported forward join', 'unsupported forward join'),
        ('[finite-domain] declined', 'finite domain'),
        ('[labels] declined', 'no label decomposition'),
        ('[sweep] grouped root declined', 'grouped sweep'),
    ]:
        if marker in output:
            return reason
    return 'no matching diagnostic'


def measure(binary, path, task, args):
    cmd = [binary, '--mode', str(task), '--threads', '1', '--seed', '0',
           '--prob', '0', '--verb', '2']
    if args.pricedwork is not None:
        cmd += ['--pricedwork', str(args.pricedwork)]
    before = cpu()
    try:
        proc = subprocess.run(cmd + [path], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              timeout=args.timeout, preexec_fn=limits)
        raw, status = proc.stdout, str(proc.returncode)
    except subprocess.TimeoutExpired as exc:
        raw, status = exc.stdout or b'', 'timeout'
    elapsed = cpu() - before
    output = raw.decode(errors='replace')
    phases = dict(re.findall(r'\[root-cpu\] (\S+) ([.\d]+)', output))
    total = phases.get('total')
    outside = round(elapsed - float(total), 6) if total else ''

    def find(pattern):
        match = re.search(pattern, output, re.M)
        return match.group(1) if match else ''

    count = find(r'^c s exact arb (?:int|frac) (.+)$') if status == '0' else ''
    routes = re.findall(r'\[(priced|cliques|color witness|activated)\] (counted|declined)', output)
    return [binary, status, round(elapsed, 6), total, outside,
            *(phases.get(name) for name in PHASES),
            find(r'decode work (\d+)'), find(r'probe work (\d+)'), find(r'estimated work ([.\d]+)'),
            find(r'placement work (\d+)'), ' / '.join(' '.join(t) for t in routes),
            '' if count else decline(output), count]


PHASES = ['priced', 'weighted-decode', 'weighted-join', 'cliques', 'color-witness', 'activated']


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--generate', type=Path, help='write new Latin grid files')
    parser.add_argument('--binary')
    parser.add_argument('--reference')
    parser.add_argument('--mode', type=int, help='override detection, e.g. 2 for complex')
    parser.add_argument('--pricedwork', type=int)
    parser.add_argument('--repeat', type=int, default=1)
    parser.add_argument('--timeout', type=float, default=3600)
    parser.add_argument('inputs', nargs='*', type=Path)
    args = parser.parse_args()
    if args.generate:
        args.generate.mkdir(parents=True, exist_ok=True)
        for k, clues in [(5, 2), (6, 0), (8, 0), (8, 16), (9, 27)]:
            latin(args.generate / f'latin{k}_{clues}.cnf', k, clues)
        if not args.inputs:
            return
    if not args.inputs or not args.binary:
        parser.error('specify --binary and one or more files, or --generate')
    executables = [args.binary] + ([args.reference] if args.reference else [])
    writer = csv.writer(sys.stdout)
    writer.writerow(['file', 'trial', 'binary', 'exit', 'cpu_s', 'root_s', 'outside_root_s',
                     *(name + '_s' for name in PHASES), 'decode_work', 'probe_work', 'estimate_work',
                     'placement_work', 'route', 'decline', 'count'])
    for source in args.inputs:
        with tempfile.TemporaryDirectory() as directory:
            path = source
            if source.suffix == '.xz':
                path = Path(directory) / 'input.cnf'
                with lzma.open(source) as inp, path.open('wb') as out:
                    shutil.copyfileobj(inp, out)
            task = args.mode if args.mode is not None else mode(path)
            counts = set()
            for trial in range(args.repeat):
                for binary in executables[::(-1 if trial % 2 else 1)]:
                    result = measure(binary, path, task, args)
                    writer.writerow([source, trial, *result])
                    sys.stdout.flush()
                    if result[-1]:
                        counts.add(result[-1])
                        if len(counts) != 1:
                            raise ValueError(f'count disagreement on {source}')


if __name__ == '__main__':
    main()
