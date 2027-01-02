#!/usr/bin/env python3
"""Independent reference check for projected MCC CNFs (one clause per line).

Resolve hidden variables by Davis-Putnam elimination only when all resolvents
are tautologies. Run stock Ganak on the result with circuit methods disabled.
Usage: python3 verify_projected_forcing.py PATH_TO_GANAK FILE.cnf.xz [...]
"""
import collections
import lzma
import subprocess
import sys
import tempfile


def reduce_file(path, out):
    clauses, show = [], set()
    with lzma.open(path, 'rt') as source:
        for line in source:
            words = line.split()
            if not words:
                continue
            if words[0] == 'p':
                n = int(words[2])
            elif words[:3] == ['c', 'p', 'show']:
                show.update(map(int, words[3:-1]))
            elif words[0] != 'c':
                assert words[-1] == '0'
                clauses.append(set(map(int, words[:-1])))
    assert show
    occ = collections.defaultdict(set)
    for i, row in enumerate(clauses):
        for lit in row:
            occ[lit].add(i)
    live = set(range(len(clauses)))
    queue = collections.deque(range(n, 0, -1))
    pending = set(queue)
    while queue:
        v = queue.popleft()
        pending.remove(v)
        if v in show or not (occ[v] or occ[-v]):
            continue
        if not all(any(-x in clauses[j] for x in clauses[i] if x != v)
                   for i in occ[v] for j in occ[-v]):
            continue
        for i in occ[v] | occ[-v]:
            live.remove(i)
            for x in clauses[i]:
                occ[x].remove(i)
                if abs(x) != v and abs(x) not in pending:
                    queue.append(abs(x))
                    pending.add(abs(x))
    print('p cnf', n, len(live), file=out)
    print('c p show', *sorted(show), 0, file=out)
    for i in sorted(live):
        print(*sorted(clauses[i]), 0, file=out)
    print(path, 'residual clauses', len(live), flush=True)


if __name__ == '__main__':
    for filename in sys.argv[2:]:
        with tempfile.NamedTemporaryFile('w', suffix='.cnf') as f:
            reduce_file(filename, f)
            f.flush()
            subprocess.run([sys.argv[1], '--mode', '0', '--threads', '1', '--prob', '0',
                            '--seed', '0', '--verb', '1', '--td', '0', '--circuitwork', '0', f.name],
                           check=True)
