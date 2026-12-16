#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Check all-wire network prices via BFS plus literal-level CNF propagation."""
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
import random
import re
import subprocess
import sys
from reach import network


def extensions(n, clauses, vertices, edges, positive, disconnected, ports):
    reaches, ranks = ports
    for bits in product([False, True], repeat=vertices+len(edges)):
        if disconnected and any(bits[:2]):
            continue
        dist = [0 if b else None for b in bits[:vertices]]
        queue = [i for i in range(vertices) if bits[i]]
        for x in queue:
            for k, (a, b) in enumerate(edges, vertices):
                if not bits[k] or x not in (a, b):
                    continue
                other = b if x==a else a
                if dist[other] is None:
                    dist[other] = dist[x]+1
                    queue.append(other)
        if (dist[-1] is not None)!=positive:
            continue
        chosen = {v if b else -v for v, b in enumerate(bits, 1)}
        for v, row, d in zip(reaches, ranks, dist):
            chosen.add(v if d is not None else -v)
            for k, x in enumerate(reversed(row)):
                chosen.add(x if ((d or 0) >> k)&1 else -x)
        unresolved = clauses
        while unresolved:
            deferred = []
            before = len(chosen)
            for c in unresolved:
                if any(x in chosen for x in c):
                    continue
                unknown = [x for x in c if -x not in chosen]
                assert unknown
                if len(unknown)==1:
                    chosen.add(unknown[0])
                else:
                    deferred.append(unknown)
            assert len(chosen)>before or not deferred
            unresolved = deferred
        assert len(chosen)==n and len({abs(x) for x in chosen})==n
        yield chosen


def trial(exe, seed):
    rng = random.Random(seed)
    vertices = 3+seed%3
    edges = [(i,i+1) for i in range(vertices-1)]
    if seed%3==1:
        edges.append((vertices-1, 0))
    positive = bool(seed&1)
    disconnected = vertices>=4 and seed%5==1
    if disconnected:
        edges = [(0,1)] + [(i,i+1) for i in range(2,vertices-1)]
    if seed%4==3:
        edges.append(edges[-1])
    ports = []
    n, rows = network(vertices, edges, positive, disconnected, ports)
    variables = rng.sample(range(1, n+1), n)
    perm = [0]+[v*rng.choice((-1,1)) for v in variables]

    def rename(x):
        return perm[x] if x>0 else -perm[-x]

    weights = {}
    choices = ['0.5', '0.75', '1', '1.25', '1.5']
    if seed%3==2:
        choices.append('-0.5')
    for v in range(1, n+1):
        for x in (v, -v):
            weights[x] = rng.choice(choices)
    if seed%4==0:
        weights[2] = '0'
    intweights = {x:int(Fraction(w)*4) for x,w in weights.items()}
    numer = sum(prod(intweights[x] for x in chosen)
                for chosen in extensions(n,rows,vertices,edges,positive,disconnected,ports))
    expected = Fraction(numer,4**n)
    lines = [f'p cnf {n} {len(rows)}']
    for x, w in weights.items():
        lines.append(f'c p weight {rename(x)} {w} 0')
    for row in rng.sample(rows, len(rows)):
        lines.append(' '.join(str(rename(x)) for x in rng.sample(row, len(row)))+' 0')
    inp = ('\n'.join(lines)+'\n').encode()
    if exe=='write':
        Path('rank-tests').mkdir(exist_ok=True)
        Path(f'rank-tests/{seed}.cnf').write_bytes(inp)
        print(f'rank-tests/{seed}.cnf',expected)
        return
    cmd = [exe,'--seed','0','--verb','1','--prob','0','--mode','1']
    res = subprocess.run(cmd,input=inp,capture_output=True,timeout=12,check=True)
    out = res.stdout.decode()
    values = re.findall(r'^c s exact arb (?:int|frac) (\S+)',out,re.M)
    assert '[structural] counted reachability' in out,(seed,out[-500:])
    assert len(values)==1 and Fraction(values[0])==expected,(seed,expected,values)


if __name__=='__main__':
    exe = str(Path(sys.argv[1]).resolve()) if sys.argv[1]!='write' else 'write'
    trials = int(sys.argv[2]) if len(sys.argv)>2 else 16
    for seed in range(trials):
        trial(exe,seed)
    if exe!='write':
        print(f'{trials} signed all-wire network pricing checks passed')
