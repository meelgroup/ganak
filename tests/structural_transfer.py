#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Anonymous signed DIMACS tests. Requires Python 3.10+ and a Ganak executable.
Every instance has an independent count. Run without -O so assertions are active.
"""
import hashlib
import itertools
import json
import random
import re
import subprocess
import sys
import time
from pathlib import Path

exe = Path(sys.argv[1]).resolve()
sha = lambda b: hashlib.sha256(b).hexdigest()
identity = sha(exe.read_bytes())

def trial(family, seed, n, cs, expected, route, flags=()):
    rng = random.Random(seed)
    perm = [0]+[v*rng.choice((-1,1)) for v in rng.sample(range(1,n+1),n)]
    rename = lambda v: perm[abs(v)] if v>0 else -perm[-v]
    rng.shuffle(cs)
    data = (f'p cnf {n} {len(cs)}\n'+''.join(
        ' '.join(str(rename(v)) for v in rng.sample(c,len(c)))+' 0\n' for c in cs)).encode()
    args = [str(exe)]+('--prob 0 --threads 1 --verb 1 --mode 0 --maxcache 128 '
                       '--seed 0 --structural 1 --structms 4500').split()+list(flags)
    started = time.monotonic()
    p = subprocess.run(args, input=data, capture_output=True, timeout=8)
    elapsed = time.monotonic()-started
    out = p.stdout.decode(errors='replace')
    vals = re.findall(r'^c s exact arb int (\d+)$',out,re.M)
    trace = [s for s in out.splitlines() if '[structural]' in s or '[residual]' in s]
    ok = p.returncode==0 and vals==[str(expected)]
    print(json.dumps(dict(family=family,seed=seed,sha256=sha(data),binary_sha256=identity,
          n=n,m=len(cs),wall_s=round(elapsed,6),expected=str(expected),answers=vals,
          match=ok,trace=trace)),flush=True)
    # Counts must match. Routes are informational: another exact counter may take the input.
    assert ok, (family,seed,vals,expected,trace)

def heterogeneous(seed):
    # Independently enumerate assignments to the enabling variables. Missing
    # row incidences give different local histograms. Each row sees a new selector, and
    # some selectors share the same private input across different rows.
    rng = random.Random(seed)
    k,r = 13,12
    n = k
    rows = []
    cs = []
    for _ in range(r):
        members = rng.sample(range(1,k+1),rng.randint(6,10))
        rows.append(sum(1<<(x-1) for x in members))
        row = []
        for x in members:
            n += 1
            row.append(n)
            cs.append([-n,x])
        cs.append(row)
    mass = 0
    for enabled in range(1<<k):
        ways = 1
        for row in rows:
            ways *= (1<<(row&enabled).bit_count())-1
        mass += ways
    trial('nonuniform coverage',seed,n,cs,mass,'guarded clause-separator')

def finite(seed):
    # Each domain has five values. The allowable successor pairs differ
    # per edge. Direct enumeration counts all value tuples, including wrap.
    rng = random.Random(seed)
    gs = [[5*i+j+1 for j in range(5)] for i in range(6)]
    cs, allowed = [], []
    for i,g in enumerate(gs):
        cs.append(g)
        cs.extend([-a,-b] for a,b in itertools.combinations(g,2))
        edge = [set(rng.sample(range(5),rng.randint(2,4))) for _ in g]
        allowed.append(edge)
        for j,x in enumerate(g):
            cs.append([-x]+[gs[(i+1)%6][t] for t in sorted(edge[j])])
    expected = sum(all(q[(i+1)%6] in allowed[i][q[i]] for i in range(6))
                   for q in itertools.product(range(5),repeat=6))
    trial('signed supports',seed,30,cs,expected,'finite indicator-support')

def hidden(seed):
    # Independent triangular equations with an extra irrelevant variable in
    # each truth table. A shared switch either enforces all the equations
    # or fixes five variables. No assignment to the switch is projected out.
    rng = random.Random(seed)
    k,n = 19,62
    g = n+1
    cs = []
    for x in range(k+1,n+1):
        a,b,c,p = rng.sample(range(1,x),4)
        rhs = rng.randint(0,1)
        for pattern in range(16):
            if pattern.bit_count()%2==rhs:
                continue
            row = [(-v if (pattern>>j)&1 else v) for j,v in enumerate((a,b,c,x))]
            cs.extend([[g,p]+row,[g,-p]+row])
    cs.extend([[-g,v] for v in range(1,6)])
    trial('switched parity',seed,g,cs,(1<<k)+(1<<(n-5)),'counted split')

for i in range(12):
    heterogeneous(601938+i)
    finite(117581+i)
    hidden(319477+i)
