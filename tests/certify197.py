#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Count-2 end-to-end proof parser, verifier and small Boolean oracle."""
import argparse
from fractions import Fraction
from itertools import product
import random
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from certify197 import verify


def brute(n, rows, shown, weights):
    seen=set()
    for bits in product((False,True),repeat=n):
        if all(any(bits[abs(x)-1]==(x>0) for x in c) for c in rows):
            seen.add(tuple(bits[v-1] for v in shown))
    s=Fraction(0)
    for image in seen:
        w=Fraction(1)
        for v,b in zip(shown,image): w*=weights.get(v if b else -v,1)
        s+=w
    return s


def write(path,n,rows,shown,weights):
    with path.open('w') as f:
        f.write(f'p cnf {n} {len(rows)}\n')
        f.write('c p show '+' '.join(map(str,shown))+' 0\n')
        for x,w in weights.items(): f.write(f'c p weight {x} {w} 0\n')
        for row in rows: f.write(' '.join(map(str,row+[0]))+'\n')


def case(rng, index):
    if index%3==0:
        # Two layers, each two signed mutually exclusive choice literals,
        # with a possibly non-injective Boolean transition.
        layers=[([1,2],[1,2],[5],[6]),([3,4],[3,4],[6],[7])]
        rows=[]
        for g,_,a,b in layers:
            rows.append([-g[0],-g[1]])
            for choice in (0,*g):
                flip=rng.randrange(2)
                for bit in (0,1):
                    # No other output value satisfies the formula for a given input/action.
                    result=bool(bit^flip)
                    clause=[(-x if x==choice else x) for x in g]
                    clause += [-a[0] if bit else a[0], b[0] if result else -b[0]]
                    rows.append(clause)
        if rng.randrange(2): rows.append([7 if rng.randrange(2) else -7])
        proof='count 2 SW 2\n'+'\n'.join(' '.join(map(str,[len(t),*t])) for layer in layers for t in layer)
        n=7; shown=list(range(1,8))
    elif index%3==1:
        # Fully defined hidden OR gate plus a test on the result; optional
        # projected free variable. Incorrectly treating witnesses as models
        # would give a different value when the free hidden bit is present.
        n=5; shown=[1,2,5]; rows=[[-1,3],[-2,3],[1,2,-3]]
        rows.append([3 if rng.randrange(2) else -3,5])
        proof='count 2 P 1 2 5 0\n'
    else:
        n=5; shown=[1,2,3,4]
        rows=[[1,2,3],[-1,4,3],[-3,2,4],[-5,1]]
        # Clause 4 is blocked by the pure hidden literal -5.
        proof='count 2 X 4 -5 0 P 1 2 3 4 0\n'
    weights={v:Fraction(rng.randrange(1,5),4) for x in shown for v in (-x,x)}
    return n,rows,shown,weights,proof


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--backend',required=True,type=Path)
    p.add_argument('--ternary-backend',required=True,type=Path)
    p.add_argument('--transfer-backend',type=Path)
    p.add_argument('--choices-kernel',type=Path)
    p.add_argument('--ganak',type=Path)
    p.add_argument('--num',type=int,default=150)
    p.add_argument('--seed',type=int,default=919)
    a=p.parse_args(); rng=random.Random(a.seed)
    with tempfile.TemporaryDirectory() as d:
        cnf=Path(d)/'f.cnf'; pf=Path(d)/'f.proof'
        for i in range(a.num):
            n,rows,shown,weights,proof=case(rng,i)
            write(cnf,n,rows,shown,weights); pf.write_text(proof)
            value,work=verify(cnf,pf,1<<25,a.backend,a.ternary_backend)
            assert value==brute(n,rows,shown,weights),(i,value,brute(n,rows,shown,weights))
            if a.transfer_backend:
                native,_=verify(cnf,pf,1<<25,a.backend,a.ternary_backend,a.transfer_backend.resolve())
                assert value==native,(i,value,native)
            if a.choices_kernel and i%3==0:
                pf.write_text('count 2 CW 2 2 1 2 2 3 4\n')
                checked,_=verify(cnf,pf,1<<25,a.backend,a.ternary_backend,None,a.choices_kernel.resolve())
                assert checked==value,(i,value,checked)
                pf.write_text('count 2 CW 2 2 1 2 2 3 1\n')
                try: verify(cnf,pf,1<<25,a.backend,a.ternary_backend,None,a.choices_kernel.resolve())
                except ValueError: pass
                else: raise AssertionError('accepted overlapping CW group')
            # Wrong pivot on a shown variable, missing P list entry, or
            # wrong layer count. Each is invalid, not merely a different hint.
            if i%3==0: bad=proof.replace('SW 2','SW 3',1)
            elif i%3==1: bad=proof.replace('P 1 2 5','P 1 2 4',1)
            else: bad=proof.replace('X 4 -5','X 4 1',1)
            pf.write_text(bad)
            try: verify(cnf,pf,1<<25,a.backend,a.ternary_backend)
            except (ValueError, StopIteration, KeyError, IndexError): pass
            else: raise AssertionError(('accepted corrupt proof',i,bad))
        # CLI integration: explicit count-2 terminal rather than old Lean prover.
        if a.ganak:
            # A 4-colour edge chain, all visible, integer weights of one;
            # 3-colour domains impossible to mistake for Boolean ternary rows.
            n=12; shown=list(range(1,n+1)); rows=[]
            for i in range(5):
                for c in range(4):
                    no=lambda b: [(-1 if c>>j&1 else 1)*(2*b+j+1) for j in range(2)]
                    rows.append(no(i)+no(i+1))
            weights={x:Fraction(1,2) for v in shown for x in (-v,v)}
            write(cnf,n,rows,shown,weights)
            cmd=[str(a.ganak.resolve()),'--mode','1','--threads','1','--seed','0','--prob','0','--verb','1','--prover','pr197','--certify',str(pf),str(cnf)]
            r=subprocess.run(cmd,capture_output=True,text=True,timeout=60)
            assert r.returncode==0,(r.stdout,r.stderr)
            value,work=verify(cnf,pf,1<<25,a.backend,a.ternary_backend)
            assert value==brute(n,rows,shown,weights)
    print(f'{a.num} independent Boolean comparisons and {a.num} mutation rejections passed')

if __name__=='__main__': main()
