"""Independent truth-table checks for exact projected and signed arithmetic."""
import argparse
import collections
from fractions import Fraction as Q
import hashlib
import itertools
from pathlib import Path
import random
import re
import subprocess

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('binary',type=Path)
parser.add_argument('--trials',type=int,default=80)
parser.add_argument('--seed',type=int,default=3219756)
args=parser.parse_args()
rng=random.Random(args.seed)
hits=collections.Counter()
exe=args.binary.resolve()

def multiply(a,b):
    return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]

def check(task,n,cs,seen,weights,extra=()):
    mode=2 if task=='amc-complex' else 1 if task.endswith('wmc') else 0
    lines=[f'c t {task}',f'p cnf {n} {len(cs)}']
    if task.startswith('p'):
        lines.append('c p show '+' '.join(str(x) for x in seen)+' 0')
    for literal,(a,b) in weights.items():
        w=str(a) if mode!=2 else str(a)+('+' if b>=0 else '')+str(b)+'i'
        lines.append(f'c p weight {literal} {w} 0')
    lines+=[' '.join(map(str,c+[0])) for c in cs]
    formula='\n'.join(lines)+'\n'
    choices=set()
    for assignment in itertools.product((0,1),repeat=n):
        if all(any((x>0)==assignment[abs(x)-1] for x in c) for c in cs):
            choices.add(tuple(v if assignment[v-1] else -v for v in seen))
    expected=(0,0)
    for choice in choices:
        product=(1,0)
        for x in choice:
            product=multiply(product,weights.get(x,(1,0)))
        expected=expected[0]+product[0],expected[1]+product[1]
    result=subprocess.run([exe,'--seed','0','--prob','0','--maxcache','64','--verb','1',
                           '--petri','0','--mode',str(mode),*extra],
                          input=formula,text=True,capture_output=True,timeout=10)
    answer=re.search(r'^c s exact arb (?:int|frac) (.*)$',result.stdout,re.M)
    if result.returncode or not answer:
        raise AssertionError((formula,result.stderr,result.stdout[-800:]))
    z=answer[1]
    actual=tuple(map(Q,z.removesuffix('i').split(' + '))) if mode==2 else (Q(z),0)
    if actual!=expected:
        raise AssertionError((formula,actual,expected,result.stdout[-800:]))
    route='[elimination] counted ' in result.stdout
    if extra: assert not route
    hits[task,route]+=1

# Free witnesses, signed visible aliases, cancellation, multiple extensions,
# long disjunctions crossing the projection and a forced contradiction.
check('pmc',9,[[1,2,3,4,5,6,7,8,9],[-1,-2],[1,2]],[1,2,5],{})
check('pwmc',7,[[1,2],[-1,-2],[2,-3],[-2,3],[4,5,6]],[1,3,7],
      {1:(Q(1,3),0),-1:(Q(-5,7),0),3:(Q(1,4),0),-3:(Q(1,2),0)})
check('wmc',4,[[1,2]],[1,2,3,4],{3:(1,0),-3:(-1,0)})
check('pmc',3,[[1],[-1,2],[-2]],[3],{})
check('pmc',3,[[1,2],[-2,3]],[1],{},['--structms','0'])
for i in range(args.trials):
    n=rng.randrange(3,10)
    vs=list(range(1,n+1))
    cs=[[rng.choice([-1,1])*x for x in rng.sample(vs,rng.randint(1,n))]
        for _ in range(rng.randint(1,18))]
    if i%4==0: cs.extend([[1,-2],[2,-1]])
    if i%7==0: cs.append(cs[0][:])
    for task in ('pmc','wmc','pwmc','amc-complex'):
        visible=rng.sample(vs,rng.randrange(1,n)) if task.startswith('p') else vs
        def frac():return Q(rng.randrange(-4,5),rng.randrange(1,6))
        prices={}
        if task!='pmc':
            for v in rng.sample(visible,rng.randint(1,len(visible))):
                for x in (v,-v): prices[x]=(frac(),frac() if task=='amc-complex' else 0)
        check(task,n,cs,visible,prices)
for task in ('pmc','wmc','pwmc','amc-complex'):
    assert hits[task,True]>0
print(hashlib.sha256(exe.read_bytes()).hexdigest(),args.seed,sum(hits.values()),dict(hits))
