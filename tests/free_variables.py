# SPDX-License-Identifier: MIT
"""Large sparse-ID cases with independent free and hidden factors."""
from fractions import Fraction as Q
import hashlib, itertools, re, subprocess, sys
from pathlib import Path
binary=Path(sys.argv[1]).resolve()
n=4307
active=[47,391,1234,4306]
clauses=[[47,391],[-47,1234],[-391,-1234,4306]]
def mul(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[1]*b[0]+a[0]*b[1])
def add(a,b):
    return a[0]+b[0],a[1]+b[1]
def check(task,show,weights,enabled=True):
    mode={'mc':0,'pmc':0,'wmc':1,'pwmc':1,'amc-complex':2}[task]
    rows=[f'c t {task}',f'p cnf {n} {len(clauses)}']
    if show is None:
        show=set(range(1,n+1))
    else:
        rows.append('c p show '+' '.join(str(v) for v in sorted(show))+' 0')
    for x,(a,b) in weights.items():
        w=str(a) if mode!=2 else str(a)+('+' if b>=0 else '')+str(b)+'i'
        rows.append(f'c p weight {x} {w} 0')
    rows.extend(' '.join(map(str,c+[0])) for c in clauses)
    choices=set()
    for assignment in itertools.product((1,-1),repeat=len(active)):
        chosen={v*s for v,s in zip(active,assignment)}
        if all(chosen.intersection(c) for c in clauses):
            choices.add(tuple(sorted(x for x in chosen if abs(x) in show)))
    expected=(0,0)
    for choice in choices:
        product=(1,0)
        for x in choice:product=mul(product,weights.get(x,(1,0)))
        expected=add(expected,product)
    for v in show.difference(active):
        expected=mul(expected,add(weights.get(v,(1,0)),weights.get(-v,(1,0))))
    result=subprocess.run([binary,'--mode',str(mode),'--maxcache','64','--verb','1',
                           '--structfactor',str(int(enabled))],input='\n'.join(rows)+'\n',
                          text=True,capture_output=True,timeout=12)
    out=result.stdout
    answer=re.search(r'^c s exact arb (?:int|frac) (.*)$',out,re.M)
    assert result.returncode==0 and answer,(result.stderr,out[-600:])
    z=answer[1]
    actual=tuple(map(Q,z.removesuffix('i').split(' + '))) if mode==2 else (Q(z),0)
    assert actual==expected,(task,actual,expected)
    assert ('[compact] removed' in out)==enabled
w={1:(Q(1,3),0),-1:(Q(-1,5),0),47:(2,0),-47:(-1,0),4307:(-3,0),-4307:(2,0)}
for task in ('mc','wmc','amc-complex'):
    prices={} if task=='mc' else w.copy()
    if task=='amc-complex':prices[4307]=(1,Q(-3,4))
    check(task,None,prices)
for show in ({1,47,4307,6,9,4306},{1,4307},{391,1234}):
    check('pmc',show,{})
    check('pwmc',show,{k:v for k,v in w.items() if abs(k) in show})
check('pwmc',{1,47,4307},w,False)
check('pwmc',{1,47,4307},{**w,1:(Q(1,5),0)})
print(hashlib.sha256(binary.read_bytes()).hexdigest(),'11 sparse-ID count checks passed')
