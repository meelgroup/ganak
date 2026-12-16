"""Black-box verification of Ganak's default path and --petri 0 on small CNFs."""
import argparse, tempfile, subprocess, re, json, random, math, hashlib
from fractions import Fraction
from pathlib import Path
from itertools import product
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('binary',type=Path)
parser.add_argument('--trials',type=int,default=128)
args=parser.parse_args()
exe=args.binary.resolve()
sha=hashlib.sha256(exe.read_bytes()).hexdigest()
rng=random.Random(8227312)
base=[[1],[4,5],[-1,-4],[-2,-5],[-3,-6]]
gate=[[1],[-7,4,5],[7,-4],[7,-5],[7]]+base[2:]
summary=[]
def case(name,n,cs,hit=None,w=None,mult=1,show=None,compile=False,quant=False,off=True):
    w=w or {}
    mode=int(bool(w))
    lines=[f'p cnf {n} {len(cs)}']
    if show: lines.append('c p show '+' '.join(map(str,show))+' 0')
    if quant: lines.append('e '+' '.join(str(i+1) for i in range(n))+' 0')
    if mult!=1: lines.append(f'c MUST MULTIPLY BY {mult} 0')
    for x,a in w.items(): lines.append(f'c p weight {x} {a} 0')
    lines+=[' '.join(map(str,cl+[0])) for cl in cs]
    path.write_text('\n'.join(lines)+'\n')
    models=set()
    for b in product([0,1],repeat=n):
        if all(any((x>0)==b[abs(x)-1] for x in c) for c in cs):
            models.add(tuple(i if b[i-1] else -i for i in (show or range(1,n+1))))
    # Ganak fills in the complementary probability when only one sign is given.
    def weight(x):
        if x in w: return Fraction(w[x])
        return 1-Fraction(w[-x]) if -x in w else Fraction(1)
    expected=mult*sum((math.prod(weight(x) for x in m) for m in models),Fraction())
    result={'case':name,'mode':mode,'count':str(expected),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'binary_sha256':sha}
    for control in ([False,True] if off else [False]):
        cmd=[exe,'--seed','0','--prob','0','--verb','1','--mode',str(mode),'--maxcache','256','--threads','1']
        if control:cmd+=['--petri','0']
        if compile:
            dest.unlink(missing_ok=True)
            cmd+=['--compile',dest]
        p=subprocess.run(cmd+[path],capture_output=True,timeout=10)
        out=p.stdout.decode(errors='replace')
        val=re.findall(r'^c s exact arb (?:int|frac) (\S+)',out,re.M)
        marker=next((x for x in out.splitlines() if '[petri] counted' in x),None)
        ok=bool(p.returncode==0 and len(val)==1 and Fraction(val[0])==expected)
        ok &= not marker if control else hit is None or bool(marker)==hit
        if compile:ok &= dest.exists() and dest.stat().st_size>0
        if not control: result['marker']=marker
        result['off' if control else 'on']=bool(ok)
        if not ok:
            result.setdefault('failed',[]).append(dict(control=control,exit=p.returncode,output=out[-350:],stderr=p.stderr.decode(errors='replace')[-200:],lines=lines))
    print(json.dumps(result),flush=True)
    summary.append(result)
with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as d:
    path=Path(d)/'no_metadata.cnf'
    dest=Path(d)/'dnnf.out'
    case('base',6,base,True)
    case('unsat',6,[[1],[4]]+base[2:],True)
    case('fold',7,gate)  # Petri or a structural route
    case('neutral-weighted-aux',7,gate,True,{1:'0.3',-1:'0.7',7:'0.4',-7:'0.4'},7)
    case('asymmetric-aux',7,gate,False,{7:'0.7',-7:'0.3'})
    case('flipped-negative-weight-literal',6,base,True,{-3:'0.375'})
    case('projection',6,base,False,show=[1])
    case('projected-weighted',6,base,False,{1:'0.3',-1:'0.7'},show=[1])
    case('compile',6,base,False,compile=True)
    case('quantifiers',6,base,False,quant=True)
    case('factor',6,base,True,mult=7)
    case('missing-conflict',6,base[:-1])  # Petri or a structural route
    case('extra-clause',6,base+[[1,-5]],False)
    case('one-way-gate',7,gate[:2]+gate[4:],False)
    case('empty-clause',7,gate+[[]],False)
    case('repeated-conflict',6,base+[base[-1]],True)
    case('separate-components',9,base+[[7,9]],True)
    case('non-nested',9,[[1,2],[5,6],[7,9]]+[[-i,-(i+3)] for i in range(1,7)])
    # All three labels miss at least one row. No label pins the entire graph.
    signed=[4,-9,3,-6,5,-2,7,-1,8]
    scrambled=[[(1 if x>0 else -1)*signed[abs(x)-1] for x in row] for row in
               [[1,2],[5,6],[7,9]]+[[-i,-(i+3)] for i in range(1,7)]]
    case('unanchored-scrambled',9,scrambled,True)
    case('unanchored-scrambled-weighted',9,scrambled,True,{1:'0.3',-1:'0.7',-3:'0.6'})
    for k in range(args.trials):
        nr,q=rng.choice([(2,2),(2,3),(3,3),(3,2),(4,2),(3,4)])
        n=nr*q
        cs=[]
        for i in range(nr):
            eligible=rng.randint(1,(1<<q)-1)
            cs.append([i*q+j+1 for j in range(q) if (eligible>>j)&1])
            for h in range(i):
                if rng.randrange(3): cs.extend([[-(i*q+j+1),-(h*q+j+1)] for j in range(q)])
        if k%4==2:cs.pop(rng.randrange(len(cs)))
        if k%4==3:cs.append([rng.choice([-x,x]) for x in rng.sample(range(1,n+1),rng.randint(1,4))])
        perm=rng.sample(range(1,n+1),n)
        if k%5:perm=[rng.choice([-x,x]) for x in perm]
        else:perm=list(range(1,n+1))
        cs=[[(1 if x>0 else -1)*perm[abs(x)-1] for x in c] for c in cs]
        rng.shuffle(cs)
        w={}
        if k%2:
            for v in range(1,n+1):
                for x in [-v,v]:w[x]=rng.choice(['0.125','0.2','0.3','0.75','1'])
        case(f'random-{k}',n,cs,w=w,off=False)
raise SystemExit(int(any('failed' in r for r in summary)))
