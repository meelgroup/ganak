"""Black-box differential tests on anonymized CNFs. Python 3.11+, standard library."""
import argparse, collections, functools, hashlib, itertools, json, random, re, subprocess, tempfile
from pathlib import Path
from fractions import Fraction

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("binary",type=Path)
parser.add_argument("--trials",type=int,default=80)
parser.add_argument("--seed",type=int,default=74823471)
a=parser.parse_args()
rng=random.Random(a.seed)
stats=collections.Counter()
exe=str(a.binary.resolve())

@functools.lru_cache(None)
def truth(n):
    assert 0<n<=18
    allbits=(1<<(1<<n))-1
    bits={i:allbits//((1<<(1<<(i-1)))+1)<<(1<<(i-1)) for i in range(1,n+1)}
    bits.update({-i:allbits^x for i,x in list(bits.items())})
    return allbits,bits

def brute(n,cs):
    live,bits=truth(n)
    for c in cs:
        sat=0
        for x in c: sat|=bits[x]
        live&=sat
    return live.bit_count()

def permute(n,cs):
    p=[0]+rng.sample(range(1,n+1),n)
    for j in range(1,n+1): p[j]*=rng.choice([-1,1])
    out=[]
    for c in cs:
        row=[p[abs(x)]*(1 if x>0 else -1) for x in c]
        rng.shuffle(row)
        out.append(row)
    rng.shuffle(out)
    return out

def case(kind,n,cs,expected=None,extra=(),header='',bypass=False,anon=True):
    if expected is None: expected=brute(n,cs)
    if anon: cs=permute(n,cs)
    dimacs=f'p cnf {n} {len(cs)}\n'+header+''.join(' '.join(map(str,c))+' 0\n' for c in cs)
    args=[exe,'--seed','0','--prob','0','--threads','1','--verb','1','--maxcache','256',*extra]
    p=subprocess.run(args,input=dimacs,text=True,capture_output=True,timeout=10)
    markers=[x.split('[structural] counted ')[1] for x in p.stdout.splitlines() if '[structural] counted ' in x]
    vals=re.findall(r'^c s exact arb (?:int|frac) (\S+)',p.stdout,re.M)
    if (p.returncode or len(vals)!=1 or Fraction(vals[0])!=expected or (bypass and markers)):
        raise AssertionError((kind,expected,args,dimacs,markers,p.stdout[-1200:],p.stderr[-300:]))
    stats[kind+' / '+(markers[0].split()[0] if markers else 'other')]+=1

def xor(bits,parity):
    return [[-x if t else x for x,t in zip(bits,v)] for v in itertools.product((0,1),repeat=len(bits))
        if sum(v)%2!=parity]

def onehot(k,seq):
    groups=[list(range(1+i*k,1+(i+1)*k)) for i in range(2 if seq else 3)]
    n=k*len(groups)
    cs=[]
    for g in groups:
        cs.append(g)
        if not seq:
            cs.extend([-x,-y] for x,y in itertools.combinations(g,2))
            continue
        s=list(range(n+1,n+k));n+=k-1
        cs.extend([[-g[0],s[0]],[-g[-1],-s[-1]]])
        for i in range(1,k-1):
            cs.extend([[-g[i],s[i]],[-s[i-1],s[i]],[-g[i],-s[i-1]]])
    for u,v in itertools.combinations(groups,2):
        pairs=rng.sample(list(itertools.product(u,v)),rng.randint(1,k*k-1)) if seq or rng.randrange(2) else zip(u,v)
        cs.extend([-x,-y] for x,y in pairs)
    return n,cs

def guard():
    cs=[]
    for j in range(3):
        row=[]
        for i in range(3):
            s=7+3*j+i
            row.append(s)
            for x in (2*i+1,2*i+2): cs.append([-s,x*rng.choice([-1,1])])
        cs.append(row)
    return 15,cs

def alias(n,cs):
    x=rng.choice(rng.choice(cs));z=n+1
    out=[[z if y==x else y for y in c] if rng.randrange(2) else c[:] for c in cs]
    return z,out+[[x,-z],[-x,z]]

def gate(n,cs):
    c=next(c for c in cs if len(c)>=3)
    x,y=c[:2];z=n+1
    return z,[r for r in cs if r is not c]+[[-z,x,y],[z,-x],[z,-y],[z]+c[2:]]

for j in range(a.trials):
    for seq in [False,True]:
        n,cs=onehot(rng.choice((3,4)),seq)
        if j%5==1: cs.pop(rng.randrange(len(cs)))
        if j%5==2: n,cs=alias(n,cs)
        if j%5==3: n,cs=gate(n,cs)
        case('sequential' if seq else 'onehot',n,cs)
    n,cs=guard()
    if j%4==1:n,cs=gate(n,cs)
    if j%4==2:n,cs=alias(n,cs)
    if j%4==3:cs.pop(rng.randrange(len(cs)))
    case('guarded',n,cs)
    n=rng.randint(6,11)
    cs=[]
    for _ in range(rng.randint(2,7)):
        cs.extend(xor(rng.sample(range(1,n+1),rng.randint(3,5)),rng.randrange(2)))
    if j%3==0:cs.pop(rng.randrange(len(cs)))
    if j%3==1:cs.extend([cs[0],cs[-1]])
    cs.extend(rng.sample(range(1,n+1),rng.choice((2,3))) for _ in range(rng.randrange(6)))
    case('mixed-xor',n,cs)
    n=rng.randint(4,11)
    cs=[[rng.choice([-1,1])*x for x in rng.sample(range(1,n+1),rng.randint(1,4))] for _ in range(rng.randint(2,26))]
    if j%2==0:cs.extend([[1,-1,2],[2,2,3]])
    case('arbitrary',n,cs)

f=xor([1,2,3,4],0)+xor([2,4,5],1)
case('multiplier',5,f,brute(5,f)*7,header='c MUST MULTIPLY BY 7 0\n')
case('projection',5,f,2,header='c p show 1 0\n',bypass=True,anon=False)
case('weighted',5,f,4,extra=['--mode','1'],header='c p weight 1 0.25 0\nc p weight -1 0.75 0\n',bypass=True,anon=False)
case('off',5,f,extra=['--structural','0'],bypass=True)
case('zero-time',5,f,extra=['--structms','0'],bypass=True)
with tempfile.TemporaryDirectory() as tmp:
    path=Path(tmp)/'out.nnf'
    case('compile',5,f,extra=['--compile',str(path)],bypass=True)
    assert path.is_file()
for _ in range(8):
    n,g=guard()
    shifted=[[x+n if x>0 else x-n for x in c] for c in f]
    case('product',n+5+1+200,g+shifted+[[n+6]],brute(n,g)*brute(5,f)*(1<<200))

def wide_domains(q, left, right, copies):
    # A universal vertex joins otherwise independent bipartite components.
    # Fix its colour. Each tuple on the left excludes precisely its distinct
    # colours at every right vertex. No colour quotient enters the count.
    local = sum((q - 1 - len(set(t))) ** right
                for t in itertools.product(range(q - 1), repeat=left))
    expected = q * local ** copies
    assert expected >= 2**64
    size = left + right
    n = 1 + copies * size
    groups = [list(range(q*i + 1, q*i + q + 1)) for i in range(n)]
    clauses = list(groups)
    for group in groups:
        clauses.extend([-a, -b] for a, b in itertools.combinations(group, 2))
    edges = [(0, i) for i in range(1, n)]
    for i in range(1, n, size):
        edges.extend(itertools.product(range(i, i + left), range(i + left, i + size)))
    for u, v in edges:
        clauses.extend([-a, -b] for a, b in zip(groups[u], groups[v]))
    case('wide-domains', n*q, clauses, expected)

wide_domains(5, 4, 4, 8)
wide_domains(10, 2, 61, 1)
print(json.dumps(dict(binary_sha256=hashlib.sha256(a.binary.read_bytes()).hexdigest(),seed=a.seed,tests=sum(stats.values()),groups=stats),indent=2,sort_keys=True))
