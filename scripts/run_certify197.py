#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Replay C1 with one worker per independent process; checkpoints after each input.

Usage: scripts/run_certify197.py --ganak build/ganak --manifest c1-pr197-unchecked.csv \
       --inputs /path/to/extracted/tars --out /path/to/results.csv --jobs 2
Inputs are the public release archives, not the private control suite.
"""
import argparse
import concurrent.futures
import csv
from fractions import Fraction
import json
import lzma
import os
import signal
from pathlib import Path
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time

# Exact benchmark rational counts can exceed Python 3.11's decimal print cap.
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

from certify197 import dimacs

CAP = '3758096384'
COLS = ['id','status','wall_s','work','count','cross_check','independent_check','variants',
        'certificate_bytes','check_wall_s','check_work','checker_count','route','reason']


def run(cmd, limit):
    start = time.monotonic()
    p = subprocess.Popen(['prlimit','--as='+CAP,'--', *map(str, cmd)], text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, start_new_session=True)
    try:
        out, err = p.communicate(timeout=limit)
        return p.returncode, out, err, round(time.monotonic()-start, 4)
    except subprocess.TimeoutExpired:
        # The Python checker can have a GMP worker process. Kill the whole
        # process group, not only the wrapper, on an external time limit.
        try: os.killpg(p.pid, signal.SIGKILL)
        except ProcessLookupError: pass
        out, err = p.communicate()
        return 124, out, 'timeout', round(time.monotonic()-start, 4)


def count(out):
    values = re.findall(r'^c s exact arb (?:int|frac) ([^\r\n]+)', out, re.M)
    if len(values) != 1:
        return None
    try:
        return Fraction(values[0].strip())
    except ValueError:
        return None


def route_work(out):
    lines = [line for line in out.splitlines() if 'counted' in line or '[projected CSP] nodes' in line]
    line = lines[-1] if lines else ''
    route = re.search(r'\[([^]]+)\]', line)
    work = re.search(r'\| work (\d+)', line)
    return (route[1] if route else '', work[1] if work else '')


def certify(args, row, cnf, proof):
    mode = '1' if row['task'] in ('wmc','pwmc') else '0'
    command = [args.ganak,'--mode',mode,'--threads','1','--seed','0','--prob','0','--verb','1']
    command += ['--prover','pr197','--certify',proof,cnf]
    rc, out, err, sec = run(command, args.timeout)
    val = count(out)
    route, work = route_work(out)
    result = dict(status='not certifiable', wall_s=sec, work=work,
                  count=str(val) if val is not None else '', route=route,
                  cross_check='none', independent_check='not completed', variants='not run')
    if rc or val is None or not proof.is_file():
        result['reason'] = ('solver timeout' if rc==124 else (err.strip().splitlines() or ['missing exact count or proof'])[-1])[:400]
        if args.baseline_on_decline and rc != 124:
            brc, bout, berr, btime = run(command[:-3]+[cnf], args.timeout)
            bval = count(bout)
            if brc == 0 and bval is not None:
                result['count'] = str(bval)
                result['cross_check'] = f'ordinary benchmark only ({btime}s)'
        return result
    result['certificate_bytes'] = proof.stat().st_size
    result['route'] = (route+' / ' if route else '')+proof.read_text().split()[2]
    check = [sys.executable,args.checker,'--count',cnf,proof,'--backend',args.backend,
             '--ternary-backend',args.ternary_backend,'--transfer-backend',args.transfer_backend,'--choices-kernel',args.choices_kernel,'--work-limit',str(args.work_limit)]
    rc, out, err, seconds = run(check,args.timeout)
    result['check_wall_s'] = seconds
    match = re.search(r'^c checker work (\d+)$',out,re.M)
    result['check_work'] = match[1] if match else ''
    checked = count(out)
    if rc != 0 or checked is None or 's CERTIFIED COUNT' not in out:
        result['reason'] = ('checker timeout' if rc==124 else (err.strip().splitlines() or ['checker failed'])[-1])[:400]
        result['independent_check'] = 'rejected or incomplete'
        return result
    result['checker_count'] = str(checked)
    result['cross_check'] = 'count 2 independent checker'
    result['independent_check'] = 'exact agreement' if val == checked else 'exact disagreement'
    result['status'] = 'certified' if val == checked else 'disagreement'
    result['reason'] = '' if val == checked else f"terminal step {result['route']}: independently checked count differs"
    return result


def transformed(source, dest, style):
    n, rows, shown, weights, _ = dimacs(source)
    rng = random.Random(919)
    names = list(range(1, n+1))
    if style=='rename':
        rng.shuffle(names)
    flips = [rng.choice((-1,1)) if style=='negate' else 1 for _ in names]
    def ren(l):
        v = abs(l)-1
        return (1 if l>0 else -1)*flips[v]*names[v]
    rows = [[ren(l) for l in r] for r in rows]
    if style=='shuffle':
        rng.shuffle(rows)
        for r in rows: rng.shuffle(r)
    with open(dest,'w') as f:
        f.write(f'p cnf {n} {len(rows)}\n')
        f.write('c p show '+' '.join(str(names[v-1]) for v in sorted(shown))+' 0\n')
        for l,w in weights.items():
            f.write(f'c p weight {ren(l)} {w} 0\n')
        for r in rows:
            f.write(' '.join(map(str,r))+' 0\n')


def one(args, row):
    result = dict(id=row['id'], status='not certifiable', reason='input file missing',variants='not run')
    input_path = args.inputs/row['file']
    if not input_path.is_file():
        return result
    with tempfile.TemporaryDirectory(dir=args.scratch,prefix=row['id']+'-') as tmp:
        tmp = Path(tmp); cnf=tmp/'in.cnf'; proof=tmp/'count.proof'
        with lzma.open(input_path,'rb') as src, cnf.open('wb') as dst:
            shutil.copyfileobj(src,dst)
        result.update(certify(args,row,cnf,proof))
        if proof.is_file() and args.keep_proofs:
            shutil.copyfile(proof,args.keep_proofs/(row['id']+'.proof'))
        if args.variants and result['status']=='certified':
            variants={}
            for style in ('rename','shuffle','negate'):
                dest=tmp/(style+'.cnf'); pf=tmp/(style+'.proof')
                transformed(cnf,dest,style)
                v=certify(args,row,dest,pf)
                variants[style]={k:v.get(k,'') for k in ('status','work','check_work','wall_s','count','reason')}
                if v.get('count') and v['count']!=result['count']:
                    variants[style]['status']='disagreement with original'
            result['variants']=json.dumps(variants,separators=(',',':'))
    return result


def main():
    root=Path(__file__).resolve().parents[1]
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ganak',type=Path,required=True)
    p.add_argument('--checker',type=Path,default=root/'scripts/certify197.py')
    p.add_argument('--backend',type=Path,default=root/'build/certify197_domains')
    p.add_argument('--ternary-backend',type=Path,default=root/'build/certify197_ternary')
    p.add_argument('--transfer-backend',type=Path,default=root/'build/certify197_transfer')
    p.add_argument('--choices-kernel',type=Path,default=root/'build/certify197_choices_kernel')
    p.add_argument('--manifest',type=Path,required=True)
    p.add_argument('--inputs',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--scratch',type=Path,default=None)
    p.add_argument('--keep-proofs',type=Path)
    p.add_argument('--timeout',type=int,default=900)
    p.add_argument('--work-limit',type=int,default=1<<34)
    p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--baseline-on-decline',action='store_true')
    p.add_argument('--variants',action='store_true')
    p.add_argument('--id-prefix',action='append',default=[])
    args=p.parse_args()
    if args.keep_proofs: args.keep_proofs.mkdir(parents=True,exist_ok=True)
    rows=list(csv.DictReader(args.manifest.open()))
    results={r['id']: dict(id=r['id'],status='not certifiable',reason='not run yet',variants='not run') for r in rows}
    if args.out.is_file():
        for r in csv.DictReader(args.out.open()):
            if r['id'] in results and r.get('reason')!='not run yet': results[r['id']]=r
    def save():
        temp=args.out.with_suffix('.tmp')
        with temp.open('w') as f:
            w=csv.DictWriter(f, fieldnames=COLS,extrasaction='ignore'); w.writeheader(); w.writerows(results.values())
        temp.replace(args.out)
    save()
    selected=[r for r in rows if not args.id_prefix or any(r['id'].startswith(x) for x in args.id_prefix)]
    selected.sort(key=lambda r:float(r['pr197_server_s']))
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures={pool.submit(one,args,r):r for r in selected if results[r['id']]['reason']=='not run yet'}
        for done in concurrent.futures.as_completed(futures):
            row=futures[done]
            try: result=done.result()
            except Exception as e: result=dict(id=row['id'],status='not certifiable',reason=f'harness error: {e}',variants='not run')
            results[row['id']]=result; save()
            print(row['id'],result['status'],result.get('reason',''),flush=True)


if __name__=='__main__': main()
