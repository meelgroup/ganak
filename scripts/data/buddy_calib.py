#!/usr/bin/env python3
# Refit the BuDDy cost model's weights (wc_full, wc_fop_field) from the [buddy-raw] lines of ganak logs.
# Usage: buddy_calib.py [--min-n N] LOG...   (e.g. build/data/out-ganak-*-3/*.out_ganak)
import argparse, math, re, sys
from collections import defaultdict
import numpy as np
from scipy.optimize import nnls

ANSI = re.compile(r'\x1b\[[0-9;]*m')
RAW = re.compile(r'\[buddy-raw\] (\S+) (dpll|bdd) n=(\d+) t=(\S+) (.*)')
NAMES = ["prop", "propcl", "ana", "comp", "setup", "bt", "branch", "confl",
         "bddop", "bddnode", "bddlits", "fops", "bddfops"]


def parse(fname):
    rows, weights, field = {}, None, False
    with open(fname, errors='replace') as f:
        for line in f:
            line = ANSI.sub('', line)
            if 'cycles per unit:' in line:
                weights = dict(kv.split('=') for kv in line.split(':', 1)[1].split() if '=' in kv)
            if '--mode' in line and 'called with' in line:
                m = re.search(r'--mode (\d)', line)
                field = bool(m and m.group(1) != '0')
            m = RAW.search(line)
            if m:
                v = dict(kv.split('=') for kv in m.group(5).split())
                # the last full stats win: a timed-out run prints them every 5 minutes
                rows[(m.group(1), m.group(2))] = (int(m.group(3)), float(m.group(4)),
                                                  [float(v.get(k, 0)) for k in NAMES])
    return rows, weights, field


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--min-n', type=int, default=50, help='skip buckets with fewer samples')
    ap.add_argument('logs', nargs='+')
    a = ap.parse_args()

    data = []  # (file, bucket, side, n, t, counters, field)
    for f in a.logs:
        rows, _, field = parse(f)
        for (b, side), (n, t, c) in rows.items():
            if n >= a.min_n and t > 0:
                data.append((f, b, side, n, t, c, field))
    if not data:
        sys.exit('no [buddy-raw] lines (needs a --buddy 1 run)')

    for field in (False, True):
        sel = [d for d in data if d[6] == field]
        if len(sel) < 5:
            continue
        # time per sample ~ sum_k w_k * counter_k per sample; weighted rows by sqrt(n)
        A = np.array([[c / d[3] for c in d[5]] for d in sel])
        y = np.array([d[4] / d[3] for d in sel])
        s = np.sqrt([d[3] for d in sel]) / y
        w, _ = nnls(A * s[:, None], y * s)
        pred = A @ w
        err = np.abs(pred - y) / y
        print(f"{'field' if field else 'integer'} mode: {len(sel)} (instance, bucket, side) rows")
        print("  ns per unit (cycles per unit = ns x GHz):")
        scale = 1e9
        for k, x in zip(NAMES, w):
            print(f"    {k:8s} {x*scale:10.2f}")
        print(f"  relative error: median {np.median(err):.2f}, 90th pct {np.percentile(err, 90):.2f}")
        by = defaultdict(list)
        for d, p in zip(sel, pred):
            by[(d[1], d[2])].append(math.log(p / (d[4] / d[3])))
        print("  model/measured per bucket (geomean over instances):")
        for key in sorted(by):
            v = by[key]
            print(f"    {key[0]:10s} {key[1]:4s} {math.exp(sum(v)/len(v)):6.2f}  ({len(v)} instances)")


if __name__ == '__main__':
    main()
