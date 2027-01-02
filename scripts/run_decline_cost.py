#!/usr/bin/env python3
"""Measure isolated route costs on the v1 T03 and T11 releases (Linux).

Example from the Ganak repository root after building ganak-direct:
    c++ -std=c++20 -O2 -DNDEBUG -I. scripts/decline_cost.cpp \
        build/lib/libganak-direct.a -lgmpxx -lgmp -o decline_cost
    python3 scripts/run_decline_cost.py ./decline_cost /path/to/inputs > costs.csv

The inputs directory must contain hard_inputs.csv and extracted t03-skolem/
and t11-auction-knapsack/ directories. Test controls come from MCC and the
public Ganak hard-inputs v1 collection. No network access is required.
"""
import csv
import pathlib
import subprocess
import sys


def main():
    binary, base = map(pathlib.Path, sys.argv[1:])
    with (base / 'hard_inputs.csv').open() as f:
        rows = [r for r in csv.DictReader(f) if r['task'] == 'pmc']

    def largest(prefix, n, m, size, max_show):
        pool = [r for r in rows if r['target'].startswith(prefix)
                and int(r['nvars']) <= n and int(r['nclauses']) <= m
                and int(r['nshow']) <= max_show]
        return sorted(pool, key=lambda r: (-int(r['nvars']), r['id']))[:size]

    chosen = [r for r in rows if r['id'].startswith(('001983fc', '1cfa1c8c'))]
    chosen += largest('t11-', 100000, 500000, 3, 256)
    chosen += largest('t03-', 8192, 32768, 8, 8192)
    if len(set(r['id'] for r in chosen)) != 13:
        raise ValueError('expected 13 distinct v1 controls')

    print('id,nvars,nclauses,nshow,route,status,work,wall_s,cpu_s,pre_peak_kib,peak_kib,detail',
          flush=True)
    for r in chosen:
        for route in ['products', 'witness']:
            # A fresh exec for each measurement avoids a prior route's peak.
            # Stream through a shell so Python's data buffers never contribute.
            data = subprocess.check_output(
                ['bash', '-o', 'pipefail', '-c',
                 'xzcat -- "$1" | prlimit --as=3758096384 "$2" "$3"',
                 'measurement', str(base / r['file']), str(binary.resolve()), route],
                text=True)
            fields = next(csv.reader(data.splitlines()))
            if fields[:3] != [r['nvars'], r['nclauses'], r['nshow']] or fields[3] != route:
                raise ValueError(f"header mismatch for {r['id']}")
            print(r['id'] + ',' + data.strip(), flush=True)


if __name__ == '__main__':
    main()
