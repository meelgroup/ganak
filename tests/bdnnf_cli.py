#!/usr/bin/env python3
"""What bdnnf prints, above all for wrong arguments and files. Usage: bdnnf_cli.py GANAK BDNNF"""

import gzip
import os
import subprocess
import sys
import tempfile

GANAK, BDNNF = map(os.path.abspath, sys.argv[1:3])
bad = 0


def write(name, text):
    with open(name, "w", encoding="ascii") as f:
        f.write(text)


def check(args, rc, out=None, err=None, not_err=None):
    """out: the whole stdout; err: "" for none at all, else a part of it"""
    global bad
    r = subprocess.run([BDNNF] + args.split(" "), capture_output=True, text=True, timeout=20, check=False)
    if (r.returncode != rc or (out is not None and r.stdout != out)
            or (err is not None and (err not in r.stderr or (err == "" and r.stderr)))
            or (not_err and not_err in r.stderr)):
        bad += 1
        print(f"bdnnf {args}: exit {r.returncode}, wanted {rc}, {out!r}, {err!r}\nstdout: {r.stdout}stderr: {r.stderr}")


with tempfile.TemporaryDirectory() as d:
    os.chdir(d)
    cnf = "p cnf 5 3\n1 2 0\n-1 3 0\n4 -5 2 0\n"
    write("f.cnf", cnf)
    with gzip.open("f.cnf.gz", "wt") as f:
        f.write(cnf)
    write("more.cnf", "p cnf 5 1\n-2 0\n")
    with gzip.open("more.cnf.gz", "wt") as f:
        f.write("p cnf 5 1\n-2 0\n")
    write("q", "1\n-2 3 0\n")
    write("badq", "1 x\n")
    write("obj", "x 1\n")
    write("zero.cnf", "p cnf 5 0\nc p weight 1 1/0 0\n")
    write("badw.cnf", "p cnf 5 0\nc p weight 1 0.x 0\n")
    subprocess.run([GANAK, "--arjun", "0", "--compile", "c", "--certify", "p", "f.cnf"], check=True, capture_output=True)

    check("count c", 0, "15\n", "")
    check("count c --assume 1,2", 0, "4\n", "")
    check("count c --assume 1,x", 1, "", "--assume: 'x' is not a literal")
    check("count c --assume 1x", 1, "", "'1x' is not a literal")
    check("count c --assume 99999999999", 1, "", "'99999999999' is not a literal")
    check("count c --assume 9", 1, "", "--assume 9: not a projection var")
    check("count c --assume", 1, "", "--assume needs a value")
    check("count c --cnf zero.cnf", 1, "", "bad weight: 1/0")
    check("count c --cnf badw.cnf", 1, "", "bad weight: 0.x")
    check("sample c -n x", 1, "", "-n needs a non-negative integer, not 'x'")
    check("sample c -n -1", 1, "", "-n needs a non-negative integer")
    check("sample c -n 99999999999999999999", 1, "", "too large")
    check("enum c --start -3", 1, "", "--start needs a non-negative integer")
    check("batch c q --cache x", 1, "", "--cache needs a number of GB")
    check("batch c q", 0, "7\n3\n", "")
    check("batch c badq", 1, "", "badq: 'x' is not a literal")
    check("batch c", 1, "", "no file of queries given")
    check("twise-check c badq", 1, "", "badq: 'x' is not a literal")
    check("opt c --obj obj", 1, "", "obj: 'x' is not a literal")
    check("sample c -n 3 --cnf f.cnf.gz", 0, None, "c o 3 models satisfy the CNF")
    check("sample c -n 30 --cnf more.cnf.gz", 1)
    check("sample c -n 3 --cnf f.cnf --verb 0", 0, None, "")

    check("nonsense c", 1, "", "unknown command 'nonsense'")
    check("count", 1, "", "no circuit given\nUsage: bdnnf count <in.bdnnf>")
    check("count c --bogus", 1, "", "unknown option --bogus\nUsage: bdnnf count")
    check("count c c", 1, "", "unexpected argument c")
    check("count nofile", 1, "", "bdnnf count: nofile: cannot open the file\n")
    check("count f.cnf", 1, "", "f.cnf: not a circuit but a CNF")
    check("count f.cnf.gz", 1, "", "not a circuit but a gzipped file")
    check("dump p", 1, "", "p: not a circuit but a proof, see bdnnf dump-proof")
    check("dump-proof c", 1, "", "c is not a proof")
    check("count c --verb x", 1, "", "--verb needs a non-negative integer")

    check("verify c", 0, "bdnnf verify: OK (count=15, nodes=6)\n", "")
    check("verify c -q", 0, "", "")
    check("verify c --cnf f.cnf --verb 0", 0, "bdnnf verify: OK (count=15, nodes=6)\n", "")
    check("verify c --cnf more.cnf", 1)
    check("verify c --cnf nofile", 1, "", "bdnnf verify: cannot open nofile\n")
    with open("c", "rb") as f:
        data = f.read()
    with open("cut", "wb") as f:
        f.write(data[:60])
    check("verify cut", 1, "", "cut: ")

    for cmd, tail in (("dump", ""), ("dot", ""), ("to-d4", ""), ("compact", ""), ("to-scpog", " --cnf f.cnf --proof p")):
        check(f"{cmd} c out{tail}", 0, "", "c o wrote out: ")
        check(f"{cmd} c out{tail} --verb 0", 0, "", "")
        check(f"{cmd} c c{tail}", 1, "", "input and output must differ")
        check(f"{cmd} c nodir/x{tail}", 1, "")
        check(f"{cmd} nofile out{tail}", 1, "", "nofile: cannot open the file")
        if os.path.exists("/dev/full"):
            check(f"{cmd} c /dev/full{tail}", 1, "")
    check("dump-proof p out", 0, "", "c o wrote out: ")
    check("dump c out", 0)
    check("count out", 1, "", "not a circuit but the text of bdnnf dump")
    check("dump c", 0, None, "")

    for cmd in ("verify count sample enum lits batch atomic twise twise-check opt core stream compact stats dump "
                "dump-proof to-d4 to-scpog dot").split():
        check(f"{cmd} -h", 0, None, "")
        check(cmd, 1, "", "given\nUsage: bdnnf " + cmd)
        check(f"{cmd} --bogus", 1, "", "unknown option --bogus")
    check("-h", 0, None, "")
print(f"{bad} wrong")
sys.exit(bad != 0)
