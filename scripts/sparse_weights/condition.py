"""Lossless sparse-weight reduction for nonprojected, nonnegative paired rational WMC."""

import argparse
import hashlib
import itertools
import json
import os
import pathlib
import re
import resource
import shutil
import subprocess
import tempfile
import time
from fractions import Fraction as Q

D = pathlib.Path(__file__).resolve().parent
BIN = pathlib.Path(
    os.environ.get("GANAK") or shutil.which("ganak") or "ganak"
).resolve()
FLAGS = [
    "--prob",
    "0",
    "--maxcache",
    "256",
    "--threads",
    "1",
    "--seed",
    "0",
    "--verb",
    "0",
]
AS = 896 * 2**20


def limit():
    resource.setrlimit(resource.RLIMIT_AS, (AS, AS))
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))


def digest(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def need(c, msg):
    if not c:
        raise ValueError(msg)


def read(p):
    clauses = []
    w = {}
    header = False
    for line in open(p, "rb"):
        t = line.split()
        if not t:
            continue
        if t[0] == b"c":
            if t[:3] == [b"c", b"p", b"weight"]:
                need(len(t) == 6 and t[5] == b"0", "weight syntax")
                x = int(t[3])
                v = Q(t[4].decode("ascii"))
                need(x and v >= 0 and x not in w, "bad weight")
                w[x] = v
            else:
                need(
                    t[1:2]
                    not in ([b"ind"], [b"p"], [b"project"], [b"show"], [b"weight"])
                    and (t[1:2] != [b"t"] or t[2:] == [b"wmc"]),
                    "annotation",
                )
        elif t[0] == b"p":
            need(not header and len(t) == 4 and t[1] == b"cnf", "header")
            n, m = map(int, t[2:])
            need(n >= 0 and m >= 0, "negative dimensions")
            header = True
        else:
            need(header and t[-1] == b"0", "single-clause lines required")
            need(all(1 <= abs(int(x)) <= n for x in t[:-1]), "bad literal")
            clauses.append(line.strip() + b"\n")
    need(
        header and len(clauses) == m and all(abs(x) <= n and -x in w for x in w),
        "count or unpaired weight",
    )
    return n, clauses, w


def partition(w):
    scale = Q(1)
    split = []
    pins = []
    for i in sorted(x for x in w if x > 0):
        pos, neg = w[i], w[-i]
        if pos == neg:
            scale *= pos
        elif pos == 0 or neg == 0:
            pins.append(i if pos else -i)
            scale *= pos or neg
        else:
            split.append(i)
    return scale, split, pins


def invoke(path, mode, deadline, arms):
    args = [str(BIN), "--mode", str(mode), *FLAGS, str(path)]
    record = {"mode": mode}
    arms.append(record)
    start = time.monotonic()
    cpu = time.process_time()
    left = deadline - start
    if left <= 0:
        raise TimeoutError()
    try:
        try:
            proc = subprocess.run(
                args,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=left,
                preexec_fn=limit,
            )
        except subprocess.TimeoutExpired as e:
            record.update(
                status="timeout", tail=(e.stdout or b"")[-250:].decode(errors="replace")
            )
            raise TimeoutError()
        record["code"] = proc.returncode
        raw = proc.stdout
        m = re.findall(
            rb"^c s exact arb (?:int|frac) ([0-9]+(?:/[1-9][0-9]*)?)\s*$",
            raw,
            flags=re.M,
        )
        if proc.returncode or len(m) != 1 or b"epsilon: 0 delta: 0" not in raw:
            record.update(status="error", tail=raw[-500:].decode(errors="replace"))
            raise ValueError("missing exact output")
        ans = Q(m[0].decode())
        need(mode or ans.denominator == 1, "non-integer branch")
        record.update(status="exact", value=str(ans))
        return ans
    finally:
        record["wall_s"] = time.monotonic() - start


def condition(path, deadline, max_bits, rec):
    n, clauses, w = read(path)
    scale, split, pins = partition(w)
    rec.update(split=split, scale=str(scale), fixed=pins)
    if not scale:
        return Q(0)
    need(len(split) <= max_bits, "branch cap exceeded")
    body = (
        "p cnf %s %s\n" % (n, len(clauses) + len(pins) + len(split))
    ).encode() + b"".join(clauses)
    total = Q(0)
    with tempfile.TemporaryDirectory() as d:
        target = pathlib.Path(d) / "branch.cnf"
        for signs in itertools.product((-1, 1), repeat=len(split)):
            cube = [k * s for k, s in zip(split, signs)]
            coeff = scale
            for x in cube:
                coeff *= w[x]
            target.write_bytes(
                body + b"".join(("%d 0\n" % x).encode() for x in pins + cube)
            )
            try:
                value = invoke(target, 0, deadline, rec["arms"])
            finally:
                if rec["arms"]:
                    rec["arms"][-1].update(cube=cube, factor=str(coeff))
            total += coeff * value
    return total


def run(path, which, seconds, max_bits):
    details = dict(
        input=path.name,
        input_sha256=digest(path),
        binary_sha256=digest(BIN),
        flags=FLAGS,
        rlimit_as_bytes=AS,
        arm=which,
        timeout_s=seconds,
        max_bits=max_bits,
        arms=[],
    )
    t = time.monotonic()
    cpu = time.process_time()
    ch = resource.getrusage(resource.RUSAGE_CHILDREN)
    try:
        if which == "direct":
            read(path)
        if which == "direct":
            answer = invoke(path, 1, t + seconds, details["arms"])
        elif which == "condition":
            answer = condition(path, t + seconds, max_bits, details)
        elif which == "single":
            from encode import single

            answer = single(path, t + seconds, max_bits, details)
        else:
            raise ValueError(which)
        if time.monotonic() - t > seconds:
            raise TimeoutError()
        details.update(status="exact", value=str(answer))
    except TimeoutError:
        details.update(status="timeout")
    except (ValueError, ZeroDivisionError) as ex:
        details.update(status="decline", reason=str(ex))
    u = resource.getrusage(resource.RUSAGE_CHILDREN)
    details.update(
        wall_s=time.monotonic() - t,
        cpu_s=time.process_time()
        - cpu
        + u.ru_utime
        + u.ru_stime
        - ch.ru_utime
        - ch.ru_stime,
        child_maxrss_kib=u.ru_maxrss,
    )
    return details


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("cnf", type=pathlib.Path)
    a.add_argument("arm", choices=["direct", "condition", "single"])
    a.add_argument("--seconds", type=float, default=120)
    a.add_argument("--bits", type=int, default=4)
    cfg = a.parse_args()
    print(json.dumps(run(cfg.cnf, cfg.arm, cfg.seconds, cfg.bits), indent=2))
