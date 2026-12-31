#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Audit the first polarity attempt on MCC inputs with "c t" headers.

    python3 scripts/check_polarity_sweeps.py --ganak build/ganak /data/t11/*.cnf.xz > sweeps.csv
    python3 scripts/check_polarity_sweeps.py --ganak build/ganak --handoff /data/t11/*.cnf.xz

Disable earlier direct routes and stop on a polarity decline. These are
route measurements, not end-to-end Ganak benchmark times. A direct sweep
never entered a join. Only sweep-fallback means a join actually declined.
With --plans, sweep-layout and sweep-scope distinguish shape rejections
before and after assigning shared bits. Sweep-tree exceeds the tree limit.
prior_work is the work to the plan in that mode, or to the sweep for any
completed or declined sweep. Use --handoff to observe that cost without
running the sweep to completion. A join that does not hand off still runs
to its first result. Input decompression is outside the timings.
"""
import argparse
import csv
import lzma
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time


# The benchmark always runs under the 3.5 GiB address-space cap.
CAP = ("prlimit", "--as=3758096384")


def attempt(ganak, path, mode, budget, plans=False, *, prefix=CAP,
            join_work=None, handoff=False, predictions=None):
    cmd = [*prefix, ganak, "--mode", str(mode),
           "--seed", "0", "--threads", "1", "--prob", "0", "--verb", "2",
           "--thresholdwork", "0", "--hammingwork", "0", "--projectwork", "0",
           "--pricedwork", "0", "--circuitwork", "0", "--polaritydec", "0",
           "--polaritywork", str(budget)]
    if join_work is not None:
        cmd += ["--polarityjoinwork", str(join_work)]
    cmd.append(str(path))
    route, prior, work = "precheck", "", ""
    start = time.monotonic()
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            if "[polarity]" in line:
                if "[polarity] plan " in line:
                    route, prior = line.split("[polarity] plan ")[1].strip().split(" | work ")
                    if plans:
                        elapsed = time.monotonic() - start
                        proc.terminate()
                        return route, "plan only", prior, "", round(elapsed, 6), ""
                    continue
                if " | predicted work " in line:
                    if predictions is not None:
                        predictions.append(int(line.split()[-1]))
                    continue
                if " | prior work " in line:
                    route, prior = line.split("[polarity] ")[1].strip().split(" | prior work ")
                    if handoff:
                        elapsed = time.monotonic() - start
                        proc.terminate()
                        return route, "sweep entry", prior, "", round(elapsed, 6), ""
                    continue
                work = line.split()[-1] if " work " in line else ""
                if " declined " in line:
                    # Do not let a later general-search solve mask a decline.
                    elapsed = time.monotonic() - start
                    proc.terminate()
                    reason = re.split(r" functions | \| ", line.split(" declined ")[1])[0].strip()
                    return route, reason, prior, work, round(elapsed, 6), ""
            if line.startswith("c s exact arb ") and route != "precheck":
                count = line.split()[-1]
                if proc.wait() == 0:
                    return route, "counted", prior, work, round(time.monotonic()-start, 6), count
                break
    raise RuntimeError(f"No first-attempt result from {cmd} (exit {proc.returncode})")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ganak", default="build/ganak")
    parser.add_argument("--work", type=int, default=2500000000)
    parser.add_argument("--join-work", type=int, help="override the short polynomial prediction cap")
    stop = parser.add_mutually_exclusive_group()
    stop.add_argument("--plans", action="store_true", help="stop at the plan, before BDD construction")
    stop.add_argument("--handoff", action="store_true", help="stop at sweep entry, if reached")
    parser.add_argument("paths", nargs="+", type=Path)
    opt = parser.parse_args()
    writer = csv.writer(sys.stdout)
    fields = ["id", "task", "route", "result", "prior_work", "total_work", "wall_s", "count"]
    if not opt.plans:
        fields.append("predicted_work")
    writer.writerow(fields)
    with tempfile.TemporaryDirectory() as directory:
        for src in opt.paths:
            path = src
            if src.suffix == ".xz":
                path = Path(directory) / "input.cnf"
                with lzma.open(src) as f, path.open("wb") as out:
                    shutil.copyfileobj(f, out)
            with path.open() as f:
                task = next(line.split()[2] for line in f if line.startswith("c t "))
            predictions = []
            if task in ("pmc", "pwmc"):
                row = attempt(opt.ganak, path, int(task == "pwmc"), opt.work, opt.plans,
                              join_work=opt.join_work, handoff=opt.handoff, predictions=predictions)
            elif task in ("mc", "wmc"):
                row = ("", "no projection", "", "", "", "")
            else:
                raise ValueError(f"{src}: unsupported task {task}")
            record = [src.name.split(".")[0], task, *row]
            if not opt.plans:
                record.append(predictions[0] if predictions else "")
            writer.writerow(record)
            sys.stdout.flush()


if __name__ == "__main__":
    main()
