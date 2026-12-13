"""One-node dynamic queue of single-core exact Ganak runs (Linux, Python 3.9+)."""

import csv
import hashlib
import json
import multiprocessing as mp
import os
import random
import re
import shutil
import signal
import socket
import subprocess
import sys
import time
from pathlib import Path

from inputs import stage

HERE = Path(__file__).resolve().parent
STOCK = os.getenv("GANAK_STOCK", "work/stock/ganak")
CAP = ["--puurabackbonemaxconfl", "20000"]
COMBINED = CAP + ["--colorprecolored", "1", "--colordomnodes", "0"]
ARMS = {
    "stock": (STOCK, []),
    "cap": (STOCK, CAP),
    "combined": (STOCK, COMBINED),
    "memo": (os.getenv("GANAK_MEMO", "work/experiment/ganak"), COMBINED),
}
LIMIT = 7200
AS_BYTES = 3584 * 1024**2
COUNT = re.compile(rb"^c s exact arb int ([0-9]+)\s*$")


def bind(cpus):
    os.sched_setaffinity(0, {cpus.get()})


def run(task):
    out, row, arm, limit = task
    name = row["name"]
    dest = out / "logs" / name
    dest.mkdir(exist_ok=True)
    logfile = dest / (arm + ".log")
    executable, args = ARMS[arm]
    binary = str((HERE / executable).resolve())
    cmd = [
        "prlimit",
        f"--as={AS_BYTES}",
        "--",
        binary,
        "--mode",
        "0",
        "--threads",
        "1",
        "--seed",
        "0",
        "--prob",
        "0",
        "--verb",
        "1",
        *args,
        str(out / "cnf" / name),
    ]
    timed_out = False
    with logfile.open("wb") as log:
        env = dict(os.environ, GANAK_RESIDUAL_MEMO="1" if arm == "memo" else "0")
        start = time.monotonic()
        proc = subprocess.Popen(
            cmd, stdout=log, stderr=subprocess.STDOUT, start_new_session=True, env=env
        )

        def expire(sig, frame):
            nonlocal timed_out
            try:
                os.killpg(proc.pid, signal.SIGKILL)
                timed_out = True
            except ProcessLookupError:
                pass

        previous = signal.signal(signal.SIGALRM, expire)
        try:
            signal.setitimer(signal.ITIMER_REAL, limit)
            _, status, usage = os.wait4(proc.pid, 0)
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
            signal.signal(signal.SIGALRM, previous)
        proc.returncode = os.waitstatus_to_exitcode(status)

        wall = time.monotonic() - start
    counts, trigger = [], ""
    arjun_s = None
    passes = []
    memo = []
    backbone = []
    progress = None
    with logfile.open("rb") as stream:
        for line in stream:
            m = re.search(rb"^c o Arjun T: ([0-9.]+)", line)
            if m:
                arjun_s = float(m[1])
            m = re.search(rb"\[oracle-sparsify\] removed: (\d+).*? T: ([0-9.]+)", line)
            if m:
                passes.append((int(m[1]), float(m[2])))
            m = re.search(rb"residual-memo. probes (\d+) hits (\d+) skipped (\d+)", line)
            if m:
                memo = list(map(int, m.groups()))
            m = re.search(rb"backbone-simpl. res: .* T: ([0-9.]+)", line)
            if m:
                backbone.append(float(m[1]))
            if b"[progress]" in line:
                progress = line.decode(errors="replace").strip()
            m = COUNT.match(line)
            if m:
                counts.append(hashlib.sha256(m[1]).hexdigest())
            if b"[color]" in line and b" edges:" in line:
                trigger = line.decode(errors="replace").strip()
    exact = len(counts) == 1 and proc.returncode in (0, 10, 20)
    outcome = "timeout" if timed_out else ("solved" if exact else "error")
    digest = counts[0] if outcome == "solved" else ""
    if digest and row["reference_count_sha256"] and digest != row["reference_count_sha256"]:
        outcome = "mismatch"
    result = dict(
        name=name,
        arm=arm,
        status=outcome,
        wall_s=round(wall, 4),
        max_rss_kib=usage.ru_maxrss,
        user_s=usage.ru_utime,
        sys_s=usage.ru_stime,
        code=proc.returncode,
        cpu=next(iter(os.sched_getaffinity(0))),
        count_sha256=digest,
        reference_count_sha256=row["reference_count_sha256"],
        color=trigger,
        command=cmd,
    )
    result.update(
        arjun_cpu_s=arjun_s,
        sparsify_passes=len(passes),
        clauses_removed=sum(n for n, t in passes),
        sparsify_cpu_s=round(sum(t for n, t in passes), 4),
        memo_sample=memo,
        backbone_cpu_s=sum(backbone),
        last_progress=progress,
    )
    tmp = dest / (arm + ".tmp")
    tmp.write_text(json.dumps(result) + "\n")
    tmp.replace(dest / (arm + ".json"))
    return result


def dispatch(out, rows, cores, limit):
    rng = random.Random(20231204)
    ordered = list(rows)
    rng.shuffle(ordered)
    ordered.sort(key=lambda r: (int(r["priority"]), float(r["historical_s"])), reverse=True)
    arms = list(ARMS)
    tasks = [
        (out, row, arms[(i + j) % len(arms)], limit)
        for i, row in enumerate(ordered)
        for j in range(len(arms))
    ]
    (out / "plan.csv").write_text(
        "name,arm\n" + "".join(f"{r['name']},{a}\n" for _, r, a, _ in tasks)
    )
    (out / "logs").mkdir()
    ctx = mp.get_context("fork")
    cpus = ctx.Queue()
    for cpu in cores:
        cpus.put(cpu)
    with ctx.Pool(min(len(tasks), len(cores)), initializer=bind, initargs=(cpus,)) as pool:
        for result in pool.imap_unordered(run, tasks, chunksize=1):
            print(result["name"], result["arm"], result["status"], result["wall_s"], flush=True)


def summarize(out, rows):
    from deadlines import score

    groups = {}
    bad = False
    records = []
    for row in rows:
        counts = groups.setdefault(row["name"], set())
        for arm in ARMS:
            r = json.loads((out / "logs" / row["name"] / (arm + ".json")).read_text())
            if r["status"] == "solved":
                counts.add(r["count_sha256"])
            if r["status"] not in ("solved", "timeout"):
                bad = True
            records.append(r)
    with (out / "results.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)
    mismatches = [name for name, values in groups.items() if len(values) > 1]
    stats = {
        arm: {
            s: sum(r["arm"] == arm and r["status"] == s for r in records)
            for s in ("solved", "timeout", "error", "mismatch")
        }
        for arm in ARMS
    }
    (out / "summary.json").write_text(
        json.dumps(dict(outcomes=stats, disagreements=mismatches), indent=2)
    )
    score(out)
    if bad or mismatches:
        raise RuntimeError(f"See results.csv for solver failures or count mismatches: {mismatches}")


def main(out):
    expected = int(os.environ.get("SLURM_CPUS_PER_TASK", "0"))
    physical = {}
    for c in sorted(os.sched_getaffinity(0)):
        siblings = (
            Path(f"/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list")
            .read_text()
            .strip()
        )
        physical.setdefault(siblings, c)
    if expected and len(physical) != expected:
        raise RuntimeError(f"Saw {len(physical)} cores, requested {expected}")
    with (HERE / "selected.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 400 or len({r["name"] for r in rows}) != 400:
        raise ValueError("Incomplete competition manifest")
    builds = {}
    for binary, _ in ARMS.values():
        path = HERE / binary
        builds[binary] = dict(
            version=subprocess.check_output([str(path), "--version"], text=True),
            sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        )
    (out / "metadata.json").write_text(
        json.dumps(
            dict(
                host=socket.gethostname(),
                job=os.environ.get("SLURM_JOB_ID"),
                builds=builds,
                arms=ARMS,
                original_revisions=(HERE / "revisions").read_text(),
                cores=list(physical.values()),
                limit=LIMIT,
                address_limit=AS_BYTES,
            ),
            indent=2,
        )
    )
    shutil.copyfile(HERE / "selected.csv", out / "selected.csv")
    for file in ("bench.py", "deadlines.py", "inputs.py", "run.slurm"):
        shutil.copyfile(HERE / file, out / file)
    stage(rows, out / "cnf")
    try:
        dispatch(out, rows, list(physical.values()), LIMIT)
        summarize(out, rows)
    finally:
        shutil.rmtree(out / "cnf")


if __name__ == "__main__":
    dest = Path(sys.argv[-1]).resolve(strict=True)
    if sys.argv[1] == "summary":
        with (dest / "selected.csv").open() as f:
            summarize(dest, list(csv.DictReader(f)))
    else:
        main(dest)
