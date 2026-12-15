"""Generate rigorous lower and upper bounds on a pinned Boolean-lattice task."""

import argparse
import collections
import hashlib
import json
import pathlib
import subprocess
import time

import poset


def write_dimacs(path, n, clauses):
    with path.open("w") as f:
        print("p cnf", n, len(clauses), file=f)
        for c in clauses:
            print(*c, 0, file=f)


ROOT = pathlib.Path(__file__).resolve().parent


def run(path, folder, seconds, order, depth, cache_bits):
    started = time.monotonic()
    if seconds <= 0 or not 0 <= order <= 6 or not 0 <= cache_bits <= 23 or depth < 0:
        raise ValueError("invalid limits")
    folder = folder.resolve()
    folder.mkdir()
    parsed = poset.parse(path)
    if parsed["unsat"] or not parsed["free"]:
        raise ValueError("requires nontrivial interval")
    d = parsed["d"]
    free = set(parsed["free"])
    sizes = collections.Counter(x.bit_count() for x in free)
    center = max(sizes, key=sizes.get)
    cols = []
    for j in range(d):
        v = 1 << j
        pairs = [(x, x | v) for x in sorted(free) if not x & v and x | v in free]
        cols.append((len(pairs), j, pairs))
    n, k, pairs = min(cols)
    left = sorted(x for x in free if not x & (1 << k))
    right = sorted(free - set(left))
    summary = dict(
        input=path.name,
        sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        level_counts=dict(sizes),
        split_coordinate=k,
        selection="minimum crossing cover edges, break ties by coordinate",
        eligible=len(free),
        left=len(left),
        right=len(right),
        edges=n,
    )
    mapping = []
    for tag, group in [("a", left), ("b", right)]:
        label = {x: i + 1 for i, x in enumerate(group)}
        mapping.append(label)
        lines = [
            (-label[x], label[x | 1 << j])
            for x in group
            for j in range(d)
            if not x & (1 << j) and x | 1 << j in label
        ]
        write_dimacs(folder / (tag + ".cnf"), len(group), lines)
        with (folder / (tag + ".orderlog")).open("w") as log:
            if len(group) <= 10:
                (folder / (tag + ".order")).write_text(
                    " ".join(map(str, label.values()))
                )
            else:
                subprocess.run(
                    [
                        ROOT / "order_opt",
                        tag + ".cnf",
                        tag + ".order",
                        "3041",
                        "2",
                        "3",
                        "5000",
                    ],
                    stderr=log,
                    cwd=folder,
                    check=True,
                )
    (folder / "bridges").write_text(
        "".join(f"{mapping[0][x]} {mapping[1][y]}\n" for x, y in pairs)
    )
    (folder / "masks").write_text(" ".join(map(str, sorted(free))))
    summary["bounds"] = {}
    for name, args, limit in [
        (
            "rank",
            [ROOT / "antichain_bound", str(center), str(order)],
            max(5, int(seconds * 0.2)),
        ),
        ("cross", [ROOT / "cross_bounds", str(cache_bits), str(depth)], seconds),
    ]:
        with (
            (folder / "masks").open("r") as src,
            (folder / (name + ".log")).open("w") as out,
        ):
            try:
                code = subprocess.run(
                    args, cwd=folder, stdin=src, stdout=out, timeout=limit
                ).returncode
            except subprocess.TimeoutExpired:
                code = 124
        lines = [
            line
            for line in (folder / (name + ".log")).read_text().splitlines(keepends=True)
            if line.startswith("k ") and line.endswith("\n")
        ]
        entry = dict(code=code, wall_limit_s=limit)
        if lines:
            fields = lines[-1].split()
            entry.update(dict(zip(fields[::2], fields[1::2])))
        summary["bounds"][name] = entry
        print(name, entry, flush=True)
    lo = max(int(row.get("lower", 0)) for row in summary["bounds"].values())
    hi = int(summary["bounds"]["cross"].get("upper", 1 << len(free)))
    if lo > hi:
        raise ValueError("inconsistent completed bounds")
    summary.update(lower=str(lo), upper=str(hi), elapsed=time.monotonic() - started)
    (folder / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(lo, hi)


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("cnf", type=pathlib.Path)
    a.add_argument("output", type=pathlib.Path)
    a.add_argument("--seconds", type=int, default=300)
    a.add_argument("--order", type=int, default=4)
    a.add_argument("--depth", type=int, default=6)
    a.add_argument("--cache-bits", type=int, default=22)
    cfg = a.parse_args()
    run(cfg.cnf, cfg.output, cfg.seconds, cfg.order, cfg.depth, cfg.cache_bits)
