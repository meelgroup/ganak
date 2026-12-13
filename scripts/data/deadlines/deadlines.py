"""Recompute paired coverage, including interrupted jobs, from individual task records."""

import csv
import json
import sys
from collections import Counter
from pathlib import Path


def score(out):
    with (out / "plan.csv").open() as stream:
        plan = list(csv.DictReader(stream))
    arms = list(dict.fromkeys(r["arm"] for r in plan))
    names = sorted({r["name"] for r in plan})
    if "stock" not in arms or len(arms) < 2:
        raise ValueError("Expected stock and at least one candidate")
    pairs = {(r["name"], r["arm"]) for r in plan}
    if len(plan) != len(names) * len(arms) or len(pairs) != len(plan):
        raise ValueError("Non-rectangular plan")
    by_name = {}
    for n in names:
        group = {}
        for arm in arms:
            path = out / "logs" / n / (arm + ".json")
            if not path.exists():
                continue
            r = json.loads(path.read_text())
            if (r["name"], r["arm"]) != (n, arm):
                raise ValueError(path)
            group[arm] = r
        by_name[n] = group
    bad = []
    for n, g in by_name.items():
        digests = {
            r[k] for r in g.values() for k in ("count_sha256", "reference_count_sha256") if r[k]
        }
        if len(digests) > 1 or any(
            r["status"] == "mismatch" or (r["status"] == "solved" and not r["count_sha256"])
            for r in g.values()
        ):
            bad.append(n)
    details = []
    totals = []
    for limit in [3600, 7200]:
        for arm in arms:
            if arm == "stock":
                continue
            for control in dict.fromkeys(
                ["stock", {"memo": "combined", "combined": "cap"}.get(arm, "stock")]
            ):
                counts = Counter(
                    {
                        k: 0
                        for k in "pairs control_solved candidate_solved gain loss net verified_gain verified_loss missing errors disagreement".split()
                    }
                )
                for n, g in by_name.items():
                    a, b = g.get(control), g.get(arm)
                    if (
                        not a
                        or not b
                        or any(r["status"] == "timeout" and r["wall_s"] < limit for r in (a, b))
                    ):
                        outcome = "missing"
                    elif n in bad:
                        outcome = "disagreement"
                    elif any(r["status"] not in ("solved", "timeout") for r in (a, b)):
                        outcome = "errors"
                    else:
                        x, y = [r["status"] == "solved" and r["wall_s"] <= limit for r in (a, b)]
                        counts["pairs"] += 1
                        counts["control_solved"] += int(x)
                        counts["candidate_solved"] += int(y)
                        outcome = (
                            ("gain" if y else "loss") if x != y else ("both" if x else "neither")
                        )
                        if x != y and b["reference_count_sha256"]:
                            counts["verified_" + outcome] += 1
                    counts[outcome] += 1
                    details.append(
                        dict(
                            limit=limit,
                            control=control,
                            arm=arm,
                            name=n,
                            outcome=outcome,
                            control_s=a and a["wall_s"],
                            candidate_s=b and b["wall_s"],
                            reference=bool(b and b["reference_count_sha256"]),
                        )
                    )
                counts["net"] = counts["gain"] - counts["loss"]
                totals.append(dict(limit=limit, control=control, arm=arm, **counts))
    for file, items in [("deadlines.csv", totals), ("paired.csv", details)]:
        with (out / file).open("w", newline="") as f:
            w = csv.DictWriter(
                f, fieldnames=list(dict.fromkeys(k for r in items for k in r)), restval=0
            )
            w.writeheader()
            w.writerows(items)
    for r in totals:
        print(r, flush=True)
    if bad:
        raise ValueError("Count disagreements " + str(bad))
    return totals


if __name__ == "__main__":
    score(Path(sys.argv[1]))
