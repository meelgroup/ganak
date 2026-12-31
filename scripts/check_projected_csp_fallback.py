#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Exercise the quick trial, shared work limit and final CSP fallback."""
from fractions import Fraction
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def instance(n, visible, weighted):
    # A cycle with four colours cannot enter the colour-orbit search
    # (degree 2 and n > 24). Each visible low bit leaves two choices.
    # Choose those colours left to right avoiding the previous one, then
    # colour the hidden tail. Its last vertex has at most two exclusions.
    rows = [[(2*v+b+1)*(-1 if c & (1 << b) else 1)
             for v in (u, (u+1) % n) for b in range(2)]
            for u in range(n) for c in range(4)]
    lines = [f"p cnf {2*n} {len(rows)}", "c t "+("pwmc" if weighted else "pmc"),
             "c p show "+" ".join(str(2*i+1) for i in range(visible))+" 0"]
    if weighted:
        lines.extend(["c p weight 1 1/2 0", "c p weight -1 1/3 0"])
    lines += [" ".join(map(str, row))+" 0" for row in rows]
    return "\n".join(lines)+"\n"


def skewed():
    # 31 two-bit domains each restricted to {0, 1}. The first 16 form
    # an implication chain ending at the only shown domain. The other
    # links forbid (2, 2), so they make the incidence a cycle without
    # restricting either value. Both constant assignments work.
    n = 31
    rows = [[-2*(i+1)] for i in range(n)]

    def forbid(i, a, j, b):
        rows.append([(2*v+k+1)*(-1 if c & (1 << k) else 1)
                     for v, c in ((i, a), (j, b)) for k in range(2)])

    for i in range(16):
        forbid(i, 1, i+1 if i < 15 else n-1, 0)
    for i in range(16, n-1):
        forbid(i, 2, i+1, 2)
    forbid(0, 2, 16, 2)
    lines = [f"p cnf {2*n} {len(rows)}", "c t pmc", f"c p show {2*n-1} {2*n} 0"]
    lines += [" ".join(map(str, row))+" 0" for row in rows]
    return "\n".join(lines)+"\n"


def main():
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp)/"cycle.cnf"

        def run(weighted, visible, *extra, n=36, isolate=True, formula=None):
            path.write_text(formula or instance(n, visible, weighted))
            # The guarded counter would answer these projections first.
            cmd = [sys.argv[1], "--mode", str(int(weighted)), "--seed", "0", "--guarded", "0",
                   "--threads", "1", "--prob", "0", "--verb", "2"]
            if isolate:
                cmd += ["--arjun", "0", "--thresholdwork", "0", "--hammingwork", "0",
                        "--circuitwork", "1", "--coveragework", "0", "--witnesswork", "0",
                        "--exclusionwork", "0"]
            cmd += [*extra, str(path)]
            out = subprocess.check_output(cmd, text=True)
            match = re.search(r"^c s exact arb (?:int|frac) (\S+)", out, re.M)
            expected = (1 << visible) * (Fraction(5, 12) if weighted else 1)
            if not match or Fraction(match[1]) != expected:
                raise AssertionError((expected, out))
            return [line for line in out.splitlines() if "[projected CSP]" in line]

        # The all-zero prefix branches on all 14 free domains, whereas
        # any 1 in the chain immediately fixes the shown value. At node
        # 32,768 the old forecast discarded this small skewed tree.
        lines = run(False, 1, "--finitework", "0", formula=skewed())
        if (len(lines) != 1 or "CSP] nodes 65567" not in lines[0]
                or int(lines[0].split()[-1]) >= 100_000_000):
            raise AssertionError(lines)
        lines = run(False, 13)
        if len(lines) != 2 or "declined work limit" not in lines[0] or "CSP] nodes" not in lines[1]:
            raise AssertionError(lines)
        charges = [int(line.split()[-1]) for line in lines]
        if not 100_000_000 <= charges[0] <= 100_000_256 or charges[1] <= charges[0]:
            raise AssertionError(lines)
        # One unit above the quick allowance must leave just one for
        # the second attempt. An exhausted search never returns an answer.
        lines = run(False, 13, "--projcspwork", "100000001")
        if len(lines) != 2 or not lines[1].endswith("work 1") or "declined" not in lines[1]:
            raise AssertionError(lines)
        # Turning off priced counting bypasses the initial attempt.
        lines = run(True, 5, "--pricedwork", "0")
        if len(lines) != 1 or "CSP] nodes" not in lines[0]:
            raise AssertionError(lines)
        if run(False, 5, "--projcspwork", "0"):
            raise AssertionError("disabled CSP route ran")
        # On larger images, finish the trial but skip the long retry.
        # A direct fallback with no trial still samples at 32,768 nodes.
        for n, visible, extra in [(60, 20, []), (100, 21, []), (200, 23, []),
                                  (60, 20, ["--circuitwork", "0"])]:
            lines = run(False, visible, *extra, n=n, isolate=False)
            if len(lines) != 1:
                raise AssertionError((n, visible, extra, lines))
            used = int(lines[0].split()[-1])
            if extra:
                if "declined path estimate nodes 32768" not in lines[0] or not 0 < used <= 16_000_000:
                    raise AssertionError(lines)
            elif "retry skipped by path estimate" not in lines[0] or not 100_000_000 <= used <= 100_000_256:
                raise AssertionError(lines)
        print("Projected CSP fallback, path estimate and shared budget checked")


if __name__ == "__main__":
    main()
