import json
import subprocess
import time

from validate_grids import *


def main():
    start = time.monotonic()
    total = 0
    direct = 0
    for _ in range(140):
        n = 4
        a = parts([2, 2])
        b = parts([2, 2])
        v = make_cells(n)
        C = clause_sets(
            v, a, b, rng.choice(["minimal", "dense", "complete", "compact"])
        )
        cells = (
            list(it.product(a[0], range(n)))
            if rng.getrandbits(1)
            else list(it.product(range(n), b[0]))
        )
        clues = []
        for i in range(rng.randrange(2, 9)):
            r, c = rng.choice(cells)
            k = rng.randrange(n)
            yes = bool(rng.getrandbits(1))
            clues.append((r, c, k, yes))
            C.append([v[r][c][k] * (1 if yes else -1)])
        emit(n, C)
        mc = grids.recognize(TMP)
        direct += bool(mc["oriented_command"])
        exact = brute(n, a, b, clues)
        answer = solve()
        assert exact == answer, (clues, answer, exact)
        total += 1
    # Controlled non-clique 9x9 case. In the first band, a symbol fixed
    # in column 0 of row 0 is uniformly distributed among the six cells
    # outside that stack in row 1 by column/stack permutations.
    v = make_cells(9)
    a = parts([3, 3, 3])
    b = parts([3, 3, 3])
    cells = [(a[0][0], b[0][0]), (a[0][1], b[1][0])]
    C = clause_sets(v, a, b, "compact") + [[v[r][c][0]] for r, c in cells]
    emit(9, C)
    cmd = grids.command(grids.recognize(TMP))
    assert cmd[0] == "oriented"
    p = subprocess.run(
        [ROOT / cmd[0], *cmd[1:]], text=True, capture_output=True, check=True
    )
    data = dict(t.split() for t in p.stdout.splitlines())
    assert (
        int(data["count"]) * 9 * 6 == int(data["blank_count"]) == 6670903752021072936960
    )
    TMP.unlink(missing_ok=True)
    print(
        json.dumps(
            dict(
                small=total,
                oriented_small=direct,
                fixture=cmd,
                receipt=data,
                seconds=time.monotonic() - start,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
