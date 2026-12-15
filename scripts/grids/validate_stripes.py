from validate_grids import *


def main():
    start = time.monotonic()
    passed = 0
    transfer = 0
    for _ in range(160):
        n = 4
        a = parts([2, 2])
        b = parts([2, 2])
        v = make_cells(n)
        C = clause_sets(
            v, a, b, rng.choice(["minimal", "dense", "complete", "compact"])
        )
        clues = []
        for i in range(rng.randrange(2, 12)):
            r, c = rng.randrange(4), rng.randrange(4)
            k = rng.randrange(n)
            yes = bool(rng.getrandbits(1))
            clues.append((r, c, k, yes))
            C.append([v[r][c][k] * (1 if yes else -1)])
        emit(n, C)
        mc = grids.recognize(TMP)
        transfer += grids.command(mc)[0] == "stripes"
        exact = brute(n, a, b, clues)
        answer = solve()
        assert exact == answer, (clues, answer, exact)
        passed += 1
    assert kernel(("stripes", "2", "3")) == kernel(("stripes", "3", "2")) == 28200960
    TMP.unlink(missing_ok=True)
    print(
        json.dumps(
            dict(
                small=passed,
                multiband=transfer,
                unconditioned_six=2,
                seconds=time.monotonic() - start,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
