#!/usr/bin/env python3
"""Split a small union-closed family by one coordinate and group compatible halves."""

import collections
import random
from functools import lru_cache


def members(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask ^= b


def closed(mask):
    xs = list(members(mask))
    return all(mask >> (a | b) & 1 for i, a in enumerate(xs) for b in xs[i + 1 :])


@lru_cache(None)
def families(n):
    return tuple(m for m in range(1 << (1 << n)) if closed(m))


def maximal_naive(n, upper):
    xs = tuple(members(upper))
    return sum(1 << a for a in range(1 << n) if all(upper >> (a | b) & 1 for b in xs))


@lru_cache(None)
def masks(n):
    return tuple(sum(1 << b for b in range(1 << n) if b & (1 << i)) for i in range(n))


def maximal_word(n, upper, closed_upper_hint=False):
    if upper & 1 and closed_upper_hint:
        return upper
    # images[a] encodes {a|b : b in upper}. Each nonzero a needs one shift.
    images = [upper] * (1 << n)
    good = 1  # a=empty always works, including when upper is empty
    hi = masks(n)
    for a in range(1, 1 << n):
        lowbit = a & -a
        i = lowbit.bit_length() - 1
        prev = images[a ^ lowbit]
        images[a] = (prev & hi[i]) | ((prev & ~hi[i]) << lowbit)
        if images[a] & ~upper == 0:
            good |= 1 << a
    return good


def match(f, yes, no):
    return f & yes == yes and not f & no


def count_split(n, yes=1, no=0):
    if not 1 <= n <= 5:
        raise ValueError("split table capacity")
    half = 1 << (n - 1)
    lm = (1 << half) - 1
    ly, ln = (yes & lm) | 1, no & lm
    uy, un = yes >> half, no >> half
    fs = families(n - 1)
    if ly & ln or uy & un:
        return 0
    hist = collections.Counter(maximal_word(n - 1, B) for B in fs if match(B, uy, un))
    lowers = [A for A in fs if match(A, ly, ln)]
    return sum(mult * sum(A & ~M == 0 for A in lowers) for M, mult in hist.items())


def run():
    rng = random.Random(92078)
    for n, expected in enumerate([1, 2, 7, 61, 2480]):
        full = [x for x in families(n) if x & 1]
        computed = count_split(n) if n else 1
        assert computed == len(full) == expected
    pinned = 0
    for n in range(1, 5):
        full = [x for x in families(n) if x & 1]
        for _ in range(250):
            yy, nn = 1, 0
            for bit in rng.sample(range(1 << n), rng.randrange(1 << n)):
                if rng.randrange(2):
                    yy |= 1 << bit
                else:
                    nn |= 1 << bit
            assert count_split(n, yy, nn) == sum(match(f, yy, nn) for f in full)
            pinned += 1
    # Word-level routine is valid even for non-closed upper masks; sample both sizes.
    word_trials = 0
    for n in range(7):
        for _ in range(500):
            upper = rng.getrandbits(1 << n)
            M = maximal_word(n, upper)
            assert M == maximal_naive(n, upper)
            assert closed(M) and M & 1
            word_trials += 1
    print(f"{pinned} pinned families and {word_trials} compatibility masks checked")


if __name__ == "__main__":
    run()
