#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Brute-force projected schedules, including near misses of the proof."""
import argparse
import itertools
from pathlib import Path
import random
import tempfile
from fuzz_guarded import pad, run


def generate(tables, width, defect):
    """Small programs with bitwise operators and carry propagation."""
    clauses = []
    used = 0

    def fresh():
        nonlocal used
        used += 1
        return used

    def word(n):
        return [fresh() for _ in range(n)]

    def forbid(bits, value):
        return [-v if value >> i & 1 else v for i, v in enumerate(bits)]

    def disjunction(*bits):
        out = fresh()
        clauses.append([-out, *bits])
        clauses.extend([out, -b] for b in bits)
        return out

    def differs(left, right):
        d = word(len(left))
        for a, b, x in zip(left, right, d):
            clauses.extend([[-a, -b, -x], [a, b, -x], [-a, b, x], [a, -b, x]])
        return disjunction(*d)

    def link(guard, left, right):
        v = fresh()
        clauses.append([guard, v])
        # Break just one guarded equality, without changing any of the
        # unconditional gates. The checker must reject this case too.
        if defect == 2 and left is outputs[0]:
            clauses.append([-v, -x[0]])
        for a, b in zip(left, right):
            if a is None:
                clauses.append([-v, -b])
            elif b is None:
                clauses.append([-v, -a])
            else:
                clauses.extend([[-v, a, -b], [-v, -a, b]])

    n = 2 + len(tables)
    bits = (n-1).bit_length()
    slots = [word(bits) for _ in range(n)]
    selectors = [word(bits) for _ in range(2*len(tables) - int(tables[-1] == 17))]
    for record in slots + selectors:
        for v in range(n, 1 << bits):
            clauses.append(forbid(record, v))
    shown = list(range(1, used + 1))
    inputs = [word(width) for _ in selectors]
    x = word(width)
    if defect == 1:
        # Invalidate the assumption that all latent inputs are possible.
        clauses.append(x)
    outputs = [[None] * width, x]
    for i, table in enumerate(tables):
        if table == 17:  # unary complement
            outputs.append([-bit for bit in inputs[2*i]])
            continue
        out = word(width)
        outputs.append(out)
        carry = []
        for a, b, z in zip(*inputs[2*i:2*i+2], out):
            args = [a, b] + carry
            carry = [fresh()] if table == 16 else []
            for u in range(1 << len(args)):
                total = u.bit_count()
                value = (total & 1) if carry else (table >> u & 1)
                clauses.append(forbid(args, u) + [z if value else -z])
                if carry:
                    clauses.append(forbid(args, u) + [carry[0] if total > 1 else -carry[0]])

    for i, slot in enumerate(slots):
        for other in slots[:i]:
            for v in range(n):
                clauses.append(forbid(slot, v) + forbid(other, v))
        link(disjunction(*forbid(slot, n-1)), outputs[i], [-v for v in x])
    for i, sel in enumerate(selectors):
        owner = slots[2+i//2]
        for a in range(n):
            for b in range(a+1):
                clauses.append(forbid(sel, a) + forbid(owner, b))
        for j, slot in enumerate(slots):
            link(differs(sel, slot), inputs[i], outputs[j])
        for j, other in enumerate(selectors[:i]):
            link(differs(sel, other), inputs[i], inputs[j])
    return used, shown, clauses


def brute(tables, width, defect):
    # Enumerate ordered slots and concrete operands, then try every x.
    mask = (1 << width) - 1
    count = 0
    n = 2 + len(tables)
    owners = [i for i in range(2, n) for _ in range(1 if tables[i-2] == 17 else 2)]
    for order in itertools.permutations(range(n)):
        domain = [range(order.index(i)) for i in owners]
        for choices in itertools.product(*domain):
            for x in range(int(defect == 1), 1 << width):
                if defect == 2 and order[-1] == 0 and x & 1:
                    continue
                values = []
                for i in order:
                    if i < 2:
                        values.append(x if i else 0)
                    else:
                        table = tables[i-2]
                        if table == 17:
                            values.append(values[choices[2*i-4]] ^ mask)
                            continue
                        a, b = [values[j] for j in choices[2*i-4:2*i-2]]
                        if table == 16:
                            values.append((a+b) & mask)
                            continue
                        y = 0
                        for bit in range(width):
                            u = ((a >> bit) & 1) + 2 * ((b >> bit) & 1)
                            y |= ((table >> u) & 1) << bit
                        values.append(y)
                if values[-1] == (x ^ mask):
                    count += 1
                    break
    return count


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary')
    parser.add_argument('--seed', type=int, default=214)
    parser.add_argument('--cases', type=int, default=100)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / 'schedule.cnf'
        for i in range(args.cases):
            tables = [16 if i % 3 == 0 else rng.randrange(16),
                      17 if i % 5 == 0 else rng.randrange(17)]
            if i % 17 == 0:
                tables.insert(1, rng.randrange(17))
            width = 3 if len(tables) > 2 else rng.randint(3, 5)
            spec = (tables, width, [0, 0, 1, 2][i % 4])
            problem = generate(*spec)
            expected = brute(*spec)
            if i % 3 == 0:
                free = rng.choice([0, 1, 2, 65, 193])
                problem = pad(problem, free, rng.randrange(1, 30))
                expected <<= free
            for td in [0, 1]:
                got = run(args.binary, rng, path, *problem, td,
                          marker='[guarded] words' if spec[-1] else '[guarded] schedule')
                if got != expected:
                    raise AssertionError((i, got, expected, spec, path.read_text()))
    print(f'{args.cases} schedules or restricted variants, both orders, all counts correct')
