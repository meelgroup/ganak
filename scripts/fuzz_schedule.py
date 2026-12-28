#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Brute-force schedules, including near misses of the uniqueness proof."""
import argparse
import itertools
from pathlib import Path
import random
import tempfile
from fuzz_guarded import pad, run


def generate(tables, width, defect, samples, target, ordinary=False, condensed=False):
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

    parity = {}

    def link(guard, left, right, broken=False):
        # Constant outputs can make a particular final slot impossible
        # or discharge the guard altogether.
        if all(type(bit) is bool for bit in left + right):
            if left != right:
                clauses.append([guard])
            return
        if ordinary:
            # Give every comparator a unique extension, even when its
            # guard is false. Use complete definitions for every wire.
            errors = []
            for a, b in zip(left, right):
                if type(a) is bool:
                    a, b = b, a
                if type(b) is bool:
                    errors.append(-a if b else a)
                elif a == -b:
                    clauses.append([guard])
                    return
                elif a != b:
                    key = tuple(sorted([abs(a), abs(b)]))
                    sign = -1 if a*b < 0 else 1
                    if condensed and key in parity:
                        d = sign * parity[key]
                    else:
                        d = fresh()
                        parity[key] = sign*d
                        clauses.extend([[-a, -b, -d], [a, b, -d], [-a, b, d], [a, -b, d]])
                    errors.append(d)
            clauses.append([guard, -disjunction(*errors)])
            return
        v = fresh()
        clauses.append([guard, v])
        if broken:
            clauses.append([-v, -x[0]])
        for a, b in zip(left, right):
            if type(a) is bool and type(b) is bool:
                if a != b:
                    clauses.append([-v])
                continue
            if type(a) is bool:
                a, b = b, a
            if type(b) is bool:
                clauses.append([-v, a if b else -a])
            else:
                clauses.extend([[-v, a, -b], [-v, -a, b]])

    def constant(value):
        return [bool(value >> bit & 1) for bit in range(width)]

    def goal(x):
        if target == 'complement':
            return [-v for v in x]
        if target == 'shift':
            return x[1:] + [False]
        # Bit i is one iff none of the first i+1 bits are set.
        result = [-x[0]]
        for bit in x[1:]:
            result.append(-disjunction(-result[-1], bit))
        return result

    n = 2 + len(tables)
    bits = (n-1).bit_length()
    slots = [word(bits) for _ in range(n)]
    selectors = [word(bits) for _ in range(2*len(tables) - int(tables[-1] == 17))]
    for record in slots + selectors:
        for v in range(n, 1 << bits):
            clauses.append(forbid(record, v))
    shown = list(range(1, used + 1))
    links = []
    for i, slot in enumerate(slots):
        for other in slots[:i]:
            for v in range(n):
                clauses.append(forbid(slot, v) + forbid(other, v))
        links.append((disjunction(*forbid(slot, n-1)), i, -1))
    for i, sel in enumerate(selectors):
        owner = slots[2+i//2]
        for a in range(n):
            for b in range(a+1):
                clauses.append(forbid(sel, a) + forbid(owner, b))
        for j, slot in enumerate(slots):
            if condensed and owner == slot:
                continue  # strict precedence already excludes equality
            links.append((differs(sel, slot), n+i, j))
        for j, other in enumerate(selectors[:i]):
            links.append((differs(sel, other), n+i, n+j))
    for example in [None, *samples]:
        symbolic = example is None
        inputs = [word(width) for _ in selectors]
        x = word(width) if symbolic else constant(example[0])
        if defect == 3:
            clauses.append([x[0], fresh()])
        elif symbolic and condensed:
            # Whichever value the input takes, both wires are true.
            # The order in which the implications fire depends on x.
            p, q = fresh(), fresh()
            clauses.extend([[x[0], p], [-x[0], q], [x[0], -p, q], [-x[0], -q, p]])
        if defect == 1:
            # Invalidate the assumption that all latent inputs are possible.
            clauses.append(x)
        outputs = [constant(0), x]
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

        wires = outputs + inputs + [goal(x) if symbolic else constant(example[1])]
        for guard, i, j in links:
            link(guard, wires[i], wires[j], defect == 2 and i == 0)
    return used, shown, clauses


def desired(x, target, mask):
    if target == 'complement':
        return x ^ mask
    if target == 'shift':
        return x >> 1
    return (x - 1) & ~x & mask


def brute(tables, width, defect, samples, target, ordinary=False):
    # Enumerate permutations and concrete operand positions directly.
    # Python integers evaluate whole words. No inferred transitions,
    # decision diagrams, canonical functions or moment tables are used.
    mask = (1 << width) - 1

    def execute(order, choices, x):
        values = []
        for i in order:
            if i < 2:
                values.append(x if i else 0)
                continue
            table = tables[i-2]
            a = values[choices[2*i-4]]
            if table == 17:
                values.append(a ^ mask)
                continue
            b = values[choices[2*i-3]]
            if table == 16:
                values.append((a+b) & mask)
                continue
            y = 0
            for u, bits in enumerate([~a & ~b, a & ~b, ~a & b, a & b]):
                if table >> u & 1:
                    y |= bits
            values.append(y & mask)
        return values[-1]

    count = 0
    n = 2 + len(tables)
    owners = [i for i in range(2, n) for _ in range(1 if tables[i-2] == 17 else 2)]
    for order in itertools.permutations(range(n)):
        domain = [range(order.index(i)) for i in owners]
        for choices in itertools.product(*domain):
            if any(execute(order, choices, x) != y for x, y in samples):
                continue
            for x in range(int(defect == 1), 1 << width):
                if defect == 2 and order[-1] == 0 and x & 1:
                    continue
                if execute(order, choices, x) == desired(x, target, mask):
                    count += 1 + int(defect == 3 and x & 1)
                    if not ordinary:
                        break
    return count


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary')
    parser.add_argument('--seed', type=int, default=214)
    parser.add_argument('--cases', type=int, default=100)
    parser.add_argument('--ordinary', action='store_true')
    args = parser.parse_args()
    rng = random.Random(args.seed)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / 'schedule.cnf'
        for i in range(args.cases):
            # Include an adder so carry propagation exposes lane order.
            tables = [16, 17 if i % 5 == 0 else rng.randrange(17)]
            width = rng.choice([4, 8])
            target = rng.choice(['complement', 'shift', 'low'])
            samples = []
            if args.ordinary:
                tables = [16, rng.choice([8, 14, 6])]
                width = 8
                target = rng.choice(['complement', 'low'])
                # Add a wire whose value can vary when x is odd. The
                # schedule route must refuse this nonunique extension.
                defect = 3 if i % 31 == 0 else 0
                if not defect:
                    for _ in range(i % 3):
                        x = rng.randrange(1 << width)
                        samples.append((x, desired(x, target, (1 << width)-1)))
            else:
                if i % 17 == 1:
                    tables.insert(1, rng.randrange(17))
                defect = [0, 0, 1, 2][i % 4]
                if not defect and i % 3:
                    for _ in range(1 + i % 2):
                        x = rng.randrange(1 << width)
                        y = desired(x, target, (1 << width)-1)
                        if i % 7 == 0:
                            y ^= 1
                        samples.append((x, y))
            spec = (tables, width, defect, samples, target, args.ordinary)
            problem = generate(*spec, condensed=args.ordinary and i % 2 == 1)
            expected = brute(*spec)
            if i % 3 == 0:
                free = rng.choice([0, 1, 2, 65, 193])
                problem = pad(problem, free, 0 if args.ordinary else rng.randrange(1, 30))
                expected <<= free
            for reverse in [0, 1]:
                marker = '[guarded] words' if defect else '[guarded] schedule'
                if defect == 3:
                    marker = '[guarded] decline'
                got = run(args.binary, rng, path, *problem, reverse, marker, args.ordinary)
                if got != expected:
                    raise AssertionError((i, got, expected, spec, path.read_text()))
    print(f'{args.cases} schedules or restricted variants, both orders, all counts correct')
