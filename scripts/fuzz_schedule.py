#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Brute-force schedules, including near misses of the uniqueness proof."""
import argparse
import itertools
from pathlib import Path
import random
import tempfile
from fuzz_guarded import pad, run, write_cnf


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

    def link(guard, left, right, broken=False, extra=False):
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
            pairs = list(zip(left, right))
            if width == 4:
                # Duplicate comparisons on the first two lanes to make
                # a wide data OR distinguishable from short control ORs.
                pairs += pairs[:2]
            for j, (a, b) in enumerate(pairs):
                if type(a) is bool and type(b) is bool:
                    if a != b:
                        clauses.append([guard])
                        return
                    continue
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
                    if condensed and j < width and key in parity:
                        d = sign * parity[key]
                    else:
                        d = fresh()
                        parity[key] = sign*d
                        clauses.extend([[-a, -b, -d], [a, b, -d], [-a, b, d], [a, -b, d]])
                    errors.append(d)
            if broken:
                errors.append(x[0])
            if extra:
                # This self-link is impossible by strict precedence.
                # Its private wire is free, even though its OR is defined.
                errors.append(fresh())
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
        for bit in x[1:-1] if target == 'low-slice' else x[1:]:
            result.append(-disjunction(-result[-1], bit))
        if target == 'low-slice':
            result.append(False)
        return result

    n = 2 + len(tables)
    bits = (n-1).bit_length()
    slots = [word(bits) for _ in range(n)]
    selectors = [word(bits) for _ in range(2*len(tables) - int(tables[-1] == 17))]
    for record in slots + selectors:
        for v in range(n, 1 << bits):
            clauses.append(forbid(record, v))
    shown = list(range(1, used + 1))
    if defect == 4:
        # A local variable is free when the zero source has an odd slot.
        clauses.append([slots[0][0], fresh()])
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
        elif defect == 5:
            # p is forced by the four clauses. Eliminating it leaves
            # h free, even though h occurred in the original residual.
            h, p = fresh(), fresh()
            clauses.extend([[a, b, p] for a in [x[0], -x[0]] for b in [h, -h]])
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
            lanes = list(zip(*inputs[2*i:2*i+2], out))
            if defect == 7 and not symbolic and i == 1:
                lanes.reverse()  # only this peer's second carry chain
            for a, b, z in lanes:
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
            link(guard, wires[i], wires[j], defect == 2 and i == 0,
                 defect == 6 and i == n and j == 2)
    return used, shown, clauses


def desired(x, target, mask):
    if target == 'complement':
        return x ^ mask
    if target == 'shift':
        return x >> 1
    if target == 'low-slice':
        mask >>= 1
    return (x - 1) & ~x & mask


def brute(tables, width, defect, samples, target, ordinary=False):
    # Enumerate every permutation and every choice of operand positions.
    # Run concrete inputs side by side in one Python integer. One zero
    # separator bit per word absorbs overflow. No inferred transitions,
    # decision diagrams, canonical functions or moment tables are used.
    mask = (1 << width) - 1
    stride = width + 1
    inputs = list(range(1 << width))
    expected = [desired(x, target, mask) for x in inputs]
    xs = inputs + [x for x, _ in samples]
    ys = expected + [y for _, y in samples]

    def pack(values):
        return sum(x << (stride*i) for i, x in enumerate(values))

    word = pack(xs)
    answer = pack(ys)
    ones = pack([1] * len(xs))
    data = ones * mask
    symbolic = pack([1] * len(inputs))
    fixed = ones ^ symbolic
    odd = word & symbolic

    def execute(table, a, b):
        if table == 17:
            return a ^ data
        if table == 16:
            return (a+b) & data
        y = 0
        for u, bits in enumerate([~a & ~b, a & ~b, ~a & b, a & b]):
            if table >> u & 1:
                y |= bits
        return y & data

    def backwards(bits):
        return int(f'{bits:0{width}b}'[::-1], 2)

    def visit(i):
        if i == n:
            different = values[-1] ^ answer
            # Collapse each word's disagreement to its low bit.
            shift = 1
            while shift < width:
                different |= different >> shift
                shift *= 2
            if different & fixed:
                return 0
            ok = symbolic & ~different
            if defect == 1:
                ok &= ~1
            if defect == 2 and order[-1] == 0:
                ok &= ~odd
            if not ordinary:
                return int(bool(ok))
            count = ok.bit_count()
            if defect == 3:
                count += (ok & odd).bit_count()
            if (defect == 4 and order.index(0) % 2) or defect in (5, 6):
                count *= 2
            return count

        op = order[i]
        if op < 2:
            values[i] = word if op else 0
            return visit(i+1)
        table = tables[op-2]
        total = 0
        for j in range(i):
            for k in range(1 if table == 17 else i):
                a, b = values[j], values[k]
                value = execute(table, a, b)
                if defect == 7 and op == 3:
                    # Re-evaluate the single concrete example MSB first.
                    pos = stride * len(inputs)
                    carried = backwards(a >> pos) + backwards(b >> pos)
                    value = (value & ((1 << pos)-1)) | (backwards(carried & mask) << pos)
                values[i] = value
                total += visit(i+1)
        return total

    n = 2 + len(tables)
    values = [0] * n
    count = 0
    for order in itertools.permutations(range(n)):
        count += visit(0)
    return count


# Defect 3 leaves a wire undetermined in the base formula. Defect 6
# does so only in a dormant test. Both must fail unique extension.
DECLINE = {1: 'restricted-inputs', 2: 'link-mismatch', 3: 'unforced-wire',
           4: 'nonunique-local', 5: 'unrepresented-wire', 6: 'unforced-wire',
           7: 'peer-bit-order'}


def ordinary_case(i, rng):
    phase = i % 24
    if phase == 9:
        # The symbolic goal affects 3..0 lanes but the adder affects
        # 4..1. Only the adder is available in both components.
        return [16, 8], 4, 0, [(1, 0)], 'low-slice'
    if 1 <= phase <= 7:
        # Keep fallbacks small so Ganak can count them without the route.
        if phase == 7:
            return [16, 16], 4, phase, [(1, 0)], 'low'
        target = 'shift' if phase == 1 else 'complement'
        return [16, rng.choice([8, 14, 6])], 4, phase, [], target
    tables = [16, rng.choice([8, 14, 6])]
    if phase == 0 or phase % 3:
        if phase == 0:
            tables.append(rng.choice([8, 14, 6]))
        tables.append(17 if phase % 2 == 0 else rng.choice([8, 14, 6]))
    width = [4, 8][(i//2 + i//24) % 2]
    target = ['shift', 'low', 'complement'][i % 3]
    samples = []
    for _ in range((i+1) % 3):
        x = rng.randrange(1 << width)
        y = desired(x, target, (1 << width)-1)
        if i % 4 == 0:
            y ^= 1  # fixed constraint that cannot witness the goal
        samples.append((x, y))
    return tables, width, 0, samples, target


def write_fixtures(directory):
    for ordinary, name, seed in [(False, 'projected', 195), (True, 'ordinary', 214)]:
        path = directory / f'guarded_schedule_{name}.cnf'
        spec = ([16, 8], 4, 0, [], 'shift' if ordinary else 'complement', ordinary)
        write_cnf(random.Random(seed), path, *generate(*spec), ordinary)
        checks = (
            f'c c Generated by scripts/fuzz_schedule.py --write-fixtures (seed {seed})\n'
            'c c RUN: %solver --prob 0 %s | %OutputCheck %s\n'
            'c c RUN: %solver --prob 0 --td 0 --guardedreverse 1 %s | %OutputCheck %s\n'
            r'c c CHECK: ^c o \[guarded\] schedule 4 width 4' + '\n'
            f'c c CHECK: ^c s exact arb int {brute(*spec)}$\n'
        )
        path.write_text(checks + path.read_text())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', nargs='?')
    parser.add_argument('--write-fixtures', action='store_true')
    parser.add_argument('--seed', type=int, default=214)
    parser.add_argument('--cases', type=int, default=100)
    parser.add_argument('--ordinary', action='store_true')
    args = parser.parse_args()
    if args.write_fixtures:
        write_fixtures(Path(__file__).resolve().parents[1] / 'tests' / 'cnf-files')
        raise SystemExit
    if not args.binary:
        parser.error('binary is required')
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
                tables, width, defect, samples, target = ordinary_case(i, rng)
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
            condensed = args.ordinary and (17 in tables or (i % 2 and defect != 6))
            problem = generate(*spec, condensed=condensed)
            expected = brute(*spec)
            if i % 3 == 0:
                free = rng.choice([0, 1, 2, 65, 193])
                problem = pad(problem, free, 0 if args.ordinary else rng.randrange(1, 30))
                expected <<= free
            for reverse in [0, 1]:
                marker = '[guarded] words' if defect else '[guarded] schedule'
                if args.ordinary and defect:
                    marker = '[guarded] declined: decline reason=' + DECLINE[defect] + ' '
                got = run(args.binary, rng, path, *problem, reverse, marker, args.ordinary)
                if got != expected:
                    raise AssertionError((i, got, expected, spec, path.read_text()))
    print(f'{args.cases} schedules or restricted variants, both orders, all counts correct')
