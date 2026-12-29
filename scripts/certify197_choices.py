# SPDX-License-Identifier: MIT
"""Independent SW (weighted chain-of-choice) terminal rule for count 2.

The producer proposes scopes only. This module checks clause coverage, each
mutex group, a connected path of separator scopes, and every local transition.
No code or library from the counting routes is imported.
"""
from collections import defaultdict
from fractions import Fraction
from math import lcm
from itertools import combinations
from pathlib import Path
import subprocess


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


class Work:
    def __init__(self, limit):
        self.limit, self.used = limit, 0

    def charge(self, n=1):
        self.used += n
        require(self.used <= self.limit, 'SW work limit')


def condition(rows, given, work):
    """Independent unit closure; keep all variables, including free bits."""
    vals = dict(given)
    while True:
        active, units = [], []
        for row in rows:
            work.charge(1 + len(row))
            if any(vals.get(abs(x)) == (x > 0) for x in row):
                continue
            live = tuple(x for x in row if abs(x) not in vals)
            if not live:
                return None, None
            if len(live) == 1:
                units.append(live[0])
            active.append(live)
        if not units:
            return vals, active
        for x in units:
            if abs(x) in vals and vals[abs(x)] != (x > 0):
                return None, None
            vals[abs(x)] = x > 0
        rows = active


def components(vs, rows, work):
    # Incidence BFS, not the producer's union-find/recognition.
    links = defaultdict(list)
    for i, row in enumerate(rows):
        for x in row:
            links[abs(x)].append(i)
            work.charge()
    seen, seen_rows = set(), set()
    for root in sorted(vs):
        if root in seen:
            continue
        stack, part, sub = [root], set(), []
        seen.add(root)
        while stack:
            v = stack.pop()
            part.add(v)
            for i in links[v]:
                if i in seen_rows:
                    continue
                seen_rows.add(i)
                sub.append(rows[i])
                for x in rows[i]:
                    if abs(x) not in seen:
                        seen.add(abs(x))
                        stack.append(abs(x))
                    work.charge()
        yield part, sub


def bitweight(values, price, exception):
    out = 1
    for v, b in values.items():
        if v not in exception:
            out *= price[v][int(b)]
    return out


def independent(vs, rows, price, work):
    if not rows:
        out = 1
        for v in vs:
            out *= sum(price[v])
        return out
    vals, rows = condition(rows, {}, work)
    if vals is None:
        return 0
    out = bitweight(vals, price, set())
    for part, sub in components(vs - vals.keys(), rows, work):
        require(len(part) <= 20, 'SW outside component too wide')
        names = sorted(part)
        total = 0
        for m in range(1 << len(names)):
            assignment = {x: bool(m >> i & 1) for i, x in enumerate(names)}
            work.charge(1 + len(part) + sum(map(len, sub)))
            if all(any(assignment[abs(x)] == (x > 0) for x in row) for row in sub):
                total += bitweight(assignment, price, set())
        out *= total
    return out


def action(group, selected, priv, incoming, outgoing, rows, price, work):
    given = {abs(x): (x == selected) == (x > 0) for x in group}
    vals, residual = condition(rows, given, work)
    if vals is None:
        return None
    ii = {v: i for i, v in enumerate(incoming)}
    oo = {v: i for i, v in enumerate(outgoing)}
    # Preserve restrictions on input states in the plan.
    mask = sum(1 << ii[v] for v in vals if v in ii)
    want = sum(1 << ii[v] for v in vals if v in ii and vals[v])
    initial = sum(1 << oo[v] for v in vals if v in oo and vals[v])
    fixed = bitweight(vals, price, ii)
    blocks = []
    for part, sub in components((set(priv) | ii.keys() | oo.keys()) - vals.keys(), residual, work):
        ins = sorted(part & ii.keys(), key=ii.get)
        require(len(ins) <= 10, 'SW local interface too wide')
        table = []
        for m in range(1 << len(ins)):
            assign = {v: bool(m >> j & 1) for j, v in enumerate(ins)}
            unique, remain = condition(sub, assign, work)
            if unique is None:
                table.append(None)
                continue
            # Unit derivation on the fixed tuple proves uniqueness and
            # gives an extension. Do not silently use one of many models.
            require(set(unique) == part and not remain, 'SW non-functional local component')
            value = sum(1 << oo[v] for v in unique if v in oo and unique[v])
            table.append((value, bitweight(unique, price, ii)))
        blocks.append(([ii[v] for v in ins], table))
    return mask, want, initial, fixed, blocks


def verify(tokens, n, rows, shown, weights, limit, backend=None):
    require(shown == set(range(1, n + 1)), 'SW is fully visible only')
    work = Work(limit)
    tokens = iter(map(int, tokens))
    total = next(tokens)
    require(1 <= total <= n, 'bad SW layers')
    def array():
        k = next(tokens)
        require(0 <= k <= n, 'bad SW array length')
        xs = [next(tokens) for _ in range(k)]
        require(all(0 < abs(x) <= n for x in xs) and len({abs(x) for x in xs}) == k,
                'bad SW variable array')
        return xs
    layers = [(array(), array(), array(), array()) for _ in range(total)]
    require(next(tokens, None) is None, 'trailing SW tokens')
    mutex = {frozenset(row) for row in rows if len(row) == 2}
    private, boundaries, scopes, last = set(), set(), [], None
    for g, p, a, b in layers:
        require(g and all(x > 0 for x in p + a + b) and set(map(abs, g)) <= set(p), 'SW group not private')
        require(all(frozenset((-x, -y)) in mutex for x, y in combinations(g, 2)), 'SW missing mutex clause')
        require(not (set(p) & (set(a) | set(b))) and not (set(a) & set(b)), 'SW overlapping scope')
        require(not (set(p) & (private | boundaries)) and not ((set(a) | set(b)) & private), 'SW private overlap')
        if last is None:
            boundaries.update(a)
        else:
            require(a == last, 'SW interface mismatch')
        require(not (set(b) & boundaries), 'SW repeated boundary')
        boundaries.update(b)
        private.update(p)
        last = b
        scopes.append(set(p) | set(a) | set(b))
    active = private | boundaries
    outside = set(range(1, n + 1)) - active
    local_rows = [[] for _ in layers]
    extra = []
    for row in rows:
        support = {abs(x) for x in row}
        work.charge(1 + len(row) * len(layers))
        if support <= outside:
            extra.append(row)
        else:
            candidates = [i for i, scope in enumerate(scopes) if support <= scope]
            require(candidates, 'SW clause not covered by any layer')
            local_rows[candidates[0]].append(row)
    price, den = {}, 1
    for v in range(1, n + 1):
        a, b = (Fraction(weights.get(s*v, 1)) for s in (-1, 1))
        d = lcm(a.denominator, b.denominator)
        price[v] = (int(a*d), int(b*d))
        den *= d
    extra_mass = independent(outside, extra, price, work)
    if not extra_mass:
        return Fraction(0), work.used
    plans = []
    for (g, p, a, b), clauses in zip(layers, local_rows):
        plans.append([action(g, pick, p, a, b, clauses, price, work) for pick in [0] + g])
    # Fast algebraic proof for total functions and all unit prices: every
    # input state and every choice has exactly one local extension.
    unweighted = all(x == (1, 1) for x in price.values())
    total_functions = all(a is not None and not a[0] and
                          all(all(c is not None for c in table) for _, table in a[4])
                          for plan in plans for a in plan)
    if unweighted and total_functions:
        value = extra_mass * (1 << len(layers[0][2]))
        for plan in plans:
            value *= len(plan)
        return Fraction(value, den), work.used
    # Exact transfer across the checked path. Work-limited before allocations.
    require(max(max(len(a), len(b)) for _, _, a, b in layers) <= 22, 'SW transfer width')
    width = len(layers[0][2])
    if backend is not None and Path(backend).is_file():
        data = [f'{width} {len(layers)} {limit-work.used}']
        for v in layers[0][2]:
            data.append(f'{price[v][0]} {price[v][1]}')
        for (_, _, a, b), plan in zip(layers, plans):
            actions = [x for x in plan if x is not None]
            data.append(f'{len(b)} {len(actions)}')
            for mask, want, output, fixed, blocks in actions:
                data.append(f'{mask} {want} {output} {fixed} {len(blocks)}')
                for inputs, table in blocks:
                    data.append(' '.join(map(str, [len(inputs), *inputs])))
                    for e in table:
                        data.append(f'1 {e[0]} {e[1]}' if e is not None else '0 0 0')
        p = subprocess.run([str(backend)], input='\n'.join(data)+'\n', text=True, capture_output=True)
        require(p.returncode == 0, 'SW transfer declined: '+p.stderr.strip())
        answer, cost = map(int, p.stdout.split())
        require(0 <= cost <= limit-work.used and answer >= 0, 'invalid SW transfer result')
        return Fraction(answer * extra_mass, den), work.used + cost
    work.charge((1 << width) * (1 + width))
    states = {}
    for m in range(1 << width):
        states[m] = bitweight({v: bool(m >> i & 1) for i, v in enumerate(layers[0][2])}, price, set())
    for plan in plans:
        following = defaultdict(int)
        for a in plan:
            if a is None:
                continue
            mask, want, initial, fixed, blocks = a
            for m, mass in states.items():
                work.charge(1)
                if m & mask != want or mass == 0:
                    continue
                y, w = initial, fixed * mass
                for pos, table in blocks:
                    work.charge(1 + len(pos))
                    j = sum(((m >> b) & 1) << i for i, b in enumerate(pos))
                    entry = table[j]
                    if entry is None:
                        break
                    z, q = entry
                    y |= z
                    w *= q
                else:
                    following[y] += w
        states = following
    return Fraction(sum(states.values()) * extra_mass, den), work.used


def verify_choices(tokens, n, rows, shown, weights, limit, backend):
    """CW validates disjoint mutex groups, then independently counts their
    disjoint conditioned residuals. Every clause is passed to the kernel."""
    require(shown == set(range(1,n+1)), 'CW requires a fully visible CNF')
    tokens=iter(map(int,tokens)); size=next(tokens)
    require(1 <= size <= n, 'invalid CW group count')
    groups=[]; seen=set(); clauses={frozenset(r) for r in rows if len(r)==2}
    for _ in range(size):
        m=next(tokens); require(1<=m<=n, 'invalid CW group size')
        g=[next(tokens) for _ in range(m)]
        require(all(0<abs(x)<=n and abs(x) not in seen for x in g), 'CW variable repeated/out of range')
        require(len(set(map(abs,g)))==len(g), 'CW variable repeated')
        require(all(frozenset((-x,-y)) in clauses for x,y in combinations(g,2)), 'CW missing mutex clause')
        seen.update(map(abs,g)); groups.append(g)
    require(next(tokens,None) is None,'trailing CW proof tokens')
    require(backend is not None and Path(backend).is_file(), 'CW kernel is unavailable')
    den=1; data=[f'{n} {len(rows)} {size} {limit}']
    for v in range(1,n+1):
        a,b=(Fraction(weights.get(s*v,1)) for s in (-1,1)); d=lcm(a.denominator,b.denominator);den*=d
        data.append(f'{int(a*d)} {int(b*d)}')
    data.extend(' '.join(map(str,[len(row),*row])) for row in rows+groups)
    p=subprocess.run([str(backend)],input='\n'.join(data)+'\n',text=True,capture_output=True)
    require(p.returncode==0,'CW backend declined: '+p.stderr.strip())
    answer,work=map(int,p.stdout.split());require(answer>=0 and 0<=work<=limit,'invalid CW kernel result')
    return Fraction(answer,den),work
