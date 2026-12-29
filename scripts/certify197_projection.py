# SPDX-License-Identifier: MIT
"""Independent exact terminals for count 2. No Ganak code, SAT or BDD library.

P: reduce the hidden variables to local truth functions, keeping an explicit
test for each inconsistent row.  Expand conjunctions by signed indicators.
Each resulting sum-product problem has no projection left, so its variables
can be identified and summed out in any order.  Q handles positive clauses
coupled by pair exclusions. Neither rule consumes a claimed answer.
"""
from collections import defaultdict
from fractions import Fraction
from heapq import heapify, heappop, heappush
from math import lcm, prod


class Budget:
    def __init__(self, limit):
        self.used = 0
        self.limit = limit

    def __call__(self, amount=1):
        self.used += amount
        if self.used > self.limit:
            raise ValueError("projection checker work limit")


def _deletions(tokens, rows, shown, work):
    """X I P 0. Check each opposite occurrence against live clauses only."""
    occ = defaultdict(set)
    for i, row in enumerate(rows):
        for x in row:
            occ[x].add(i)
    pos = 0
    while True:
        if pos + 4 > len(tokens) or tokens[pos+2] != "0":
            raise ValueError("invalid X step or nonempty X hints")
        i, x = int(tokens[pos]) - 1, int(tokens[pos+1])
        if not (0 <= i < len(rows)) or abs(x) in shown or i not in occ[x]:
            raise ValueError("X needs a live clause and hidden pivot")
        for j in occ[-x]:
            work(len(rows[j]) + 1)
            if not any(abs(y) != abs(x) and -y in rows[i] for y in rows[j]):
                raise ValueError("unblocked X pivot")
        for y in rows[i]:
            occ[y].remove(i)
        rows[i] = None
        pos += 4
        if tokens[pos-1] == "P":
            return tokens[pos:]
        if tokens[pos-1] != "X":
            raise ValueError("expected X or P")


def _units(rows, work):
    fixed = set()
    while True:
        work(sum(1 + len(r) for r in rows))
        if any(not r for r in rows):
            return None, None
        units = {next(iter(r)) for r in rows if len(r) == 1}
        if not units:
            return rows, fixed
        opposite = {-x for x in units}
        if not opposite.isdisjoint(units):
            return None, None
        fixed.update(units)
        rows = [r - opposite for r in rows if r.isdisjoint(units)]


def _gates(n, rows, shown, work):
    # A test is a fresh Boolean output required to be true. Replacing
    # a conflicting definition by an arbitrary output is safe only when
    # its test is kept. A row permitting BOTH values is not a definition.
    hidden = {abs(x) for r in rows for x in r} - shown
    gates, tests = {}, set()

    def test(args, truth):
        nonlocal n
        n += 1
        gates[n] = (args, truth)
        tests.add(n)

    while rows:
        work(sum(1 + len(r) for r in rows))
        pending = defaultdict(list)
        rest = []
        for r in rows:
            unknown = [x for x in r if abs(x) in hidden]
            if not unknown:
                args = tuple(sorted(map(abs, r)))
                if len(args) > 12:
                    return None
                work(1 << len(args))
                bad = sum(1 << i for i, x in enumerate(args) if -x in r)
                test(args, tuple(int(k != bad) for k in range(1 << len(args))))
            elif len(unknown) == 1:
                pending[abs(unknown[0])].append(r)
            else:
                rest.append(r)
        progress = False
        for x, clauses in pending.items():
            args = tuple(sorted({abs(y) for r in clauses for y in r} - {x}))
            if len(args) > 12:
                rest.extend(clauses)
                continue
            work((1 << len(args)) * (1 + len(args) + sum(map(len, clauses))))
            truth, ok = [], []
            for k in range(1 << len(args)):
                a = {y if (k >> j) & 1 else -y for j, y in enumerate(args)}
                forced = {x in r for r in clauses if a.isdisjoint(r)}
                if not forced:
                    break
                truth.append(int(forced == {True}))
                ok.append(int(len(forced) == 1))
            else:
                if not all(ok):
                    test(args, tuple(ok))
                gates[x] = (args, tuple(truth))
                hidden.remove(x)
                progress = True
                continue
            rest.extend(clauses)
        if rest and not progress:
            return None
        rows = rest
    return gates, tests


def _terms(gates, tests, work):
    # For an output test, sum the mutually exclusive satisfying input
    # points; if fewer points fail, instead subtract them from one.
    # Only open multi-point predicates exposing at least two singleton
    # children; otherwise their table is cheaper to keep for elimination.
    singleton = {x for x, (_, t) in gates.items() if min(t.count(1), t.count(0)) == 1}
    stack = [(1, tests)]
    while stack:
        sign, goal = stack.pop()
        work(1 + len(goal))
        for x in sorted(goal):
            if abs(x) not in gates:
                continue
            args, table = gates[abs(x)]
            if abs(x) not in singleton and sum(y in singleton for y in args) < 2:
                continue
            work(len(table) * (1 + len(args)))
            rest = goal - {x}
            bit = int(x > 0)
            if 2 * table.count(bit) > len(table):
                stack.append((sign, rest))
                sign, bit = -sign, 1-bit
            for k, z in enumerate(table):
                if z == bit:
                    cube = {a if k >> j & 1 else -a for j, a in enumerate(args)}
                    if not any(-a in rest for a in cube):
                        stack.append((sign, rest | cube))
            break
        else:
            yield sign, goal


def _sum_term(gates, goal, prices, work):
    # A total function with unused output sums to one. Build just the
    # ancestor closure of this term, plus every priced / shown variable.
    factors = []
    live = {abs(x) for x in goal}
    for x in goal:
        factors.append(((abs(x),), (int(x > 0),)))
    for v in reversed(gates):
        if v in live:
            args, truth = gates[v]
            live.update(args)
            factors.append((args + (v,), tuple(k + (b << len(args)) for k, b in enumerate(truth))))
    live.update(prices)
    # Signed equivalence classes. The positive sentinel is always true.
    one = max(live, default=0) + 1
    parent = {x: x for x in live | {one}}

    def find(x):
        path = []
        while parent[abs(x)] != abs(x):
            path.append(x)
            x = parent[abs(x)] * (1 if x > 0 else -1)
        for y in path:
            parent[abs(y)] = x if y > 0 else -x
        return x

    while True:
        changed, out = False, []
        for args, table in factors:
            work((1 + len(table)) * (1 + len(args)))
            cols = list(map(find, args))
            scope = tuple(dict.fromkeys(abs(x) for x in cols if abs(x) != one))
            allowed = set()
            for k in table:
                bits = {one: 1}
                for j, x in enumerate(cols):
                    b = (k >> j & 1) ^ (x < 0)
                    if bits.setdefault(abs(x), b) != b:
                        break
                else:
                    allowed.add(sum(bits[x] << i for i, x in enumerate(scope)))
            if not allowed:
                return 0
            if len(allowed) == 1 << len(scope):
                continue
            # Identical (or opposite) columns across every allowed point
            # prove an equality. Keep the relation until re-substituted.
            mask = (1 << len(allowed)) - 1
            by_column = {mask: one, 0: -one}
            for i, x in enumerate(scope):
                col = sum(((k >> i) & 1) << j for j, k in enumerate(allowed))
                if col in by_column:
                    parent[x] = by_column[col]
                    changed = True
                else:
                    by_column[col], by_column[col ^ mask] = x, -x
            out.append((scope, allowed))
        factors = out
        if not changed:
            break

    weights = {abs(find(v)): [1, 1] for v in live}
    for v, pair in prices.items():
        x = find(v)
        for b in (0, 1):
            weights[abs(x)][b ^ (x < 0)] *= pair[b]
    answer = weights.pop(one, (1, 1))[1]
    # Bucket elimination. All remaining hidden wires have one extension
    # per input, so unlike a general projection these are ordinary sums.
    graph = {x: set() for x in weights}
    tables = {x: set() for x in weights}
    pool = {}
    serial = 0

    def insert(scope, values):
        nonlocal serial
        pool[serial] = scope, values
        for x in scope:
            tables[x].add(serial)
            graph[x].update(set(scope) - {x})
        serial += 1

    for scope, allowed in factors:
        insert(scope, [int(i in allowed) for i in range(1 << len(scope))])
    heap = [(len(adj), x) for x, adj in graph.items()]
    heapify(heap)
    while heap:
        width, x = heappop(heap)
        if x not in graph or len(graph[x]) != width:
            continue
        if width > 18:
            raise ValueError("P elimination width exceeded")
        scope = tuple(sorted(graph.pop(x)))
        pos = {v: j for j, v in enumerate((x,) + scope)}
        bucket = []
        for idx in sorted(tables.pop(x)):
            args, values = pool.pop(idx)
            for y in args:
                if y != x:
                    tables[y].remove(idx)
            bucket.append(([pos[y] for y in args], values))
        work((2 << width) * (1 + sum(1 + len(a) for a, _ in bucket)))
        result = [0] * (1 << width)
        for k in range(2 << width):
            z = weights[x][k & 1]
            for indices, values in bucket:
                j = sum(((k >> p) & 1) << i for i, p in enumerate(indices))
                z *= values[j]
                if not z:
                    break
            result[k >> 1] += z
        if not scope:
            answer *= result[0]
            continue
        insert(scope, result)
        for y in scope:
            graph[y].remove(x)
            heappush(heap, (len(graph[y]), y))
    return answer


def _projection(n, rows, order, prices, work):
    rows, fixed = _units(rows, work)
    if rows is None:
        return 0
    factor = 1
    for x in fixed:
        if abs(x) in prices:
            factor *= prices.pop(abs(x))[int(x > 0)]
    plan = _gates(n, rows, set(prices), work)
    if plan is not None:
        gates, tests = plan
        # A visible-only residual has no definitions to open. Feeding
        # its clauses straight to elimination avoids a 2^clauses expansion.
        if len(gates) == len(tests):
            return factor * _sum_term(gates, tests, prices, work)
        return factor * sum(c * _sum_term(gates, goal, prices, work)
                            for c, goal in _terms(gates, tests, work))
    # A small arbitrary nonfunctional residual: OR the hidden witnesses,
    # including a free shown price exactly once per projected assignment.
    active = {abs(x) for r in rows for x in r}
    if len(active) > 22:
        raise ValueError("P needs functional gates or small residual")
    for x in set(prices) - active:
        factor *= sum(prices.pop(x))
    inputs = [x for x in order if x in prices] + sorted(active - prices.keys())
    work((1 << len(active)) * (len(active) + sum(map(len, rows))))
    seen = set()
    for k in range(1 << len(active)):
        a = {v if k >> j & 1 else -v for j, v in enumerate(inputs)}
        if all(not r.isdisjoint(a) for r in rows):
            seen.add(k & ((1 << len(prices)) - 1))
    return factor * sum(prod(prices[v][k >> j & 1] for j, v in enumerate(inputs[:len(prices)]))
                        for k in seen)


def verify(kind, tokens, n, clauses, shown, weights, limit):
    work = Budget(limit)
    work(n + len(tokens) + sum(len(c) + 1 for c in clauses))
    rows = [set(c) for c in clauses]
    if any(abs(x) not in shown and w != 1 for x, w in weights.items()):
        raise ValueError("price on hidden variable")
    prices, scale = {}, 1
    for x in sorted(shown):
        a, b = weights.get(-x, 1), weights.get(x, 1)
        d = lcm(a.denominator, b.denominator)
        prices[x] = (int(a*d), int(b*d))
        scale *= d
    if kind == "X":
        tokens = _deletions(tokens, rows, shown, work)
        kind = "P"
    if not tokens or tokens[-1] != "0":
        raise ValueError("missing terminal zero")
    order = list(map(int, tokens[:-1]))
    if len(order) != len(set(order)):
        raise ValueError("duplicate order entry")
    if kind == "P":
        if set(order) != shown:
            raise ValueError("P must list exactly the shown variables")
        rows = [r for r in rows if r is not None and not any(-x in r for x in r)]
        z = _projection(n, rows, order, prices, work)
    elif kind == "Q":
        z = _exclusions(n, rows, order, prices, work)
    else:
        raise ValueError("unknown projection terminal")
    return Fraction(z, scale), work.used


def _exclusions(n, rows, order, prices, work):
    # The certificate identifies every positive clause. All other clauses
    # must forbid a pair. This validates the entire factorization against
    # the original DIMACS, including variables absent from all clauses.
    positive = {i for i, row in enumerate(rows, 1) if row and min(row) > 0}
    if set(order) != positive or any(len(r) != 2 or max(r) >= 0
                                     for i, r in enumerate(rows, 1) if i not in positive):
        raise ValueError("Q expects all positive clause IDs and only binary exclusions")
    if len(order) > 256:
        raise ValueError("Q mask limit")
    adj = {v: set() for v in range(1, n+1)}
    for row in rows:
        if min(row) < 0:
            x, y = map(abs, row)
            adj[x].add(y)
            adj[y].add(x)
    needs = [rows[i-1] for i in order]
    fixed = set()
    factor = 1
    if len(prices) == n:
        reduced, fixed = _units(rows, work)
        if reduced is None:
            return 0
        for x in fixed:
            factor *= prices[abs(x)][int(x > 0)]
        needs = [r for r in reduced if min(r) > 0]
    hits = defaultdict(int)
    for i, row in enumerate(sorted(needs, key=len)):
        for v in row:
            hits[v] |= 1 << i
    seen = set(map(abs, fixed))
    parts = []
    for v in adj:
        if v in seen:
            continue
        queue = [v]
        seen.add(v)
        for x in queue:
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    queue.append(y)
        if len(queue) > 256:
            raise ValueError("Q component too large")
        parts.append(frozenset(queue))
    if len(prices) < n:
        return _hidden_cover(parts, adj, hits, len(needs), prices, work)
    return factor * _cover(parts, adj, hits, len(needs), prices, work)


def _cover(parts, adj, hits, size, prices, work):
    # Local polynomials have idempotent indeterminates marking the
    # requirements satisfied. Extract the full-support coefficient of
    # their product by taking F(1)-F(0) for one variable at a time.
    from functools import lru_cache

    polys, indices = [], {}

    def intern(terms):
        p = tuple(sorted(terms.items()))
        index = indices.setdefault(p, len(polys))
        if index == len(polys):
            polys.append(p)
        if index > 300000:
            raise ValueError("Q polynomial limit")
        return index

    def choices(left, mask, weight):
        work(1 + len(left))
        if not left:
            terms[mask] += weight
            return
        x = min(left)
        free = left - {x}
        choices(free, mask, weight * prices[x][0])
        forced = adj[x] & free
        w = weight * prices[x][1] * prod(prices[y][0] for y in forced)
        choices(free - forced, mask | hits[x], w)

    initial = []
    for part in parts:
        terms = defaultdict(int)
        choices(part, 0, 1)
        initial.append(intern(terms))

    @lru_cache(maxsize=200000)
    def restrict(idx, bit, on):
        poly = polys[idx]
        if poly[-1][0] < bit:
            return idx
        work(len(poly))
        out = defaultdict(int)
        for m, z in poly:
            if on or not (m & bit):
                out[m & ~bit] += z
        return intern(out)

    @lru_cache(maxsize=100000)
    def coeff(j, state):
        work(1 + 2 * len(state))
        if j == 0:
            return prod(polys[i][0][1] for i in state)
        ans = 0
        for on in (True, False):
            z, remaining = (1 if on else -1), []
            for p in state:
                q = restrict(p, 1 << (j-1), on)
                if len(polys[q]) == 1:  # the empty set gives the constant term
                    z *= polys[q][0][1]
                else:
                    remaining.append(q)
            ans += z * coeff(j-1, tuple(sorted(remaining)))
        return ans

    try:
        return coeff(size, tuple(initial))
    finally:
        coeff.cache_clear()
        restrict.cache_clear()
        indices.clear()
        polys.clear()


def _bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask ^= b


def _hidden_cover(parts, adj, hits, size, prices, work):
    """Existential cover by a bit-set exact-cover search per visible tuple."""
    from functools import lru_cache, reduce
    from itertools import product
    from operator import or_

    parts = [frozenset(x for x in part if x in prices or hits[x]) for part in parts]
    parts = [p for p in parts if p]
    if len(parts) > 256:
        raise ValueError("Q projected block limit")
    full = (1 << size) - 1
    # If k rows are pairwise impossible in one block and there are k
    # blocks, each block must supply one and each row is supplied ONCE.
    # This is checked directly on the original pair exclusions, before
    # any enumeration. Missing such cliques only weakens the pruning.
    together = [0] * size
    for part in parts:
        for x in part:
            work(1 + len(part) + hits[x].bit_count())
            allowed = reduce(or_, (hits[y] for y in part - adj[x]), 0)
            for i in _bits(hits[x]):
                together[i] |= allowed
    if not all(together):
        return 0
    cliques = set()
    for i in range(size):
        c, left = 1 << i, full & ~together[i]
        while left:
            work(left.bit_count())
            j = min(_bits(left), key=lambda x: (left & together[x]).bit_count())
            c |= 1 << j
            left &= ~together[j]
        if c.bit_count() > len(parts):
            return 0
        if c.bit_count() == len(parts):
            cliques.add(c)

    # A row of the cover matrix is a concrete hidden support paired
    # with a visible valuation of ONE component. Include the component
    # itself as a new primary column to force exactly one such option.
    ncols = size + len(parts)
    tight = reduce(or_, cliques, (1 << ncols) - 1 - full)
    suppliers = [0] * ncols
    covers, choices = [], []
    for i, part in enumerate(parts):
        @lru_cache(maxsize=50000)
        def supports(left):
            work(1 + len(left)**2)
            if not left:
                return (0,)
            v = min(left, key=lambda x: (len(adj[x] & left), x))
            rest = left - {v}
            yes = tuple(m | hits[v] for m in supports(rest - adj[v]))
            if not adj[v] & rest:
                return yes
            no = supports(rest)
            work(len(no)*len(yes))
            # With all visible bits fixed, a hidden extension supplying
            # strictly more requirements dominates a weaker witness.
            found = yes + tuple(m for m in no if not any((a | m) == a for a in yes))
            if len(found) > 32768:
                raise ValueError("Q local support limit")
            return found

        group = []
        visible = sorted(x for x in part if x in prices)
        work((1 << len(visible)) * (len(part) + 1))
        for selected in product((False, True), repeat=len(visible)):
            taken = {v for v, b in zip(visible, selected) if b}
            if any(not taken.isdisjoint(adj[x]) for x in taken):
                continue
            weight = prod(prices[x][int(b)] for x, b in zip(visible, selected))
            remaining = part - set(visible)
            for x in taken:
                remaining -= adj[x]
            supplied = reduce(or_, (hits[x] for x in taken), 0)
            options = 0
            for m in sorted(set(supports(remaining))):
                work(len(cliques) + size + 1)
                m |= supplied
                if not all(m & c for c in cliques):
                    continue
                if len(covers) >= 32768:
                    raise ValueError("Q support limit")
                m |= 1 << (size+i)
                bit = 1 << len(covers)
                options |= bit
                covers.append(m)
                for j in _bits(m):
                    suppliers[j] |= bit
            if options:
                group.append((weight, options))
        supports.cache_clear()
        if not group:
            return 0
        choices.append(group)

    conflicts = [reduce(or_, (suppliers[j] for j in _bits(m & tight)), 0) for m in covers]

    @lru_cache(maxsize=100000)
    def feasible(uncovered, available):
        if not uncovered:
            return True
        best = None
        for j in _bits(uncovered):
            work()
            candidates = available & suppliers[j]
            if not candidates:
                return False
            if best is None or candidates.bit_count() < best.bit_count():
                best = candidates
                if best.bit_count() == 1:
                    break
        return any(feasible(uncovered & ~covers[i], available & ~conflicts[i])
                   for i in _bits(best))

    try:
        total = 0
        for valuation in product(*choices):
            work(len(valuation) + 1)
            if feasible((1 << ncols) - 1, sum(mask for _, mask in valuation)):
                total += prod(w for w, _ in valuation)
        return total
    finally:
        feasible.cache_clear()
