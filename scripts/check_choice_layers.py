#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Independent exact check for unweighted, unconstrained chains of choices.

Usage: python3 scripts/check_choice_layers.py input.cnf[.xz] ...
Reads the sorted competition format (one clause per line). Rejects
unsupported files. No Ganak code, propagation, or precomputed counts.
"""
import collections
import functools
import itertools
import lzma
import math
import sys


def require(ok):
    if not ok:
        raise ValueError('unsupported chain or nonfunctional layer')


def components(vertices, clauses):
    edges = {x: set() for x in vertices}
    for c in clauses:
        require(c)
        a = abs(c[0])
        for x in map(abs, c):
            edges[a].add(x)
            edges[x].add(a)
    label = {}
    blocks = []
    for x in edges:
        if x in label:
            continue
        label[x] = len(blocks)
        todo = [x]
        blocks.append((todo, []))
        for v in todo:
            for w in edges[v]:
                if w not in label:
                    label[w] = label[x]
                    todo.append(w)
    for c in clauses:
        blocks[label[abs(c[0])]][1].append(c)
    return blocks


@functools.lru_cache(None)
def truth(k):
    # One bit per full Boolean assignment. A variable alternates constant
    # runs of zeros and ones. Negation complements its bitset inside U.
    require(k <= 18)
    universe = (1 << (1 << k)) - 1
    return universe, [universe // ((1 << (1 << j)) + 1) << (1 << j) for j in range(k)]


def models(vertices, clauses, inputs=None):
    universe, columns = truth(len(vertices))
    masks = dict(zip(vertices, columns))
    keep = universe
    for row in clauses:
        yes = 0
        for x in row:
            yes |= masks[x] if x > 0 else universe ^ masks[-x]
        keep &= yes
    number = keep.bit_count()
    if inputs is not None:
        # Exactly one extension for each incoming word. Directly test the
        # cardinality AND distinctness of the projected satisfying rows.
        src = [masks[v] for v in vertices if v in inputs]
        require(number == 1 << len(src))
        for pattern in itertools.product((0, 1), repeat=len(src)):
            selected = keep
            for b, col in zip(pattern, src):
                selected &= col if b else universe ^ col
            require(selected.bit_count() == 1)
    return number


def count(path):
    rows = []
    with (lzma.open if path.endswith('.xz') else open)(path, 'rt') as f:
        for line in f:
            w = line.split()
            if not w:
                continue
            if w[0] == 'p':
                n, m = map(int, w[2:])
            elif w[0] == 'c':
                require(w[1:3] not in (['p', 'weight'], ['p', 'show']))
            else:
                require(w[-1] == '0')
                rows.append(list(map(int, w[:-1])))
    require(len(rows) == m and all(1 <= abs(x) <= n for c in rows for x in c))
    rows = [c for c in rows if not any(-x in c for x in c)]
    vertices = set(range(1, n+1))
    # Identify complete negative binary components independently of the
    # solver's frequency-based greedy clique search.
    negative = [c for c in rows if len(c) == 2 and max(c) < 0]
    groups = []
    for part, edges in components(vertices, negative):
        if len(part) >= 5 and len(set(tuple(sorted(c)) for c in edges)) == math.comb(len(part), 2):
            groups.append(set(part))
    require(len(groups) >= 2)
    controls = set.union(*groups)
    implies = {-x: y for row in rows if len(row) == 2
               for x, y in (row, row[::-1]) if x < 0 and y in controls}
    private = [g | {x for x in implies if implies[x] in g} for g in groups]
    own = {v: i for i, block in enumerate(private) for v in block}
    require(len(own) == sum(map(len, private)))
    stages = [[] for _ in groups]
    other = []
    for c in rows:
        hit = {own[abs(x)] for x in c if abs(x) in own}
        require(len(hit) <= 1)
        (stages[hit.pop()] if hit else other).append(c)
    wires = [{abs(x) for c in ls for x in c if abs(x) not in own} for ls in stages]
    rest = vertices - set(own) - set.union(*wires)
    isolated = []
    for c in other:
        scope = set(map(abs, c))
        if scope <= rest:
            isolated.append(c)
        else:
            targets = [i for i, bag in enumerate(wires) if scope <= bag]
            require(len(targets) == 1)
            stages[targets[0]].append(c)
    free = math.prod(models(*block) for block in components(rest, isolated))
    links = [{j for j, t in enumerate(wires) if i != j and s & t} for i, s in enumerate(wires)]
    require(all(1 <= len(g) <= 2 for g in links))
    require(all(sum(v in w for w in wires) <= 2 for v in set.union(*wires)))
    for start, adjacent in enumerate(links):
        if len(adjacent) != 1:
            continue
        try:
            word = wires[start] - wires[next(iter(adjacent))]
            total = free << len(word)
            visited = set()
            i = start
            while True:
                visited.add(i)
                for action in groups[i] | {0}:
                    fixed = {v: v == action for v in groups[i]}
                    fixed.update({x: False for x in private[i] - groups[i] if implies[x] != action})
                    reduced = [[x for x in c if abs(x) not in fixed] for c in stages[i]
                               if not any(fixed.get(abs(x)) == (x > 0) for x in c)]
                    for v, cs in components((private[i] | wires[i]) - set(fixed), reduced):
                        models(v, cs, word)
                total *= 1 + len(groups[i])
                word = wires[i] - word
                following = links[i] - visited
                if not following:
                    break
                i, = following
                require(word <= wires[i])
            require(len(visited) == len(groups))
            return total
        except ValueError:
            continue
    raise ValueError('failed both directions')


if __name__ == '__main__':
    for name in sys.argv[1:]:
        print(name, count(name), flush=True)
