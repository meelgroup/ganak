#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Re-check a count of the complement route (src/direct_count/complement/)
without any of its code.

  check_complement.py cover.cert.cnf cover.cert --count N --arjun ARJUN
                      --sat KISSAT [--counter "CMD"] [--tmp DIR] [--timeout S]

cover.cert is what `ganak --complementcert cover.cert` wrote: Arjun's
multiplier, a support, the `common` literals and the cubes, about the CNF
after Arjun that it wrote to cover.cert.cnf. The claim: an assignment of the
support has no extension to a model of that CNF exactly if it has all common
literals and all literals of one of the cubes. That the count of the input is
the multiplier times the projected count of cover.cert.cnf is Arjun's part,
not checked here. Four checks, each one SAT call or plain arithmetic:

  support  the support fixes the other show variables, and the show set fixes
           the support (two copies of the CNF that agree on the one set and
           differ on the other). Show variables that the support does not fix
           are found the same way; they join the support for `extend`, so
           that each of them doubles the count
  reject   no model has the common literals and a whole cube
  extend   every other assignment of the support extends: `arjun --synth`
           gives a function per hidden variable, and no assignment outside
           the cubes falsifies a clause under them. The functions are only
           witnesses, the SAT call decides.
  count    2^|support| - 2^(|support| - |common|) + #models(one clause per
           cube, over the support without the common variables), times 2 per
           show variable that the support does not fix, times the
           multiplier, is N. The last
           term comes from --counter (any exact model counter reading a CNF);
           without it the check stops at `count skipped`.

Exit 0 only if every check passed.
"""
import argparse, os, re, subprocess, sys, tempfile


def read_cnf(fn):
    nv, cls, show = 0, [], None
    for line in open(fn):
        if line.startswith('c p show'):
            show = (show or []) + [int(x) for x in line.split()[3:] if x != '0']
        elif line.startswith('p cnf'):
            nv = int(line.split()[2])
        elif line[:1] in ('c', 'p', '\n', ''):
            continue
        else:
            cl = [int(x) for x in line.split()]
            assert cl[-1] == 0, line
            cls.append(cl[:-1])
            nv = max([nv] + [abs(l) for l in cl])
    return nv, cls, show


def read_cert(fn):
    support, common, cubes, multiplier = None, None, [], 1
    for line in open(fn):
        t = line.split()
        if not t or t[0] == 'c':
            continue
        if t[0] == 'multiplier':
            multiplier = int(t[1])
        elif t[0] == 'support':
            support = [int(x) for x in t[1:-1]]
        elif t[0] == 'common':
            common = [int(x) for x in t[1:-1]]
        else:
            assert t[-1] == '0', line
            cubes.append([int(x) for x in t[:-1]])
    assert support is not None and common is not None, 'cert without support or common line'
    return multiplier, support, common, cubes


def write_cnf(fn, nv, cls, show=None):
    with open(fn, 'w') as f:
        f.write('p cnf %d %d\n' % (nv, len(cls)))
        if show is not None:
            f.write('c p show ' + ' '.join(map(str, show)) + ' 0\n')
        for c in cls:
            f.write(' '.join(map(str, c)) + ' 0\n')


def solve(args, fn, model=False):
    """(True: no model / False: a model / None: no answer, the set of true variables)."""
    try:
        out = subprocess.run([args.sat, '-q'] + ([] if model else ['-n']) + [fn], capture_output=True, text=True,
                             timeout=args.timeout).stdout
    except subprocess.TimeoutExpired:
        return None, None
    if 's UNSATISFIABLE' in out:
        return True, None
    if 's SATISFIABLE' in out:
        return False, set(int(x) for line in out.split('\n') if line.startswith('v ') for x in line.split()[1:]
                          if int(x) > 0)
    return None, None


def unsat(args, fn):
    return solve(args, fn)[0]


TOK = re.compile(r"\s*(1'b[01]|[A-Za-z_][A-Za-z_0-9]*|[~&|^()])")


class Enc:
    """Tseitin encoding of and/or/xor/not expressions."""

    def __init__(self, nv):
        self.nv, self.cls, self.names, self.cache, self.true = nv, [], {}, {}, None

    def new(self):
        self.nv += 1
        return self.nv

    def const(self, b):
        if self.true is None:
            self.true = self.new()
            self.cls.append([self.true])
        return self.true if b else -self.true

    def AND(self, a, b):
        if a == b:
            return a
        if a == -b:
            return self.const(False)
        if self.true is not None:
            for p, q in ((a, b), (b, a)):
                if p == self.true:
                    return q
                if p == -self.true:
                    return p
        k = (min(a, b), max(a, b))
        if k not in self.cache:
            o = self.new()
            self.cls += [[-o, a], [-o, b], [o, -a, -b]]
            self.cache[k] = o
        return self.cache[k]

    def OR(self, a, b):
        return -self.AND(-a, -b)

    def XOR(self, a, b):
        return self.OR(self.AND(a, -b), self.AND(-a, b))

    def name(self, s):
        if s not in self.names:
            self.names[s] = self.new()
        return self.names[s]

    def expr(self, s):
        toks = TOK.findall(s)
        assert ''.join(toks) == re.sub(r'\s', '', s), s[:200]
        prec = {'|': 1, '^': 2, '&': 3}
        out, ops = [], []

        def apply(op):
            if op == '~':
                out.append(-out.pop())
                return
            b = out.pop()
            a = out.pop()
            out.append({'&': self.AND, '|': self.OR, '^': self.XOR}[op](a, b))

        def negations():
            while ops and ops[-1] == '~':
                apply(ops.pop())

        for t in toks:
            if t == '(' or t == '~':
                ops.append(t)
            elif t == ')':
                while ops[-1] != '(':
                    apply(ops.pop())
                ops.pop()
                negations()
            elif t in prec:
                while ops and ops[-1] != '(' and (ops[-1] == '~' or prec[ops[-1]] >= prec[t]):
                    apply(ops.pop())
                ops.append(t)
            else:
                if t.startswith("1'b"):
                    out.append(self.const(t[-1] == '1'))
                elif re.fullmatch(r'x\d+', t):
                    out.append(int(t[1:]))
                else:
                    out.append(self.name(t))
                negations()
        while ops:
            apply(ops.pop())
        assert len(out) == 1
        return out[0]


def undefined(args, nv, cls, given, rest, tmp, stop_at_first):
    """The variables of `rest` that `given` does not fix in the models: two
    copies of the clauses that agree on `given` and differ on one of `rest`.
    None: no answer."""
    keep = set(given)
    second = lambda l: l if abs(l) in keep else (abs(l) + nv) * (1 if l > 0 else -1)
    base = [list(c) for c in cls] + [[second(l) for l in c] for c in cls]
    rest, found = list(rest), []
    fn = os.path.join(tmp, 'support.cnf')
    while rest:
        out, n, differ = list(base), 2 * nv, []
        for v in rest:
            n += 1
            differ.append(n)
            out += [[-n, v, v + nv], [-n, -v, -v - nv]]
        out.append(differ)
        write_cnf(fn, n, out)
        r, model = solve(args, fn, model=True)
        os.remove(fn)
        if r is None:
            return None
        if r:
            break
        new = [v for v in rest if (v in model) != (v + nv in model)]
        assert new
        found += new
        if stop_at_first:
            break
        rest = [v for v in rest if v not in set(new)]
    return found


def check_support(args, nv, cls, show, support, tmp):
    """Returns (message, free): the show variables that the support does not
    fix. They join the support for the `extend` check, which then proves that
    they double the count."""
    used = set(abs(l) for c in cls for l in c)
    if not set(support) <= used:
        return 'FAIL: a support variable is in no clause', []
    there = sorted(set(show) - set(support))
    free = [v for v in there if v not in used]
    more = undefined(args, nv, cls, support, [v for v in there if v in used], tmp, False)
    if more is None:
        return 'FAIL: no answer', []
    free = sorted(free + more)
    back = undefined(args, nv, cls, show, sorted(set(support) - set(show)), tmp, True)
    if back is None or back:
        return 'FAIL: %s' % ('no answer' if back is None else 'the show set does not define the support'), []
    return 'ok (%d support variables; they fix %d others of the show set, %d are fixed by it; %d show variables ' \
           'are not fixed and join the support below)' % (len(support), len(there) - len(free),
                                                          len(set(support) - set(show)), len(free)), free


def check_reject(args, nv, cls, common, cubes, tmp):
    if not cubes:
        return 'ok (no cubes)'
    out = [list(c) for c in cls] + [[l] for l in common]
    n, some = nv, []
    for cube in cubes:
        n += 1
        some.append(n)
        out += [[-n, l] for l in cube]
    out.append(some)
    fn = os.path.join(tmp, 'reject.cnf')
    write_cnf(fn, n, out)
    r = unsat(args, fn)
    os.remove(fn)
    return 'ok (%d cubes)' % len(cubes) if r else 'FAIL: %s' % ('no answer' if r is None else 'a cube has a model')


def check_extend(args, nv, cls, support, common, cubes, tmp):
    src, vfile = os.path.join(tmp, 'support_as_show.cnf'), os.path.join(tmp, 'functions.v')
    write_cnf(src, nv, cls, support)
    try:
        subprocess.run([args.arjun, '--synth', '--verb', '0', src, vfile], capture_output=True, timeout=args.timeout)
    except subprocess.TimeoutExpired:
        return 'FAIL: no functions from arjun --synth within the time limit'
    os.remove(src)
    if not os.path.exists(vfile):
        return 'FAIL: arjun --synth wrote no functions'
    keep = set(support)
    enc = Enc(nv)
    defined = set()
    for line in open(vfile):
        line = line.strip()
        if not line.startswith('assign'):
            continue
        lhs, rhs = line[len('assign'):].rstrip(';').split('=', 1)
        lhs = lhs.strip()
        r = enc.expr(rhs)
        if re.fullmatch(r'x\d+', lhs):
            v = int(lhs[1:])
            assert v not in keep and v not in defined, lhs
            defined.add(v)
        else:
            v = enc.name(lhs)
        enc.cls += [[-v, r], [v, -r]]
    os.remove(vfile)
    missing = sorted(set(abs(l) for c in cls for l in c) - keep - defined)
    if missing:
        return 'FAIL: no function for %d hidden variables' % len(missing)
    false = []
    for c in cls:
        t = enc.new()
        false.append(t)
        enc.cls += [[-t, -l] for l in c]
    enc.cls.append(false)
    outside = [-l for l in common]
    enc.cls += [outside + [-l for l in cube] for cube in cubes]
    fn = os.path.join(tmp, 'extend.cnf')
    write_cnf(fn, enc.nv, enc.cls)
    r = unsat(args, fn)
    os.remove(fn)
    return 'ok (%d functions, %d gates)' % (len(defined), enc.nv - nv) if r else \
        'FAIL: %s' % ('no answer' if r is None else 'an assignment outside the cubes is not extended by the functions')


def check_count(args, free, support, common, cubes, tmp):
    n = len(support)
    if not cubes:
        total = 1 << n
    elif any(not c for c in cubes):
        total = (1 << n) - (1 << (n - len(common)))
    else:
        if not args.counter:
            return 'skipped (no --counter)'
        gone = set(abs(l) for l in common)
        number = {}
        for v in support:
            if v not in gone:
                number[v] = len(number) + 1
        fn = os.path.join(tmp, 'cover.cnf')
        write_cnf(fn, len(number), [[-number[abs(l)] * (1 if l > 0 else -1) for l in cube] for cube in cubes])
        try:
            out = subprocess.run(args.counter.split() + [fn], capture_output=True, text=True, timeout=args.timeout).stdout
        except subprocess.TimeoutExpired:
            return 'FAIL: the counter gave no answer in time'
        os.remove(fn)
        m = re.search(r'^(?:c s exact arb int|s mc|s exact arb int)\s+(\d+)', out, re.M)
        if not m:
            return 'FAIL: no count in the counter output'
        total = (1 << n) - (1 << (n - len(common))) + int(m.group(1))
    total = (total << len(free)) * args.multiplier
    if args.count is None:
        return 'ok, count %d' % total
    return 'ok (%d)' % total if total == args.count else 'FAIL: the cover gives %d, claimed %d' % (total, args.count)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('cnf')
    ap.add_argument('cert')
    ap.add_argument('--count', type=int, help='the count ganak printed')
    ap.add_argument('--arjun', required=True, help='arjun binary (for --synth)')
    ap.add_argument('--sat', required=True, help='kissat binary')
    ap.add_argument('--counter', help='exact model counter command; the CNF file name is appended')
    ap.add_argument('--tmp', help='directory for the temporary CNFs')
    ap.add_argument('--timeout', type=int, default=3600)
    args = ap.parse_args()
    args.multiplier = 1
    nv, cls, show = read_cnf(args.cnf)
    assert show is not None, 'no show set'
    multiplier, support, common, cubes = read_cert(args.cert)
    if len(set(map(abs, common))) != len(common):
        ap.error("duplicate variable in common literals")
    args.multiplier = multiplier
    assert len(set(support)) == len(support)
    assert all(abs(l) in set(support) for c in cubes + [common] for l in c), 'cube literal outside the support'
    assert not set(abs(l) for l in common) & set(abs(l) for c in cubes for l in c), 'cube over a common variable'
    with tempfile.TemporaryDirectory(dir=args.tmp) as tmp:
        first, free = check_support(args, nv, cls, show, support, tmp)
        results = [('support', first),
                   ('reject', check_reject(args, nv, cls, common, cubes, tmp)),
                   ('extend', check_extend(args, nv, cls, support + free, common, cubes, tmp)),
                   ('count', check_count(args, free, support, common, cubes, tmp))]
    for name, r in results:
        print('%-8s %s' % (name, r), flush=True)
    good = all(r.startswith('ok') for _, r in results)
    print('VERIFIED' if good else 'NOT VERIFIED')
    sys.exit(0 if good else 1)


if __name__ == '__main__':
    main()
