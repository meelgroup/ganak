"""Run directly to check the independent MCC verifier against enumeration."""

from fractions import Fraction
from itertools import product
import random
import unittest

from verify_elimination import count, parse, Decline


def brute(n, clauses, shown, weights):
    solutions = set()
    for assignment in product((False, True), repeat=n):
        if all(any(assignment[abs(x)-1] == (x > 0) for x in c) for c in clauses):
            solutions.add(tuple(v if assignment[v-1] else -v for v in sorted(shown)))
    total = 0
    for model in solutions:
        value = 1
        for lit in model:
            value *= weights.get(lit, 1)
        total += value
    return total


class CheckElimination(unittest.TestCase):
    def test_exhaustive(self):
        # Every set of non-tautological clauses over two variables.
        clauses = [[x for x in pair if x] for pair in product((-1, 0, 1), (-2, 0, 2))]
        for mask in range(1 << len(clauses)):
            formula = [c for i, c in enumerate(clauses) if mask >> i & 1]
            for shown in [set(), {1}, {2}, {1, 2}]:
                for weights in [{}, {x: Fraction(x, 3) for v in shown for x in (v, -v)}]:
                    case = (2, formula, shown, weights)
                    self.assertEqual(count(case)[0], brute(*case), case)

    def test_random(self):
        rng = random.Random(1357)
        for _ in range(3000):
            n = rng.randint(1, 8)
            shown = {v for v in range(1, n+1) if rng.randrange(3)}
            weights = {x: Fraction(rng.randint(-3, 5), rng.randint(1, 9))
                       for v in shown if rng.randrange(2) for x in (-v, v)}
            clauses = [[rng.choice((-1, 1))*rng.randint(1, n)
                        for _ in range(rng.randint(1, 5))]
                       for _ in range(rng.randint(0, 18))]
            case = (n, clauses, shown, weights)
            self.assertEqual(count(case)[0], brute(*case), case)

    def test_format(self):
        data = """c p show 1 0
p cnf 3 2
c p show 3 0
c p weight 1 1.2e-2 0
c p weight -1 -2/3 0
1
2 0 -2 1 0
"""
        self.assertEqual(count(parse(data.splitlines()))[0], Fraction(3, 125))
        self.assertEqual(count(parse(["c p show 0", "p cnf 2 0"]))[0], 1)
        self.assertEqual(count(parse(["p cnf 2 0"]))[0], 4)
        for lines in [["c p weight 1 1/2 0"], ["c p weight 1 1+2i 0"],
                      ["c p show 0", "c p weight 1 1 0", "c p weight -1 1 0"],
                      ["c p unknown 0"], ["c p show 3 0"]]:
            with self.assertRaises((Decline, ValueError)):
                count(parse(lines + ["p cnf 2 0"]))
        with self.assertRaises(Decline):
            count((3, [[1, 2, 3]], None, {}), limit=5)

    def test_weighted_projection(self):
        # For each shown x, x OR y permits one or two hidden witnesses.
        shown = set(range(1, 1001))
        weights = {x: Fraction(1 if x > 0 else 2, 5) for v in shown for x in (-v, v)}
        clauses = [[v, v+1000] for v in shown]
        answer, work = count((2000, clauses, shown, weights))
        self.assertEqual(answer, Fraction(3, 5)**1000)
        print("1000 weighted pairs work", work)

    def test_colour_chain(self):
        # Adjacent four-bit words differ. No domain semantics reach the checker.
        clauses = []
        for i in range(127):
            for signs in product((-1, 1), repeat=4):
                clauses.append([s*(4*j+k+1) for j in (i, i+1)
                                for k, s in enumerate(signs)])
        answer, work = count((512, clauses, None, {}))
        self.assertEqual(answer, 16 * 15**127)
        print("128-vertex colour chain work", work)


if __name__ == "__main__":
    unittest.main()
