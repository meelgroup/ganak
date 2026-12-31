#!/usr/bin/env python3
"""Independent WMC checker for canonical labelled layered CNFs.

Build the C++ backend with c++ -std=c++20 -O3 check_arc_prices.cpp
-lgmpxx -lgmp -o check_arc_prices, then run
python3 check_arc_prices.py ./check_arc_prices < input.cnf
"""
from check_arc_process import generate, require
from fractions import Fraction
from math import lcm
from subprocess import check_output
import sys


def main():
    variables = expected = None
    clauses, weights = [], {}
    for line in sys.stdin:
        x = line.split()
        if not x:
            continue
        if x[0] == "p":
            require(variables is None and x[1] == "cnf")
            variables, expected = map(int, x[2:])
        elif x[0] == "c":
            if x[1:3] == ["p", "weight"]:
                require(len(x) == 6 and x[5] == "0")
                i = int(x[3])
                require(i not in weights and 0 < abs(i) <= variables)
                weights[i] = Fraction(x[4])
            else:
                require(x[1:2] != ["p"] and (x[1:2] != ["t"] or x[2:] == ["wmc"]))
        else:
            require(x[-1] == "0")
            clauses.append(frozenset(map(int, x[:-1])))
    require(len(clauses) == expected and len(weights) == 2 * variables)
    initial, = [c for c in clauses if len(c) >= 3 and min(c) > 0]
    n = len(initial)
    steps, rem = divmod(variables - (n * n + 2 * n + 1), 5 * n * n + 5 * n + 1)
    require(not rem and 3 <= n <= (10 if steps == 2 else 6) and 2 <= steps <= 16)
    # The backend evaluates raw literal numerators by canonical role.
    # Account for the denominator of each variable exactly once.
    data = [n, steps]
    denom = 1

    def send(i):
        nonlocal denom
        a, b = weights.pop(-i), weights.pop(i)
        d = lcm(a.denominator, b.denominator)
        data.extend([int(a*d), int(b*d)])
        denom *= d

    def observe(at, buttons, arcs):
        for t in range(steps + 1):
            for role, width in enumerate((n, n*n, n, 1)):
                for i in range(width):
                    send(at(role, i, t))
            if t == steps:
                break
            for i in range(n):
                send(buttons + i * steps + t)
                send(at(0, i, t) + 1)
                send(at(3, 0, t) + 1 + i)
                for j in range(n):
                    send(arcs + (n*i+j)*steps + t)
                    send(at(0, j, t) + 2 + i)
                    send(at(2, i, t) + 1 + j)
                    send(at(2, j, t) + 1 + n + i)

    require(generate(n, steps, False, observe) == set(clauses) and not weights)
    mass = check_output([sys.argv[1]], input=" ".join(map(str, data)), text=True)
    print(Fraction(int(mass), denom))


if __name__ == "__main__":
    main()
