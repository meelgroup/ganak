// FGauss against FComplex on random elements: every operation, with and
// without denominators, must give the same complex rational.
#include "src/modes/mgauss.hpp"
#include <cstdlib>
#include <random>

namespace {
void require(bool ok) {
    if (!ok) std::abort();
}

using ArjunNS::FComplex;

void same(const FGauss& g, const FComplex& c) {
    require(g.to_complex() == c);
    require(g == FGauss(c)); // reduced: the representation is unique
    require(g.is_zero() == c.is_zero() && g.is_one() == c.is_one());
    require(g.den > 0);
}
}

int main() {
    std::mt19937 rng(170);
    const auto part = [&](bool integer) {
        mpq_class q((int)(rng() % 13) - 6, integer ? 1 : 1 + rng() % 6);
        q.canonicalize();
        return q;
    };
    FGenGauss gen;
    FComplex one(1, 0);
    same(static_cast<const FGauss&>(*gen.one()), one);
    same(static_cast<const FGauss&>(*gen.zero()), FComplex());
    for (int round = 0; round < 20000; round++) {
        const bool integer = round % 2;
        FComplex a(part(integer), part(integer)), b(part(integer), part(integer));
        // Longer products, as in a count
        for (unsigned k = rng() % 4; k > 0; k--) a *= FComplex(part(integer), part(integer));
        FGauss x(a), y(b);
        same(x, a);
        require((x == y) == (a == b));
        for (int op = 0; op < 5; op++) {
            FComplex c(a);
            FGauss z(x);
            if (op == 0) { c += b; z += y; }
            if (op == 1) { c -= b; z -= y; }
            if (op == 2) { c *= b; z *= y; }
            if (op == 3) {
                if (b.is_zero()) continue;
                c /= b; z /= y;
            }
            if (op == 4) {
                // Aliased operands. FComplex is given copies: its *= reads
                // the other operand after it has changed the real part.
                c *= FComplex(c); z *= z;
                c += FComplex(c); z += z;
                c -= FComplex(c); z -= z;
                c += a; z += x;
            }
            same(z, c);
            require(*x.add(y) == FGauss(FComplex(a.real + b.real, a.imag + b.imag)));
            require(gen.larger_than(x, y) == ArjunNS::FGenComplex().larger_than(a, b));
        }
    }
    return 0;
}
