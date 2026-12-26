/******************************************
Copyright (C) 2023 Authors of GANAK, see AUTHORS file

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
***********************************************/

#pragma once
#include <arjun/arjun.h>
#include <gmpxx.h>
#include <memory>

// Complex rationals (re + im*i) / den with one common denominator, den > 0
// and gcd(re, im, den) = 1, so == compares elements. Counting with integer
// weights (see weight_scale.hpp) keeps den = 1, where sums and products are
// plain integer operations; FComplex pays for four fractions in each of them.
// Division, and with it den != 1, remains for the few places where the
// counter divides by a weight.
class FGauss final : public CMSat::Field {
public:
    mpz_class re, im, den;
    FGauss() : re(0), im(0), den(1) {}
    FGauss(const ArjunNS::FComplex& c) : den(lcm(c.real.get_den(), c.imag.get_den())) {
        re = c.real.get_num() * (den / c.real.get_den());
        im = c.imag.get_num() * (den / c.imag.get_den());
    }
    FGauss(const FGauss& other) : re(other.re), im(other.im), den(other.den) {}

    [[nodiscard]] ArjunNS::FComplex to_complex() const {
        mpq_class r(re, den), i(im, den);
        r.canonicalize();
        i.canonicalize();
        return ArjunNS::FComplex(r, i);
    }

    Field& operator=(const Field& other) final {
        const auto& od = static_cast<const FGauss&>(other);
        re = od.re; im = od.im; den = od.den;
        return *this;
    }

    Field& operator+=(const Field& other) final {
        const auto& od = static_cast<const FGauss&>(other);
        if (den == 1 && od.den == 1) { re += od.re; im += od.im; return *this; }
        // Complete before any member changes: other may be *this
        const mpz_class r = re * od.den + od.re * den;
        const mpz_class i = im * od.den + od.im * den;
        re = r; im = i;
        den *= od.den;
        return reduce();
    }

    [[nodiscard]] std::unique_ptr<Field> add(const Field& other) final {
        auto ret = std::make_unique<FGauss>(*this);
        *ret += other;
        return ret;
    }

    Field& operator-=(const Field& other) final {
        const auto& od = static_cast<const FGauss&>(other);
        if (den == 1 && od.den == 1) { re -= od.re; im -= od.im; return *this; }
        // Complete before any member changes: other may be *this
        const mpz_class r = re * od.den - od.re * den;
        const mpz_class i = im * od.den - od.im * den;
        re = r; im = i;
        den *= od.den;
        return reduce();
    }

    Field& operator*=(const Field& other) final {
        const auto& od = static_cast<const FGauss&>(other);
        // tmp is complete before re and im change: other may be *this
        mpz_class tmp = re * od.im;
        mpz_addmul(tmp.get_mpz_t(), im.get_mpz_t(), od.re.get_mpz_t());
        mpz_class tmp2 = re * od.re;
        mpz_submul(tmp2.get_mpz_t(), im.get_mpz_t(), od.im.get_mpz_t());
        re.swap(tmp2);
        im.swap(tmp);
        if (den == 1 && od.den == 1) return *this;
        den *= od.den;
        return reduce();
    }

    Field& operator/=(const Field& other) final {
        const auto& od = static_cast<const FGauss&>(other);
        if (od.is_zero()) throw std::runtime_error("Division by zero");
        // x / y = x * conj(y) * den_y / (re_y^2 + im_y^2), conj(y) taken without den_y
        const mpz_class norm = od.re * od.re + od.im * od.im;
        const mpz_class r = (re * od.re + im * od.im) * od.den;
        const mpz_class i = (im * od.re - re * od.im) * od.den;
        re = r; im = i;
        den *= norm;
        return reduce();
    }

    bool operator==(const Field& other) const final {
        const auto& od = static_cast<const FGauss&>(other);
        return re == od.re && im == od.im && den == od.den;
    }

    std::ostream& display(std::ostream& os) const final { return to_complex().display(os); }
    [[nodiscard]] std::unique_ptr<Field> dup() const final { return std::make_unique<FGauss>(*this); }
    [[nodiscard]] bool is_zero() const final { return re == 0 && im == 0; }
    [[nodiscard]] bool is_one() const final { return re == 1 && im == 0 && den == 1; }
    void set_zero() final { re = 0; im = 0; den = 1; }
    void set_one() final { re = 1; im = 0; den = 1; }

    [[nodiscard]] uint64_t bytes_used() const final {
        return ArjunNS::heap_bytes(sizeof(FGauss)) + ArjunNS::heap_bytes(re)
            + ArjunNS::heap_bytes(im) + ArjunNS::heap_bytes(den);
    }

    bool parse(const std::string& str, const uint32_t line_no) final {
        ArjunNS::FComplex c;
        if (!c.parse(str, line_no)) return false;
        const FGauss parsed(c);
        re = parsed.re; im = parsed.im; den = parsed.den;
        return true;
    }

private:
    static mpz_class lcm(const mpz_class& a, const mpz_class& b) {
        mpz_class ret;
        mpz_lcm(ret.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
        return ret;
    }

    Field& reduce() {
        mpz_class g;
        mpz_gcd(g.get_mpz_t(), re.get_mpz_t(), im.get_mpz_t());
        mpz_gcd(g.get_mpz_t(), g.get_mpz_t(), den.get_mpz_t());
        if (g != 1) {
            mpz_divexact(re.get_mpz_t(), re.get_mpz_t(), g.get_mpz_t());
            mpz_divexact(im.get_mpz_t(), im.get_mpz_t(), g.get_mpz_t());
            mpz_divexact(den.get_mpz_t(), den.get_mpz_t(), g.get_mpz_t());
        }
        return *this;
    }
};

class FGenGauss final : public CMSat::FieldGen {
public:
    ~FGenGauss() final = default;
    [[nodiscard]] std::unique_ptr<CMSat::Field> zero() const final { return std::make_unique<FGauss>(); }
    [[nodiscard]] std::unique_ptr<CMSat::Field> one() const final {
        auto ret = std::make_unique<FGauss>();
        ret->set_one();
        return ret;
    }
    [[nodiscard]] std::unique_ptr<FieldGen> dup() const final { return std::make_unique<FGenGauss>(); }

    // The order of FGenComplex
    [[nodiscard]] bool larger_than(const CMSat::Field& a, const CMSat::Field& b) const final {
        const auto& ad = static_cast<const FGauss&>(a);
        const auto& bd = static_cast<const FGauss&>(b);
        const mpz_class ar = ad.re * bd.den, br = bd.re * ad.den;
        return ar > br || (ar == br && ad.im * bd.den > bd.im * ad.den);
    }

    [[nodiscard]] bool weighted() const final { return true; }
    [[nodiscard]] bool exact() const final { return true; }
};
