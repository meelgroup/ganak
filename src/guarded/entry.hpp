#pragma once
#include "gate.hpp"
#include "cuts.hpp"
namespace GanakInt::guarded {
// Caller must separately guarantee plain MC mode, all variables counted,
// no weights, no auxiliary red clauses and no requested compilation.
template <class CMSatClauses>
inline std::optional<Answer> original_cnf(unsigned n, const CMSatClauses &clauses, double seconds,
                                          bool verbose = false) {
    if (!(seconds > 0) || n == 0 || n > 8192 || clauses.empty() || clauses.size() > 150000)
        return {};
    Clock timer{.limit = seconds};
    try {
        generic::CNF cnf;
        cnf.n = n;
        cnf.cls.reserve(clauses.size());
        size_t terms = 0;
        for (const auto &cl : clauses) {
            terms += cl.size();
            if (cl.empty() || cl.size() > 128 || terms > 2000000)
                return {};
            auto &target = cnf.cls.emplace_back();
            target.reserve(cl.size());
            for (auto lit : cl) {
                if (lit.var() >= n)
                    return {};
                // Arjun input uses zero-based CMSat literals. Its sign() means
                // negation, unlike the sign convention of GanakInt::Lit.
                target.push_back((lit.sign() ? -1 : 1) * int(lit.var() + 1));
            }
        }
        if (auto result = guarded_count(cnf, timer, verbose)) {
            timer.check();
            return result;
        }
        timer.check();
        auto count = cut::solve(cnf, timer, verbose);
        timer.check();
        return Answer{std::move(count), "clause-cut"};
    } catch (const Unsupported &e) {
        if (verbose)
            std::cerr << "decline entry " << e.what() << '\n';
    } catch (const std::bad_alloc &) {
        if (verbose)
            std::cerr << "decline entry memory\n";
    }
    return {};
}
} // namespace GanakInt::guarded
