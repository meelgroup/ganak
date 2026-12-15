#pragma once
#include "moments.hpp"
#include "greedy.hpp"
namespace GanakInt::guarded {
struct Answer {
    mpz_class count;
    const char *method;
};
inline std::optional<Answer> guarded_count(const generic::CNF &cnf, const Clock &timer,
                                           bool verbose = false) {
    try {
        timer.check();
        auto layout = generic::extract(cnf);
        if (verbose)
            std::cerr << "rows " << layout.rows << " components " << layout.parts.size() << '\n';
        if (layout.rows <= 128) {
            try {
                auto sys = generic::decode(layout, timer);
                if (verbose)
                    std::cerr << "types " << sys.types.size() << " decode_s " << timer.elapsed() << '\n';
                if (!sys.independent)
                    return Answer{0, "local-unsat"};
                try {
                    auto answer = mixed::solve(sys, timer, verbose);
                    return Answer{std::move(answer), "joint-moments"};
                } catch (const Unsupported &e) {
                    if (verbose)
                        std::cerr << "decline moments " << e.what() << '\n';
                }
                timer.check();
                if (sys.types.size() == 1) {
                    const auto &[hist, k] = *sys.types.begin();
                    split::Counter alg(timer, verbose);
                    auto answer = alg.run({k, sys.rows, hist});
                    answer *= sys.independent;
                    return Answer{std::move(answer), "pivot-cover"};
                }
            } catch (const Unsupported &e) {
                if (verbose)
                    std::cerr << "decline tables " << e.what() << '\n';
            }
        }
        timer.check();
        greedy::Counter alg(timer, verbose, 10000000);
        auto answer = alg.run(layout);
        return Answer{std::move(answer), "greedy-cover"};
    } catch (const Unsupported &e) {
        if (verbose)
            std::cerr << "decline guarded " << e.what() << '\n';
    } catch (const std::bad_alloc &) {
        if (verbose)
            std::cerr << "decline guarded memory\n";
    }
    return {};
}
} // namespace GanakInt::guarded
