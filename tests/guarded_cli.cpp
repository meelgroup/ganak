#include "entry.hpp"
#include <sys/resource.h>
// Adapter exercise using the same two public literal accessors as CMSat.
// This does not link the full Ganak/Arjun binary.
struct MockCMSatLit {
    unsigned x;
    bool negated;
    unsigned var() const { return x; }
    bool sign() const { return negated; }
};
int main(int argc, char **argv) {
    GanakInt::guarded::Clock timer{.limit = 90};
    try {
        GanakInt::guarded::need(argc == 2 || argc == 3, "usage: ./entry_test input.cnf [seconds]");
        if (argc > 2)
            timer.limit = std::stod(argv[2]);
        std::ifstream input(argv[1]);
        GanakInt::guarded::need(bool(input), "file missing");
        auto cnf = GanakInt::guarded::generic::read(input);
        std::vector<std::vector<MockCMSatLit>> clauses;
        for (const auto &cl : cnf.cls) {
            auto &row = clauses.emplace_back();
            for (int t : cl)
                row.push_back({unsigned(std::abs(t) - 1), t < 0});
        }
        auto result = GanakInt::guarded::original_cnf(cnf.n, clauses, timer.limit, true);
        GanakInt::guarded::need(bool(result), "entry declined");
        rusage res{};
        getrusage(RUSAGE_SELF, &res);
        std::cerr << "method " << result->method << " wall_s " << timer.elapsed() << " cpu_s "
                  << double(clock()) / CLOCKS_PER_SEC << " maxrss_KiB " << res.ru_maxrss << '\n';
        std::cout << result->count << '\n';
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "fallback " << e.what() << " wall_s " << timer.elapsed() << '\n';
        return 2;
    }
}
