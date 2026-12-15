#pragma once
#include <gmpxx.h>
#include <optional>
#include <string>

namespace ArjunNS { class SimplifiedCNF; }
namespace Petri {
struct Stats {
    std::string layout, method;
    int rows = 0, labels = 0;
    size_t folded = 0;
};
// Called only before simplification, in exact integer or rational mode.
// The count excludes Ganak's global multiplier. Nullopt means fall through.
std::optional<mpq_class> try_count(const ArjunNS::SimplifiedCNF& cnf, Stats& stats);
}
