#pragma once
#include <gmpxx.h>
#include <optional>
#include <string>
#include "deadline.hpp"
#include "../structural/root.hpp"

namespace ArjunNS {
class SimplifiedCNF;
}
namespace Petri {
struct Stats {
    std::string layout, method;
    int rows = 0, labels = 0;
    size_t folded = 0;
};
// Called only before simplification, in exact integer or rational mode.
// The count excludes Ganak's global multiplier. Nullopt means fall through.
std::optional<mpq_class> try_count(const ArjunNS::SimplifiedCNF& cnf,
                                   const Structural::RootFormula& input, Stats& stats, Deadline end);
// Requires a whole independent, ordinary block with 1-based signed indices.
Structural::Result count_component(unsigned n, const Structural::Clauses& rows, Structural::Deadline end,
                                   std::string& detail);
} // namespace Petri
