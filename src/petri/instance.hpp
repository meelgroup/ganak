#pragma once
#include "set_cover_count.hpp"
#include <string>
namespace Petri {
using Problem = GanakInt::setcover::Problem;
// p records the abstract conflict graph and nonempty eligibility masks.
// literals[u * p.q + j] is the signed DIMACS literal for the event
// that place u uses unit j. The mapping must be a signed bijection.
struct Encoding {
    Problem p;
    std::vector<int> literals;
    std::string layout;
};
struct Instance {
    Problem p;
    // Empty for ordinary counting. Otherwise [u * p.q + j][false/true].
    std::vector<std::array<mpq_class, 2>> weights;
};
}
