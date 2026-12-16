#pragma once

#include "instance.hpp"
#include <optional>
#include <string>

namespace Petri {
// Count a certified whole, nonprojected instance with both literal weights
// in normalized polarity. Nullopt asks the caller to continue normal solving.
std::optional<mpq_class> weighted_dp(const Instance& in, std::string& method,
                                     Deadline end=Deadline::max());
}
