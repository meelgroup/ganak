// SPDX-License-Identifier: MIT
#pragma once
#include "../priced/count.hpp"

namespace GanakInt::control {

// Fully visible CNFs. Optional strictly positive real prices, indexed
// by variable and value. The caller handles the external multiplier.
std::optional<mpq_class> choices(unsigned n, const circuit::Clauses &rows, const priced::Prices *prices,
                                 circuit::Budget &work, std::string &detail, std::string *certificate = nullptr);

} // namespace GanakInt::control
