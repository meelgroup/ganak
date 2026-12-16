// SPDX-License-Identifier: MIT
#pragma once
#include <chrono>

namespace GanakInt::setcover {
// The caller owns a single absolute deadline. An omitted deadline keeps
// the original work-only interface for independent kernel users.
using Deadline = std::chrono::steady_clock::time_point;
inline bool expired(Deadline end) {
    return end != Deadline::max() && std::chrono::steady_clock::now() >= end;
}
} // namespace GanakInt::setcover
namespace Petri {
using GanakInt::setcover::Deadline;
using GanakInt::setcover::expired;
} // namespace Petri
