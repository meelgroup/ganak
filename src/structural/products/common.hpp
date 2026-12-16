// SPDX-License-Identifier: MIT
#pragma once
#include "../api.hpp"
#include "../truth_table.hpp"
#include <algorithm>
#include <cstdlib>
#include <cstdint>

namespace Structural::products {
using Row = std::vector<int>;
using Sum = std::vector<Row>;
struct Decline {};
inline void require(bool test) { if (!test) throw Decline{}; }

struct Limit {
    Deadline end;
    uint64_t work=0;
    void tick(size_t amount=1) {
        work+=amount;
        if (work>=8192) {
            require(std::chrono::steady_clock::now()<end);
            work=0;
        }
    }
};

inline int index(int lit) { return 2*std::abs(lit)+(lit<0); }

template<class T> void canonical(T& v) {
    std::sort(v.begin(),v.end());
    v.erase(std::unique(v.begin(),v.end()),v.end());
}

} // namespace Structural::products
