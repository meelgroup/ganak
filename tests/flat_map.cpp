/******************************************
Copyright (C) 2023 Authors of GANAK, see AUTHORS file

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
***********************************************/

#include <iostream>
#include <random>
#include <unordered_map>
#include "bdnnf/flat_map.hpp"

int main() {
  std::mt19937_64 rnd(1);
  for (int round = 0; round < 40; round++) {
    bdnnf::FlatMap m;
    std::unordered_map<uint64_t, uint64_t> ref;
    const uint64_t range = 1ULL << (2 + round % 14);
    const uint64_t step = round % 3 == 0 ? 1ULL << 40 : 1;
    for (int i = 0; i < 20000; i++) {
      const uint64_t k = (1 + rnd() % range) * step;
      bool ok = true;
      if (rnd() % 2) ok = m.insert(k, (uint64_t)i) == ref.emplace(k, (uint64_t)i).second;
      else ok = m.erase(k) == (ref.erase(k) == 1);
      const uint64_t q = (1 + rnd() % range) * step;
      const auto it = ref.find(q);
      const uint64_t* v = m.find(q);
      ok &= (v != nullptr) == (it != ref.end()) && (!v || *v == it->second) && m.empty() == ref.empty();
      if (!ok) {
        std::cerr << "ERROR: differs, round " << round << " operation " << i << "\n";
        return 1;
      }
    }
    for (const auto& [k, v] : ref) if (!m.erase(k)) return 1;
    if (!m.empty()) return 1;
  }
  std::cout << "flat map OK\n";
}
