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

#pragma once

#include <cstdint>
#include <utility>
#include <vector>

namespace bdnnf {

// From numbers above 0 to numbers, or a set of them. In one array, so adding one does not allocate.
class FlatMap {
public:
  [[nodiscard]] bool empty() const { return num == 0; }
  [[nodiscard]] const uint64_t* find(const uint64_t key) const {
    for (size_t i = home(key);; i = (i + 1) & mask) {
      if (slots[i].key == key) return &slots[i].value;
      if (slots[i].key == 0) return nullptr;
    }
  }
  // false: it is there already, and keeps its value
  bool insert(const uint64_t key, const uint64_t value = 0) {
    if (3 * (num + 1) > 2 * slots.size()) grow();
    size_t i = home(key);
    for (; slots[i].key != 0; i = (i + 1) & mask) if (slots[i].key == key) return false;
    slots[i] = {key, value};
    num++;
    return true;
  }
  bool erase(const uint64_t key) {
    size_t i = home(key);
    for (; slots[i].key != key; i = (i + 1) & mask) if (slots[i].key == 0) return false;
    // move back what would not be found any more
    for (size_t j = (i + 1) & mask; slots[j].key != 0; j = (j + 1) & mask) {
      if (((j - home(slots[j].key)) & mask) < ((j - i) & mask)) continue;
      slots[i] = slots[j];
      i = j;
    }
    slots[i].key = 0;
    num--;
    return true;
  }

private:
  struct Slot { uint64_t key = 0, value = 0; };
  std::vector<Slot> slots = std::vector<Slot>(64);
  size_t mask = 63, num = 0;
  int shift = 58;

  [[nodiscard]] size_t home(const uint64_t key) const { return (size_t)((key * 0x9E3779B97F4A7C15ULL) >> shift); }
  void grow() {
    std::vector<Slot> old(2 * slots.size());
    std::swap(old, slots);
    mask = slots.size() - 1;
    shift--;
    num = 0;
    for (const auto& s : old) if (s.key != 0) insert(s.key, s.value);
  }
};

}  // namespace bdnnf
