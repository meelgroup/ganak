// SPDX-License-Identifier: MIT

#pragma once

#include <utility>
#include <vector>

namespace GanakInt {

// --certify with Arjun: an arc with literals of equivalent projected vars, or with a child for a free var that stands
// for several of them. The proof uses the arc without those, and derives them from the rest.
// Literals are in the input's numbering.
struct MergedArc {
  std::vector<int> firsts;                                 // the literals to keep
  std::vector<int> kids;                                   // the children to keep
  std::vector<std::pair<int, int>> equiv;                  // a literal to keep, and one equivalent to it
  std::vector<std::pair<int, std::vector<int>>> free_ors;  // the child, and the literals of its first arc
};

}
