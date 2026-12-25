// SPDX-License-Identifier: MIT

// Unit test of packed components (--prob 0) and their hashes: equal if and only if the components are.

#include <iostream>
#include <memory>
#include <numeric>
#include <vector>

#include "components/difference_packed_comp.hpp"
#include "components/hashed_comp.hpp"

using namespace GanakInt;

namespace {
using Ids = std::vector<uint32_t>;
struct Content { Ids vars, cls; };

struct CompFree { void operator()(Comp* c) const { free_comp(c); } };
using CompPtr = std::unique_ptr<Comp, CompFree>;

CompPtr comp(const Content& c) {
  CompPtr r(reserve_comp_space(c.vars.size(), c.cls.size()));
  for (const uint32_t v : c.vars) r->add_var(v);
  r->close_vars_data();
  for (const uint32_t cl : c.cls) r->add_cl(cl);
  r->close_cls_data();
  return r;
}

Ids range(uint32_t from, uint32_t to) {
  Ids r(to - from + 1);
  std::iota(r.begin(), r.end(), from);
  return r;
}
}  // namespace

int main() {
  constexpr uint32_t max_var = (1U << 20) - 1, max_cl = 1U << 20;
  BPCSizes bpc{};
  bpc.calcPackSize(max_var, max_cl);
  std::vector<Content> all;
  for (const Ids& vars : {Ids{1}, Ids{2}, Ids{1, 2}, Ids{1, 3}, Ids{1, 2, 3}, Ids{1, max_var}, Ids{max_var}, range(1, 32), range(1, 33), range(2, 34), range(1, 5000)})
    for (const Ids& cls : {Ids{}, Ids{1}, Ids{2}, Ids{1, 2}, Ids{1, 2, 3}, Ids{1, 2, 4}, Ids{1, max_cl}, Ids{max_cl}, range(1, 64), range(1, 65), range(1, 5000)})
      all.push_back({vars, cls});

  std::vector<DiffPackedComp> packed(all.size()), again(all.size());
  std::vector<HashVal> hash(all.size());
  int failures = 0;
  auto check = [&](bool ok, const char* what, size_t i, size_t j) {
    if (ok) return;
    failures++;
    std::cerr << "FAILED: " << what << ":";
    for (const size_t k : {i, j}) std::cerr << "  " << all[k].vars.size() << " vars from " << all[k].vars[0] << ", " << all[k].cls.size() << " clauses";
    std::cerr << "\n";
  };
  for (size_t i = 0; i < all.size(); i++) {
    const auto c = comp(all[i]);
    hash[i] = packed[i].set_comp(*c, 1, bpc);
    check(again[i].set_comp(*c, 1, bpc) == hash[i], "the same hash again", i, i);
    check(HashedComp::set_comp(*c, 1, bpc) == hash[i], "the same hash without the content", i, i);
    check(HashedComp::set_comp(*c, 2, bpc) != hash[i], "another hash with another seed", i, i);
  }
  for (size_t i = 0; i < all.size(); i++) for (size_t j = 0; j < all.size(); j++) {
    check(packed[i].equals(again[j]) == (i == j), "packed equal only if the same", i, j);
    check((hash[i] == hash[j]) == (i == j), "hash equal only if the same", i, j);
  }
  for (auto* ps : {&packed, &again}) for (auto& p : *ps) p.release();
  if (failures == 0) std::cout << "OK\n";
  return failures != 0;
}
