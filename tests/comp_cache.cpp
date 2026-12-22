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

// Unit test of the component cache as --certify uses it: entries whose lemma does not apply are passed over,
// a comp can have several, and each keeps its circuit node through eviction and removal.

#include <algorithm>
#include <iostream>
#include <memory>
#include <vector>

#include "components/comp_cache.hpp"
#include "components/difference_packed_comp.hpp"
#include "components/hashed_comp.hpp"

using namespace GanakInt;

namespace {
constexpr uint32_t num = 300;
int failures = 0;

void check(bool ok, const char* what) {
  if (ok) return;
  std::cerr << "FAILED: " << what << "\n";
  failures++;
}

struct CompFree { void operator()(Comp* c) const { free_comp(c); } };
using CompPtr = std::unique_ptr<Comp, CompFree>;

CompPtr comp(uint32_t i) {
  CompPtr c(reserve_comp_space(2, 1));
  c->add_var(i + 1);
  c->add_var(i + 2);
  c->close_vars_data();
  c->add_cl(i + 1);
  c->close_cls_data();
  return c;
}

// Node 1000 * copy + i is the one of comp i, whose count is i + 1
template <class Packed> struct Test {
  CounterConfiguration conf;
  FG fg = std::make_unique<ArjunNS::FGenMpz>();
  DataAndStatistics stats{conf, fg};
  BPCSizes bpc{};
  CompPtr super{reserve_comp_space(num + 10, num + 10)};
  std::vector<Comp*> stack;
  std::unique_ptr<CompCacheIF> cache;
  std::vector<int> offered;

  Test() {
    conf.verb = 0;
    stats.max_cache_size_bytes = 1ULL << 30;
    bpc.calcPackSize(num + 10, num + 10);
    super->create_init_comp(num + 10, num + 10, 0);
    cache = std::make_unique<CompCache<CacheableComp<Packed>>>(stats, conf, *fg);
    stack.push_back(super.get());
    cache->init(*super, 1, bpc, &stack);
  }

  CacheEntryID add(uint32_t i, int copy, bool deletable = true) {
    const auto c = comp(i);
    cache->set_probe(*c, 1, bpc);
    const auto id = cache->add_probe(2, *super);
    finish(id, i, copy, deletable);
    return id;
  }
  void finish(CacheEntryID id, uint32_t i, int copy, bool deletable) {
    const FF cnt = std::make_unique<ArjunNS::FMpz>((int)i + 1);
    cache->store_value(id, cnt);
    cache->set_compile_node(id, 1000 * copy + (int)i);
    if (deletable) cache->make_entry_deletable(id);
  }

  // the node of the hit with that copy (0: any, -1: none will do), or 0
  int find(uint32_t i, int copy) {
    offered.clear();
    cache->node_usable = [&](int node) {
      offered.push_back(node);
      return copy == 0 || node / 1000 == copy;
    };
    const auto c = comp(i);
    cache->set_probe(*c, 1, bpc);
    StackLevel top(0, 1, true, 0, fg);
    int node = 0;
    if (!cache->find_probe_and_incorporate_cnt(top, 2, &node)) return 0;
    check(*top.val_or_zero(false) == ArjunNS::FMpz((int)i + 1), "a hit has the count of its comp");
    return node;
  }

  void run() {
    // the newest are evicted first: leaves comps with both entries, one and none
    for (uint32_t i = 0; i < num; i++) {
      add(i, 1);
      if (i % 4 == 0) add(i, 2);
    }
    for (uint32_t i = 2; i < num; i += 4) add(i, 2);
    for (uint32_t i = 0; i < num; i++) {
      const bool two = i % 2 == 0;
      check(find(i, 1) == 1000 + (int)i, "the first entry is found");
      check(find(i, 2) == (two ? 2000 + (int)i : 0), "the second entry is found when the first is refused");
      check(find(i, -1) == 0, "no hit if every entry is refused");
      check(offered.size() == (two ? 2u : 1u), "every entry of the comp is offered, and no other");
    }

    // still being counted during the eviction: the entry must stay, under its new number
    auto open = comp(num);
    cache->set_probe(*open, 1, bpc);
    open->set_id(cache->add_probe(2, *super));
    const auto old_id = open->id();
    stack.push_back(open.get());
    stats.max_cache_size_bytes = stats.cache_bytes_memory_usage() - stats.cache_bytes_memory_usage() / 100;
    const auto before = stats.num_cache_dels;
    while (stats.num_cache_dels == before && cache->get_num_entries_used() < 100000) add(num + 1, 1);
    stats.max_cache_size_bytes = 1ULL << 30;
    check(stats.num_cache_dels > before, "something was evicted");
    check(open->id() < old_id, "the open comp was renumbered");
    finish(open->id(), num, 3, true);
    stack.pop_back();
    check(find(num, 0) == 3000 + (int)num, "the open comp gets its node after the eviction");

    uint32_t gone = 0, one = 0, both = 0;
    for (uint32_t i = 0; i < num; i++) {
      find(i, -1);
      for (const int n : offered) check(n % 1000 == (int)i, "an entry keeps its own node");
      const auto left = offered.size();
      gone += left == 0;
      one += left == 1;
      both += left == 2;
      const auto had = offered;
      for (const int n : had) check(find(i, n / 1000) == n, "what survived can still be chosen");
    }
    check(gone > 0 && one > 0 && both > 0, "comps with none, one and both entries left");

    // removal from the end, then its numbers are used again
    const auto from = add(num + 2, 1);
    add(num + 3, 1);
    cache->remove_from(from);
    check(find(num + 2, 0) == 0 && find(num + 3, 0) == 0, "removed entries are not found");
    check(add(num + 3, 4) == from, "the number is used again");
    check(find(num + 3, 0) == 4000 + (int)num + 3, "with the new node");
  }
};

// The size of an entry decides when to evict: it must not depend on the heap's history
void same_size() {
  constexpr uint32_t n = 20000;
  const CompPtr c(reserve_comp_space(n, 0));
  c->create_init_comp(n, 0, 0);
  BPCSizes bpc{};
  bpc.calcPackSize(n, 0);
  DiffPackedComp fresh;
  fresh.set_comp(*c, 1, bpc);
  const auto want = fresh.comp_bytes();
  // holes for malloc to reuse, 16 bytes too big
  std::vector<void*> holes, walls;
  for (int i = 0; i < 64; i++) {
    holes.push_back(std::malloc(want + 8));
    walls.push_back(std::malloc(64));
  }
  for (void* p : holes) std::free(p);
  std::vector<DiffPackedComp> again(32);
  for (auto& a : again) {
    a.set_comp(*c, 1, bpc);
    check(a.comp_bytes() == want, "the size of an entry depends only on its content");
  }
  for (auto& a : again) a.release();
  for (void* p : walls) std::free(p);
  fresh.release();
}
}  // namespace

int main() {
  same_size();
  Test<DiffPackedComp>().run();
  Test<HashedComp>().run();
  if (failures) return 1;
  std::cout << "OK\n";
  return 0;
}
