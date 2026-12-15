#include "src/clause_split.hpp"
#include <numeric>
#include <random>
#include <stdexcept>

using namespace GanakInt::clause_split;
using CNF = std::vector<std::vector<int>>;

static Graph graph(unsigned n, const CNF& formula) {
  Graph g(n, formula.size());
  for (unsigned i = 0; i < formula.size(); ++i)
    for (int l : formula[i])
      if (!g.add(i, std::abs(l)-1, l > 0)) throw std::runtime_error("invalid test formula");
  return g;
}

static unsigned brute(unsigned n, unsigned counted, const CNF& formula) {
  std::vector<bool> seen(1u << counted);
  for (unsigned x = 0; x < (1u << n); ++x) {
    auto satisfied = [x](const auto& c) {
      return std::any_of(c.begin(), c.end(), [x](int l) {
        return bool(x & (1u << (std::abs(l)-1))) == (l > 0);
      });
    };
    if (std::all_of(formula.begin(), formula.end(), satisfied))
      seen[x & (seen.size()-1)] = true;
  }
  return std::count(seen.begin(), seen.end(), true);
}

static void check(unsigned n, unsigned counted, const CNF& formula) {
  GanakInt::frontier::IntRing work;
  bool found = false;
  auto result = graph(n, formula).count(counted, found, work);
  if (!found || !result || *result != brute(n, counted, formula))
    throw std::runtime_error("clause split disagrees with enumeration");
}

int main() {
  // For a fixed prefix, both satisfying and falsifying extensions can exist.
  check(6, 3, {{1,4}, {2,5}, {3,6}, {-4,-5,-6}});
  check(6, 6, {{1,4}, {2,5}, {3,6}, {-4,-5,-6}, {1}, {-1}});

  bool found;
  GanakInt::frontier::IntRing work;
  auto cycle = graph(4, {{1,2}, {2,3}, {3,4}, {4,1}});
  if (cycle.count(4, found, work) || found) throw std::runtime_error("cycle has no cut");
  auto limited = graph(6, {{1,2}, {2,3}, {4,5}, {5,6}, {3,4}});
  if (limited.count(6, found, work, 1) || !found) throw std::runtime_error("ignored state limit");

  // Removing the only clause leaves 100 free variables in singleton blocks.
  CNF single(1, std::vector<int>(100));
  std::iota(single.front().begin(), single.front().end(), 1);
  auto wide = graph(100, single);
  if (wide.count(100, found, work) != (mpz_class(1) << 100)-1 ||
      wide.count(20, found, work) != (1u << 20))
    throw std::runtime_error("wrong count for a wide clause");

  std::mt19937 rng(146);
  for (unsigned trial = 0; trial < 500; ++trial) {
    const unsigned n = 6 + rng()%7;
    std::vector<int> vars(n);
    std::iota(vars.begin(), vars.end(), 1);
    std::shuffle(vars.begin(), vars.end(), rng);
    auto lit = [&](unsigned i) { return rng()%2 ? vars[i] : -vars[i]; };
    CNF formula;
    std::vector<int> shared;
    for (unsigned i = 0; i < n;) {
      const unsigned end = std::min(n, i + 1 + unsigned(rng()%3));
      shared.push_back(lit(i));
      for (unsigned j = i+1; j < end; ++j) {
        formula.push_back({lit(j-1), lit(j)});
        if (rng()%2) formula.push_back({lit(i), lit(j)});
        if (rng()%2) shared.push_back(lit(j));
      }
      i = end;
    }
    formula.push_back(shared);
    std::shuffle(formula.begin(), formula.end(), rng);
    check(n, n, formula);
    check(n, rng()%n, formula);
  }
}
