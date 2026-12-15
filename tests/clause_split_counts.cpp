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

  // Two clauses joined only through hidden bit 6 when all visible bits
  // are false. Separate witnesses would incorrectly count that assignment.
  auto pair = [](unsigned n, unsigned k, const CNF& formula) {
    bool found = false;
    GanakInt::frontier::IntRing work;
    auto g = graph(n, formula);
    if (g.count(k, found, work) || found) throw std::runtime_error("expected a genuine pair");
    auto result = g.count(k, found, work, max_states, true);
    if (!found || !result || *result != brute(n, k, formula))
      throw std::runtime_error("two-clause count disagrees with enumeration");
  };
  pair(6, 5, {{1,2,3,4,5,6}, {1,2,3,4,5,-6}});
  pair(6, 4, {{1,2,3,4,5,6}, {1,2,3,4,-5,-6}});
  // Project the last four bits out of a saved MC 2024 Track 1 055
  // residual. The exact support has 80 assignments. Treating independent
  // witnesses as simultaneous would retain seven spurious assignments.
  pair(13, 9, {{-11,-12}, {1,-10}, {-3,10}, {9,-11}, {7,-12,13}, {5,-12,-13},
               {4,11}, {2,12,-13}, {-2,12,13}, {-5,-12,13}, {-6,-10}, {8,-13},
               {-1,11}, {10,12}});
  // Two distinct shared clauses across three blocks. Each block remains
  // connected to both others if either clause is removed. Two occurrences
  // of each local edge rule out a one-clause articulation inside a block.
  std::mt19937 random_pair(427);
  for (unsigned trial = 0; trial < 1000; ++trial) {
    const unsigned n = 6 + random_pair()%5;
    std::vector<int> vars(n);
    std::iota(vars.begin(), vars.end(), 1);
    std::shuffle(vars.begin(), vars.end(), random_pair);
    CNF input(2);
    auto sign = [&](int v) { return random_pair()%2 ? v : -v; };
    for (unsigned j = 0; j < n; ++j) {
      if (j < 3 || random_pair()%2) input[0].push_back(sign(vars[j]));
      if (j < 3 || random_pair()%2) input[1].push_back(sign(vars[j]));
      if (j < 3) continue;
      input.push_back({sign(vars[j-3]), sign(vars[j])});
      input.push_back({sign(vars[j-3]), sign(vars[j])});
    }
    std::shuffle(input.begin(), input.end(), random_pair);
    pair(n, random_pair()%(n+1), input);
  }
  // Exercise arbitrary-precision products and cumulative scan accounting.
  CNF shared(2, std::vector<int>(100));
  std::iota(shared[0].begin(), shared[0].end(), 1);
  std::iota(shared[1].begin(), shared[1].end(), 1);
  shared[1].back() *= -1;
  auto two = graph(100, shared);
  GanakInt::frontier::IntRing budget;
  if (two.count(100, found, budget, max_states, true) != (mpz_class(1) << 100)-2)
    throw std::runtime_error("wrong product");
  budget.units = max_work;
  if (two.count(99, found, budget, max_states, true))
    throw std::runtime_error("ignored work limit");
}
