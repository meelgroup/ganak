// SPDX-License-Identifier: MIT

// Finds blocks of variables that share only a few clauses, counts them, and writes the count proof
// (rule `i`). The proof has the order of the variables, lean/Certify/Blocks.lean does the counting again.

#include "blocks_proof.hpp"
#include "../circuit/disjoint_sets.hpp"
#include "../count_proof/problem.hpp"
#include "selector_sweep.hpp"

#include <algorithm>
#include <map>
#include <tuple>

namespace GanakInt::selector {
namespace {

// The variables of each block, pair by pair and then the selectors. The order comes from the
// pairs' places in the rows, so that equal blocks look the same to the checker.
std::vector<std::vector<int>> find_blocks(const circuit::Formula &f, const circuit::Clauses &clauses) {
    std::vector<uint8_t> chooses(f.n + 1);
    for (const auto &c : clauses)
        if (c.size() == 2 && (c[0] < 0) != (c[1] < 0)) chooses[-std::min(c[0], c[1])] = 1;
    circuit::DisjointSets sets(f.n + 1);
    std::vector<int> row(f.n + 1), partner(f.n + 1);
    int rows = 0;
    for (const auto &c : clauses) {
        if (std::all_of(c.begin(), c.end(), [&](int l) { return l > 0 && chooses[l]; })) {
            ++rows;
            for (int l : c) row[l] = rows;
            continue;
        }
        if (c.size() == 2 && c[0] > 0 && c[1] > 0) {
            partner[c[0]] = c[1];
            partner[c[1]] = c[0];
        }
        for (int l : c) sets.join(std::abs(l), std::abs(c[0]));
    }
    std::vector<Word> in(f.n + 1); // the rows whose selector in the block needs the variable
    for (const auto &c : clauses)
        if (c.size() == 2 && (c[0] < 0) != (c[1] < 0)) in[std::max(c[0], c[1])] |= Word{1} << (row[-std::min(c[0], c[1])] - 1);
    // In a pair, the variable of the first row comes first.
    auto key = [&](int v) {
        if (row[v]) return std::tuple(row[v], Word{0}, 0, 0);
        const bool first = in[v] & 1;
        return std::tuple(0, first ? in[v] : in[partner[v]], first ? v : partner[v], int(!first));
    };
    std::map<int, std::vector<int>> blocks;
    for (int v = 1; v <= int(f.n); ++v) blocks[sets.find(v)].push_back(v);
    std::vector<std::vector<int>> out;
    for (auto &[_, b] : blocks) {
        std::sort(b.begin(), b.end(), [&](int x, int y) { return key(x) < key(y); });
        out.push_back(std::move(b));
    }
    return out;
}

} // namespace

std::optional<circuit::CountProof> prove_blocks(const circuit::Formula &f, circuit::Budget &budget, std::string &detail) {
    detail = "selector blocks";
    if (!Encoding::fits(f.n, f.clauses.size())) return {};
    circuit::Clauses clauses = f.clauses;
    std::vector<int> marks(f.n + 1);
    Encoding encoding(f.n);
    std::erase_if(clauses, [&](auto &c) { return !circuit::normalize_clause(c, marks); });
    for (const auto &c : clauses)
        if (!encoding.add(c)) return {};
    RootStats stats;
    const auto count = encoding.solve(&stats, std::min<uint64_t>(budget.remaining(), 250000000));
    budget.charge(stats.work);
    if (!count) return {};
    circuit::CountProof proof{*count, count_proof::keep_all(f.clauses.size())};
    const auto blocks = find_blocks(f, clauses);
    proof.text += "i ";
    count_proof::word(proof.text, blocks.size());
    for (const auto &b : blocks) {
        for (int v : b) count_proof::word(proof.text, v);
        proof.text += "0 ";
    }
    proof.text.back() = '\n';
    detail += " blocks=" + std::to_string(stats.blocks) + " rows=" + std::to_string(stats.rows);
    return proof;
}

} // namespace GanakInt::selector
