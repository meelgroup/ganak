// SPDX-License-Identifier: MIT
#pragma once
#include "generic.hpp"
#include "../../selector_sweep.hpp"

namespace Structural::witness {
// Reuse Ganak's existing small-row tables and hull search even under
// signed permutations. The bridge decoder has proved that each row has
// at most one selector in each component and retained ALL private clauses.
// Reconstruct the CNF up to a bijection of signed variables. The polarity
// inferred from unguarded binary clauses need not be unique. The original
// selector decoder independently verifies the entire reconstructed CNF.
inline Result oriented_tables(unsigned nv, size_t nc, const generic::Layout& layout,
                              unsigned blocks, std::string& method) {
    using namespace GanakInt::selector;
    if (!Encoding::fits(nv,nc) ||
        !((layout.rows<=20 && blocks<=8) || (layout.rows<=32 && blocks<=3))) return {};
    Encoding enc(nv);
    std::vector<std::vector<int>> rows(layout.rows);
    unsigned next=0;
    size_t written=0;
    for (const auto& entry:layout.parts) {
        const auto& part=entry.second;
        std::vector<int> id(part.local.size()+1),active;
        for (size_t j=1;j<id.size();++j) id[j]=int(++next);
        for (unsigned row:part.rows) {
            active.push_back(int(++next));
            rows[row].push_back(active.back());
        }
        // In a paired-coordinate encoding, the unconditional binary
        // disjunctions specify the two positive literals of each pair.
        for (const auto& g:part.guards) if (g.active<0 && g.terms.size()==2) {
            for (int t:g.terms) {
                int& x=id[std::abs(t)];
                x=(t<0?-1:1)*std::abs(x);
            }
        }
        for (const auto& g:part.guards) {
            std::vector<int> c;
            if (g.active>=0) c.push_back(-active[g.active]);
            for (int t:g.terms) c.push_back((t<0?-1:1)*id[std::abs(t)]);
            if (!enc.add(c)) return {};
            ++written;
        }
    }
    if (next!=nv || written+rows.size()!=nc) return {};
    for (const auto& row:rows) if (!enc.add(row)) return {};
    RootStats stats;
    auto answer=enc.solve(&stats);
    if (answer) method=std::string("oriented-")+stats.method;
    return answer;
}
} // namespace Structural::witness
