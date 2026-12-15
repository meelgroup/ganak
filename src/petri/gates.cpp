#include "gates.hpp"
#include <cstdlib>

namespace Petri {
namespace {
using Clauses = std::vector<std::vector<int>>;
int idx(int lit) { return 2 * std::abs(lit) + int(lit < 0); }

// In (-z OR a OR b ...) & (z OR -a) & (z OR -b) ... & (z OR R),
// z has exactly one value for any assignment of the inputs. Its elimination
// leaves just (a OR b ... OR R). The same proof holds for signed z and
// signed inputs. One-way Tseitin implications do not suffice for counting.
bool fold(int out, Clauses& clauses, const Clauses& occ, std::vector<bool>& touched, unsigned max_width) {
    const auto& negative = occ[idx(-out)];
    const auto& positive = occ[idx(out)];
    if (negative.size()!=1 || positive.size()<3 || positive.size()>65) return false;
    const auto& def = clauses[negative.front()];
    if (def.size()!=positive.size() || touched[negative.front()]) return false;
    for (int c : positive) if (touched[c]) return false;
    int use = -1;
    std::vector<int> required;
    for (int x : def) if (x != -out) required.push_back(-x);
    for (int c : positive) {
        const auto& cl = clauses[c];
        if (cl.size()==2) {
            int other = cl[0] == out ? cl[1] : cl[0];
            auto hit = std::find(required.begin(),required.end(),other);
            if (hit != required.end()) {
                required.erase(hit);
                continue;
            }
        }
        if (use!=-1) return false;
        use = c;
    }
    if (!required.empty() || use<0 || clauses[use].size()+def.size()>max_width+1) return false;
    std::vector<int> merged;
    for (int x : clauses[use]) if (x!=out) merged.push_back(x);
    for (int x : def) if (x!=-out) merged.push_back(x);
    std::sort(merged.begin(),merged.end(),[](int a,int b){return std::abs(a)<std::abs(b);});
    for (size_t j=1;j<merged.size();++j)
        if (std::abs(merged[j-1])==std::abs(merged[j])) return false;
    touched[negative.front()]=true;
    clauses[negative.front()].clear();
    for (int c : positive) { touched[c]=true; clauses[c].clear(); }
    clauses[use]=std::move(merged);
    return true;
}
}

std::optional<Reduced> reduce_or_gates(uint32_t nv, Clauses clauses, const std::vector<bool>& neutral, unsigned max_width) {
    // All literals originate in Arjun's normalized, non-tautological clauses.
    // Keep input CNF and numbering untouched so any decline is reversible.
    if (max_width>256 || !nv || nv>65536 || clauses.size()>1000000 || neutral.size()!=nv) return {};
    for (const auto& c:clauses) {
        if (c.empty() || c.size()>max_width) return {};
        for (int x:c) if (!x || x < -int(nv) || x > int(nv)) return {};
    }
    std::vector<int> removed;
    std::vector<bool> eliminated(nv+1);
    size_t work=0;
    for (int pass=0;pass<64;++pass) {
        Clauses occ(2*(nv+1));
        work+=nv;
        for (size_t i=0;i<clauses.size();++i) {
            if ((work+=clauses[i].size())>16000000) return {};
            for (int x:clauses[i]) occ[idx(x)].push_back(int(i));
        }
        std::vector<bool> touched(clauses.size());
        size_t before=removed.size();
        for (int v=1; v<=int(nv); ++v) {
            if (!neutral[v-1] || eliminated[v]) continue;
            if (fold(v,clauses,occ,touched,max_width) || fold(-v,clauses,occ,touched,max_width)) {
                eliminated[v]=true;
                removed.push_back(v);
            }
        }
        if (removed.size()==before) break;
        std::erase_if(clauses, [](const auto& c){return c.empty();});
    }
    if (removed.empty()) return {};
    // Renumber every remaining variable, including unused ones. No existential
    // projection, missing free-variable factor or extra multiplicity.
    std::vector<int> compact(nv+1), original{0};
    for (int v=1;v<=int(nv);++v) if (!eliminated[v]) {
        compact[v]=int(original.size());
        original.push_back(v);
    }
    for (auto& cl:clauses) for (int& x:cl)
        x=(x<0 ? -1 : 1)*compact[std::abs(x)];
    return Reduced{std::move(clauses),std::move(original),std::move(removed)};
}

std::optional<Folded> fold_or_gates(uint32_t nv, Clauses clauses, const std::vector<bool>& neutral) {
    auto reduced=reduce_or_gates(nv,std::move(clauses),neutral);
    if (!reduced) return {};
    auto e=recognize(uint32_t(reduced->original.size()-1),reduced->clauses);
    if (!e) return {};
    for (int& x:e->literals)
        x=(x<0 ? -1 : 1)*reduced->original[std::abs(x)];
    return Folded{std::move(*e),std::move(reduced->removed)};
}
}
