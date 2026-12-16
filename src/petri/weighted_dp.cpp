// SPDX-License-Identifier: MIT
// Exact weighted counting on the decoded graph. No input syntax, variable
// numbers, instance names or expected counts are used by these algorithms.
#include "weighted_dp.hpp"
#include "weighted_data.hpp"

#include <algorithm>
#include <bit>
#include <bitset>
#include <map>
#include <numeric>
#include <vector>

namespace Petri {
namespace {
constexpr int max_rows = 256;
constexpr uint64_t mib = 1u << 20;
using Set = std::bitset<max_rows>;
using Mask = GanakInt::setcover::Mask;
using Rows = std::vector<int>;
using Values = std::vector<mpz_class>;
using Graph = std::vector<Set>;

struct Limit {};
void require(bool ok) {
    if (!ok) throw Limit{};
}

size_t bytes(size_t width) { return 48 + (width + 7) / 8; }

struct Data : Weights {
    const Problem& p;
    Graph adj;

    Data(const Instance& in,Deadline end) : Weights(in,end), p(in.p), adj(conflicts<max_rows>(p)) {}

    auto& pair(int v, int j) const { return w[v * p.q + j]; }
};

std::vector<Rows> components(const Graph& graph, const Rows& rows, bool opposite) {
    std::vector<Rows> parts;
    Set free;
    for (int v : rows) free.set(v);
    for (int first : rows) if (free[first]) {
        free.reset(first);
        auto& c = parts.emplace_back(1, first);
        for (size_t k = 0; k < c.size(); ++k) {
            const Set& neighbors = graph[c[k]];
            for (int v : rows) if (free[v] && neighbors[v] != opposite) {
                free.reset(v);
                c.push_back(v);
            }
        }
    }
    return parts;
}

// A cograph is recursively either a disjoint union or a complete join.
// Every entry tracks an EXACT set of labels used in a whole subtree.
struct Tree {
    int leaf = -1;
    bool join = false;
    std::vector<Tree> children;
};

Tree decompose(const Data& d, const Rows& rows, size_t& joins) {
    d.poll();
    Tree t;
    if (rows.size() == 1) {
        t.leaf = rows.front();
        return t;
    }
    for (bool join : {false,true}) {
        auto parts = components(d.adj,rows,join);
        if (parts.size() <= 1) continue;
        t.join = join;
        if (join) joins += parts.size() - 1;
        // First child needs no retained sibling table. Every other child has
        // at most half the rows, bounding the number of simultaneous arrays.
        std::sort(parts.begin(),parts.end(),[](const Rows& a,const Rows& b) {
            return a.size() > b.size();
        });
        for (const auto& c : parts) t.children.push_back(decompose(d,c,joins));
        return t;
    }
    throw Limit{};
}

void zeta(const Data& d,Values& a, bool inverse) {
    for (size_t s = 1; s < a.size(); s *= 2) {
        d.poll();
        for (size_t base = 0; base < a.size(); base += 2*s)
            for (size_t i = base; i < base+s; ++i) {
                if (inverse) a[i+s] -= a[i];
                else a[i+s] += a[i];
            }
    }
}

Values cograph_table(const Data& d, const Tree& t) {
    d.poll();
    const unsigned size = 1u << d.p.q;
    if (t.leaf >= 0) {
        Values a(size);
        for (unsigned s=1;s<size;++s) {
            if (!(s&1023)) d.poll();
            if (!(s&d.p.eligible[t.leaf])) continue;
            a[s] = 1;
            for (int j = 0; j < d.p.q; ++j)
                a[s] *= d.pair(t.leaf,j)[(s >> j) & 1u];
        }
        return a;
    }
    Values a = cograph_table(d,t.children.front());
    if (!t.join) zeta(d,a,false);
    for (size_t i = 1; i < t.children.size(); ++i) {
        Values b = cograph_table(d,t.children[i]);
        if (t.join) {
            // Complete cross conflicts require disjoint nonempty supports.
            Values c(size);
            unsigned visits=0;
            for (unsigned u = 1; u < size; ++u) if (a[u] != 0) {
                unsigned available = (size-1) ^ u;
                for (unsigned v = available; v; v = (v-1) & available) {
                    if (!(++visits&1023)) d.poll();
                    if (b[v] != 0)
                        mpz_addmul(c[u|v].get_mpz_t(),a[u].get_mpz_t(),b[v].get_mpz_t());
                }
            }
            a.swap(c);
        } else {
            // Overlaps allowed. Zeta transform turns OR convolution into a product.
            zeta(d,b,false);
            for (unsigned k=0;k<size;++k) {
                if (!(k&255)) d.poll();
                a[k]*=b[k];
            }
        }
    }
    if (!t.join) zeta(d,a,true);
    return a;
}

mpz_class cograph(const Data& d, const Rows& rows) {
    int q = d.p.q;
    require(q <= 14);
    size_t joins = 0;
    Tree plan = decompose(d,rows,joins);
    uint64_t pairs = 1;
    for (int j = 0; j < q; ++j) pairs *= 3;
    uint64_t size = 1u << q;
    require(joins*pairs + 3*rows.size()*q*size <= 60000000);
    require(size*bytes(d.total_bits+q)*12 <= 160*mib);
    Values a = cograph_table(d,plan);
    return std::accumulate(a.begin(),a.end(),mpz_class(0));
}

// One column chooses an independent set. A zero false weight makes a
// place mandatory. Preselect all such places before any exact divisions.
struct Column {
    Set must, blocked;
    mpz_class unit = 1; // true weights of mandatory places and false of all others
    Column(const Data& d, int j) {
        for (int u = 0; u < d.p.n; ++u) {
            const auto& w = d.pair(u,j);
            if (w[0] == 0) {
                must.set(u);
                blocked |= d.adj[u];
                unit *= w[1];
            } else unit *= w[0];
        }
        if ((must & blocked).any()) unit = 0;
        blocked |= must;
    }
};

// For a group of rows, compute the mass of all independent subsets of a
// specified mask. Memoize only the requested subproblems (important for
// columns having few eligibility constraints). Fixed outside rows stay false.
struct Subsets {
    const Data& d;
    const Rows& rows;
    Values memo;
    std::vector<unsigned char> ready;
    std::vector<unsigned> conflict;
    unsigned allowed = 0, required = 0, eligible = 0;
    int slot = 0;
    unsigned visits=0;
    Subsets(const Data& data, const Rows& group)
        : d(data), rows(group), conflict(rows.size()) {
        d.grow(memo,1u<<rows.size());
        ready.resize(memo.size());
        for (size_t i = 0; i < rows.size(); ++i)
            for (size_t k = 0; k < rows.size(); ++k)
                if (d.adj[rows[i]][rows[k]]) conflict[i] |= 1u << k;
    }
    void initialize(int j, const Column& col) {
        slot = j;
        allowed = required = eligible = 0;
        for (size_t k = 0; k < rows.size(); ++k) {
            const int v = rows[k];
            if (!col.blocked[v]) allowed |= 1u << k;
            if (col.must[v]) required |= 1u << k;
            if ((d.p.eligible[v] >> j) & 1) eligible |= 1u << k;
        }
        std::fill(ready.begin(),ready.end(),0);
        ready[0] = 1;
        memo[0] = col.unit;
    }
    const mpz_class& mass(unsigned s) {
        if (ready[s]) return memo[s];
        if (!(++visits&1023)) d.poll();
        ready[s] = 1;
        const int i = std::countr_zero(s);
        const unsigned rest = s & (s-1);
        const auto& w = d.pair(rows[i],slot);
        // Every term in the include branch still contains w[0] for this row.
        const auto& include = mass(rest & ~conflict[i]);
        auto& out = memo[s];
        mpz_divexact(out.get_mpz_t(),include.get_mpz_t(),w[0].get_mpz_t());
        out *= w[1];
        out += mass(rest);
        return out;
    }
};

// Inclusion-exclusion over row requirements. Introducing a failed row
// removes it only from its eligible labels. Choose a slot order that delays
// the growth of the table and keep previous entries in its low-order bits.
mpz_class by_subset(const Data& d) {
    const int n = d.p.n;
    require(n <= 21);
    Rows order;
    std::vector<int> slots(d.p.q);
    std::iota(slots.begin(),slots.end(),0);
    std::vector<Set> hits(d.p.q);
    for (int j : slots)
        for (int i = 0; i < n; ++i) if ((d.p.eligible[i] >> j) & 1) hits[j].set(i);
    std::stable_sort(slots.begin(),slots.end(),[&](int a, int b) {
        return hits[a].count() < hits[b].count();
    });
    Set seen;
    std::vector<unsigned> sizes;
    size_t work = 0;
    for (int j : slots) {
        for (int u = 0; u < n; ++u) if (hits[j][u] && !seen[u]) {
            order.push_back(u);
            seen.set(u);
        }
        sizes.push_back(1u << order.size());
        work += sizes.back();
    }
    require(work <= 20000000);
    size_t previous = sizes.size() < 2 ? 1 : sizes[sizes.size()-2];
    require((1u << n)*(bytes(d.column_bits)+1) + previous*bytes(d.total_bits) <= 360*mib);

    Subsets table(d,order);
    Values products(1,mpz_class(1));
    products.reserve(previous);
    mpz_class result = 0;
    for (size_t k = 0; k < slots.size(); ++k) {
        int j = slots[k];
        Column col(d,j);
        if (col.unit == 0) return 0;
        table.initialize(j,col);
        bool last = k+1 == slots.size();
        unsigned old_mask = unsigned(products.size())-1;
        if (!last) d.grow(products,sizes[k]);
        // Descending order preserves old entries until their last use.
        for (unsigned s = sizes[k]; s-- > 0;) {
            if (!(s&511)) d.poll();
            unsigned omit = s & table.eligible;
            if (omit & table.required) {
                if (!last) products[s] = 0;
                continue;
            }
            const auto& prior = products[s & old_mask];
            const auto& value = table.mass(table.allowed & ~omit);
            if (!last) products[s] = prior * value;
            else if (std::popcount(s) & 1)
                mpz_submul(result.get_mpz_t(),prior.get_mpz_t(),value.get_mpz_t());
            else mpz_addmul(result.get_mpz_t(),prior.get_mpz_t(),value.get_mpz_t());
        }
    }
    return result;
}

// When the compatibility graph splits into small components, a nonempty
// independent set belongs to exactly one component. The column total is
// the sum of those nonempty masses plus the all-false assignment once.
// Introduce failed row subsets one component at a time. Keys store current
// column totals; drop a label (multiplying by its total) once no future
// component has an eligible row for it. No prefix order is assumed.
mpz_class by_join(const Data& d, const Rows& rows) {
    auto groups = components(d.adj,rows,true);
    require(groups.size() > 1);
    size_t cells = 0;
    for (const auto& c : groups) {
        require(c.size() <= 14);
        cells += (1u << c.size()) * d.p.q;
    }
    require(cells <= 3000000);
    auto active = [&](const Rows& c) {
        Mask m = 0;
        for (int v : c) m |= d.p.eligible[v];
        return std::popcount(m);
    };
    std::stable_sort(groups.begin(),groups.end(),[&](const Rows& a,const Rows& b) {
        return active(a) > active(b);
    });

    std::vector<Column> columns;
    std::vector<int> slots(d.p.q), last(d.p.q,-1);
    std::iota(slots.begin(),slots.end(),0);
    Values total(d.p.q);
    for (int j : slots) {
        const auto& col = columns.emplace_back(d,j);
        if (col.unit == 0) return 0;
        if (col.must.none()) total[j] = col.unit;
    }
    // Compute the unrestricted totals before introducing any omissions.
    for (size_t i = 0; i < groups.size(); ++i) {
        Subsets table(d,groups[i]);
        for (int j : slots) {
            const auto& col = columns[j];
            table.initialize(j,col);
            if (table.eligible) last[j] = int(i);
            if (size_t(std::popcount(table.required)) != col.must.count()) continue;
            total[j] += table.mass(table.allowed);
            if (col.must.none()) total[j] -= col.unit;
        }
    }
    std::stable_sort(slots.begin(),slots.end(),[&](int a, int b) {
        return last[a] > last[b];
    });
    Values initial;
    for (int j : slots) initial.push_back(total[j]);
    std::map<Values,mpz_class> states;
    states.emplace(std::move(initial),1);
    uint64_t work = 0;
    for (size_t i = 0; i < groups.size(); ++i) {
        d.poll();
        const size_t width = slots.size();
        const size_t keep = size_t(std::count_if(slots.begin(),slots.end(),[&](int j) {
            return last[j] > int(i);
        }));
        const auto& g = groups[i];
        unsigned count = 1u << g.size();
        size_t delta_bytes = count * (96 + width*bytes(d.column_bits+1));
        require(delta_bytes <= 64*mib);
        // Equal changes under the current set of labels are interchangeable.
        std::map<Values,long> changes;
        {
            Subsets table(d,g);
            std::vector<Values> deltas(count);
            for (unsigned j=0;j<count;++j) {
                if (!(j&63)) d.poll();
                deltas[j].resize(width);
            }
            for (size_t k = 0; k < width; ++k) {
                d.poll();
                int j = slots[k];
                const auto& col = columns[j];
                table.initialize(j,col);
                if (!table.eligible || size_t(std::popcount(table.required)) != col.must.count()) continue;
                const auto& all = table.mass(table.allowed);
                for (unsigned s = 1; s < count; ++s) {
                    const unsigned omit = s & table.eligible;
                    if (omit & table.required) deltas[s][k] = -all;
                    else if (omit & table.allowed) deltas[s][k] = table.mass(table.allowed & ~omit) - all;
                }
            }
            for (unsigned s=0;s<count;++s) {
                if (!(s&511)) d.poll();
                changes[std::move(deltas[s])] += (std::popcount(s) & 1) ? -1 : 1;
            }
        }
        std::erase_if(changes,[](const auto& a) { return a.second == 0; });
        work += uint64_t(states.size()) * changes.size() * width;
        require(work <= 35000000);
        const size_t key_bytes = 112 + keep*bytes(d.column_bits+1) + bytes(d.total_bits+d.p.n);
        const size_t cap = std::min<size_t>(120000, 88*mib/key_bytes);
        std::map<Values,mpz_class> next;
        Values key(keep);
        mpz_class coeff;
        unsigned visits=0;
        for (const auto& [state,weight] : states)
            for (const auto& [change,sign] : changes) {
                if (!(++visits&255)) d.poll();
                coeff = weight * sign;
                for (size_t j = keep; j < width; ++j) coeff *= state[j] + change[j];
                if (coeff == 0) continue;
                for (size_t j = 0; j < keep; ++j) key[j] = state[j] + change[j];
                next[key] += coeff;
                require(next.size() <= cap);
            }
        std::erase_if(next,[](const auto& a) { return a.second == 0; });
        if (next.empty()) return 0;
        slots.resize(keep);
        states.swap(next);
    }
    return states.begin()->second;
}

} // namespace

std::optional<mpq_class> weighted_dp(const Instance& in, std::string& method,Deadline end) {
    try {
        Data d(in,end);
        d.poll();
        if (d.scale == 0) {
            method = "zero-pair";
            return mpq_class(0);
        }
        Rows rows(d.p.n);
        std::iota(rows.begin(),rows.end(),0);
        mpz_class sum;
        try {
            sum = cograph(d,rows);
            method = "cotree";
        } catch (const Limit&) {
            try {
                d.poll();
                sum = by_join(d,rows);
                method = "join";
            } catch (const Limit&) {
                d.poll();
                sum = by_subset(d);
                method = "subset";
            }
        }
        mpq_class value=mpq_class(sum)*d.scale;
        d.poll();
        return value;
    } catch (const Limit&) {
        return std::nullopt;
    } catch (const GanakInt::setcover::Decline&) {
        return std::nullopt;
    } catch (const std::bad_alloc&) {
        return std::nullopt;
    }
}

} // namespace Petri
