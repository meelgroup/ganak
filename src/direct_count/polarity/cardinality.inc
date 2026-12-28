// SPDX-License-Identifier: MIT
// A symmetric global constraint need not connect all the bags in a join
// tree. Carry a polynomial whose exponent counts the true internal bits.
// Shared bits enter the exponent once, when both children can forget them.
struct CardPlan {
    struct Step {
        u64 scope; // unconditioned boundary of a subtree
        u32 left, right, internal;
    };
    u32 global = 0, shared = 0, loose = 0;
    std::vector<u32> factor, order;
    std::vector<Step> tree;
    bool valid() const { return !tree.empty(); }
};

// The largest function is the global constraint; every other one is a
// factor over its bits or a forced visible bit. Fill the factors, the
// shared bits first in plan.order, and for each factor its shared-bit mask
// and number of private bits. False: not the shape.
bool card_factors(const Problem &p, const std::vector<u32> &position, u32 nx, CardPlan &plan,
                  std::vector<u64> &masks, std::vector<u32> &priv) {
    if (nx > 512 || p.functions.size() < 3) return false;
    const auto &fs = p.functions;
    for (u32 j = 1; j < fs.size(); j++)
        if (fs[j].support.size() > fs[plan.global].support.size()) plan.global = j;
    const auto &global = fs[plan.global];
    if (global.gates.empty() || 2 * global.support.size() < nx) return false;
    std::vector<u32> users(p.n + 1, UINT32_MAX);
    for (u32 v : global.support) users[v] = 0;
    u32 fixed = 0;
    for (u32 j = 0; j < fs.size(); j++) {
        if (j == plan.global) continue;
        const auto &f = fs[j];
        // Propagation records forced visible bits as disjoint unary tests.
        if (f.support.size() == 1 && users[f.support[0]] == UINT32_MAX && f.gates.empty()
            && !f.tests.empty() && p.clauses[f.tests[0]].size() == 1) {
            fixed++;
            continue;
        }
        if (plan.factor.size() >= 11 || f.support.empty()) return false;
        for (u32 v : f.support) {
            if (users[v] == UINT32_MAX) return false;
            users[v] |= 1u << plan.factor.size();
        }
        plan.factor.push_back(j);
    }
    const u32 m = plan.factor.size();
    if (m < 2 || fixed + global.support.size() != nx) return false;
    // Put the shared bits first so every leaf has a private BDD suffix.
    masks.assign(m, 0);
    priv.assign(m, 0);
    for (u32 v : global.support) {
        const u32 bits = users[v];
        if (!bits) { plan.loose++; continue; }
        if (std::has_single_bit(bits)) { priv[std::countr_zero(bits)]++; continue; }
        if (plan.shared == 60) return false;
        for (u32 i = 0; i < m; i++) if (bits & (1u << i)) masks[i] |= u64(1) << plan.shared;
        plan.shared++;
        plan.order.push_back(v);
    }
    if (!plan.shared || global.support.size() - plan.loose > 160) return false;
    // As with the private-range split, prefer the ordinary sweep if
    // a large shared prefix leaves few unshared bits to sum out.
    if (plan.shared > 16 && (m <= 3 || global.support.size() < 2 * plan.shared)) return false;
    for (u32 i = 0; i < m; i++) {
        if (priv[i] > 48 || std::popcount(masks[i]) > 31) return false;
        for (u32 v : fs[plan.factor[i]].support)
            if (users[v] == (1u << i)) plan.order.push_back(v);
    }
    for (u32 v : global.support) if (!users[v]) plan.order.push_back(v);
    for (u32 v = 1; v <= p.n; v++)
        if (position[v] != UINT32_MAX && users[v] == UINT32_MAX) plan.order.push_back(v);
    return plan.order.size() == nx;
}

// Subset DP. A boundary is exactly the bits used both in and outside
// this subset. Minimize the total number of binary join cells.
// False: the best tree is too large.
bool card_tree(CardPlan &plan, const std::vector<u64> &masks, const std::vector<u32> &priv,
               u64 &work, u64 limit) {
    const u32 m = plan.factor.size();
    const u32 all = (1u << m) - 1;
    std::vector<u64> touched(all + 1), boundary(all + 1), best(all + 1, UINT64_MAX);
    std::vector<u32> choice(all + 1), count(all + 1);
    for (u32 q = 1; q <= all; q++) {
        const u32 i = std::countr_zero(q);
        touched[q] = touched[q & (q - 1)] | masks[i];
        count[q] = count[q & (q - 1)] + priv[i];
    }
    // The actual bound is applied after certifying the global degree.
    // Avoid large speculative BDD builds for very wide joins.
    constexpr u64 max_cells = u64(1) << 40;
    for (u32 q = 1; q <= all; q++) {
        boundary[q] = touched[q] & touched[all ^ q];
        if (std::has_single_bit(q)) best[q] = u64(1) << std::popcount(boundary[q]);
        for (u32 r = (q - 1) & q; r * 2 > q; r = (r - 1) & q) {
            if (++work > limit) throw Decline("work limit");
            const u32 t = q ^ r;
            if (best[r] > max_cells || best[t] > max_cells) continue;
            const u64 cost = best[r] + best[t] + (u64(1) << std::popcount(boundary[r] | boundary[t]));
            if (cost < best[q]) best[q] = cost, choice[q] = r;
        }
    }
    if (best[all] > max_cells) return false;
    auto write = [&](auto &self, u32 q) -> u32 {
        u32 l = std::countr_zero(q), r = UINT32_MAX;
        if (choice[q]) {
            l = self(self, choice[q]);
            r = self(self, q ^ choice[q]);
        }
        const u32 internal = count[q] + std::popcount(touched[q] ^ boundary[q]);
        plan.tree.push_back({boundary[q], l, r, internal});
        return plan.tree.size() - 1;
    };
    write(write, all);
    return true;
}

CardPlan card_plan(const Problem &p, const std::vector<u32> &position, u32 nx, u64 &work, u64 limit,
                   const char *&method) {
    CardPlan plan;
    std::vector<u64> masks;
    std::vector<u32> priv;
    if (!card_factors(p, position, nx, plan, masks, priv)) {
        // Whether the shape failed before or after assigning shared bits.
        method = plan.shared ? "sweep-scope" : "sweep-layout";
        return {};
    }
    method = "sweep-tree";
    if (!card_tree(plan, masks, priv, work, limit)) return {};
    method = "polynomial";
    return plan;
}

class PolynomialJoin {
    using Node = Bdd::Node;
    const CardPlan &plan;
    const std::vector<Node> &nodes;
    const std::vector<u32> &roots;
    Stats &stats;
    const u64 limit, join_limit;
    PlanObserver on_plan;
    u32 degree = 0;
    std::vector<char> accept, wide;
    struct Table {
        std::vector<u64> narrow;
        std::vector<__uint128_t> broad;
        // An upper bound on the number of nonzero degrees including gaps.
        // Zero marks a row with no possible completion.
        std::vector<uint8_t> length;
        template<class F> void with_data(F f) {
            if (narrow.empty()) f(broad.data());
            else f(narrow.data());
        }
    };
    std::vector<u32> index;
    using Poly = std::array<u64, 49>;
    std::vector<Poly> memo;

    void charge(u64 n) {
        if (n > limit - std::min(stats.work, limit)) throw Decline("work limit");
        stats.work += n;
    }
    u32 child(u32 a, u32 j, bool high) const {
        const auto &node = nodes[a];
        return node.var == j ? (high ? node.hi : node.lo) : a;
    }
    // Every assignment to the prefix with the same Hamming weight must
    // have the same residual function. Reduced BDD equality proves this.
    void check_global() {
        const u32 n = plan.tree.back().internal + plan.loose;
        charge(u64(n+1) * (n+1));
        std::vector<u32> layer(1, roots[plan.global]);
        for (u32 j = 0; j < n; j++) {
            std::vector<u32> next(j + 2, UINT32_MAX);
            for (u32 i = 0; i <= j; i++)
                for (u32 b = 0; b < 2; b++) {
                    const u32 a = child(layer[i], j, b);
                    auto &dst = next[i+b];
                    if (dst != UINT32_MAX && dst != a) throw Decline("asymmetric global factor");
                    dst = a;
                }
            layer.swap(next);
        }
        for (u32 j = 0; j <= n; j++) {
            if (layer[j] > 1) throw Decline("global support");
            accept.push_back(layer[j]);
            if (layer[j]) degree = j;
        }
        if (degree > 48) throw Decline("polynomial degree");
    }
    // A residual node owns the full private range, including skipped
    // variables. Divide (lo + x*hi) by (1+x) to avoid counting its own
    // variable twice. The exact quotient is obtained coefficient by coefficient.
    const Poly &suffix(u32 a, const Poly &free) {
        static constexpr Poly zero{};
        if (!a) return zero;
        if (a == 1) return free;
        if (index[a]) return memo[index[a]-1];
        const auto &node = nodes[a];
        if (node.var < plan.shared) throw Decline("incomplete boundary");
        charge(degree + 1);
        const auto &lo = suffix(node.lo, free);
        const auto &hi = suffix(node.hi, free);
        auto &out = memo.emplace_back();
        out[0] = lo[0];
        for (u32 j = 1; j <= degree; j++) out[j] = lo[j] + hi[j-1] - out[j-1];
        index[a] = memo.size();
        return out;
    }
    static u64 cells(u64 mask) { return u64(1) << std::popcount(mask); }
    static constexpr u64 storage = 1050ull << 20;
    // Conditioning removes bits from every boundary. Minimize total table
    // storage and break ties with the number of cells to be visited.
    std::pair<u64,u64> cost(u64 cut) const {
        u64 space = 0, work = 0;
        u32 row = 0;
        for (auto [scope, l, r, n] : plan.tree) {
            const u32 bytes = wide[row++] ? 16 : 8;
            const u64 both = r == UINT32_MAX ? scope : plan.tree[l].scope | plan.tree[r].scope;
            space += cells(scope & ~cut) * (1 + (1 + std::min(n, degree)) * bytes);
            work += cells(both & ~cut);
        }
        return {space, work};
    }
    static constexpr u32 block_bits = 8;
    // A block visits the low coordinates once per high prefix. The
    // number of coefficient products in each row is bounded by the
    // number of lattice points u+v <= room in [0,a] x [0,b].
    static u64 products(int room, int a, int b) {
        auto tri = [](int x) { return x < 0 ? 0 : (x+1)*(x+2)/2; };
        return tri(room) - tri(room-a-1) - tri(room-b-1) + tri(room-a-b-2);
    }
    // Work for the sparse joins on all slices after conditioning on cut.
    u64 predict(u64 cut) {
        // A degree-k global test excludes every join tuple with more
        // than k true variables. Its volume on m coordinates is the
        // truncated binomial sum. This includes the sliced coordinates,
        // even those not used by either child of this particular join.
        u64 leaves = 0, rows = 0, groups = 0, terms = 0;
        for (auto [scope, l, r, n] : plan.tree) {
            if (r == UINT32_MAX) {
                leaves += cells(scope | cut);
                continue;
            }
            const auto &a = plan.tree[l], &b = plan.tree[r];
            const u64 both = a.scope | b.scope;
            const u32 bits = std::popcount(both | cut);
            const u32 high = bits - std::min<u32>(block_bits, std::popcount(both & ~cut));
            u64 choose = 1, prefixes = 1;
            for (u32 j = 0; j <= std::min(bits, degree); j++) {
                rows += choose;
                terms += choose * products(degree-j, a.internal, b.internal);
                groups += prefixes;
                choose = choose * (bits - j) / (j + 1);
                prefixes = j < high ? prefixes * (high - j) / (j + 1) : 0;
            }
        }
        stats.slices = cells(cut);
        stats.states = leaves + rows;
        stats.shared = plan.shared;
        stats.polynomial = true;
        // The dense plan has <= 2^40 cells and <= 2^12 slices. Even
        // 49^2 products per cell therefore fit in a 64-bit total.
        // Charge each prefix, batches of four BDD leaves and batches
        // of 16 low offsets plus one unit per 512 coefficient products.
        return groups + (leaves + 3)/4 + (rows + 15)/16 + (terms + 511)/512;
    }
    u64 condition() {
        u64 cut = 0;
        while (cost(cut).first > storage) {
            if (std::popcount(cut) >= 12) throw Decline("large polynomial tables");
            std::pair<u64,u64> best{UINT64_MAX, UINT64_MAX};
            u64 pick = 0;
            for (u32 j = 0; j < plan.shared; j++) {
                const u64 bit = u64(1) << j;
                if (cut & bit) continue;
                const auto score = cost(cut | bit);
                if (score < best) best = score, pick = bit;
            }
            charge(plan.shared * plan.tree.size());
            if (!pick) throw Decline("large polynomial tables");
            cut |= pick;
        }
        return cut;
    }
    template<typename T>
    void leaf(const CardPlan::Step &step, u64 cut, u64 slice, T *out, uint8_t *length) {
        Poly free{1};
        for (u32 j = 1; j <= step.internal; j++)
            for (u32 k = j; k > 0; k--) free[k] += free[k-1];
        const u32 stride = 1 + std::min(step.internal, degree);
        auto visit = [&](auto &self, u64 left, u32 a, u32 at, u32 offset) -> void {
            if (!a) return;
            if (!left) {
                const auto &poly = suffix(a, free);
                u32 len = stride;
                while (len && !poly[len-1]) len--;
                std::copy_n(poly.begin(), len, out + u64(at)*stride);
                length[at] = len;
                return;
            }
            const u32 bit = std::countr_zero(left);
            const u64 rest = left & (left - 1);
            if ((cut >> bit) & 1) self(self, rest, child(a, bit, (slice >> bit) & 1), at, offset);
            else {
                self(self, rest, child(a, bit, false), at, 2 * offset);
                self(self, rest, child(a, bit, true), at + offset, 2 * offset);
            }
        };
        visit(visit, step.scope, roots[plan.factor[step.left]], 0, 1);
    }
    using Flips = std::array<std::array<u32, 3>, 64>;
    struct Offset { u32 i, j, h, used, shift; };
    using Block = std::array<Offset, 1 << block_bits>;
    // A binary increment flips all low bits through the carry. Project
    // this change onto each of the three compact table indices.
    // flips[t] covers the t lowest bits of the join scope. Returns their number.
    static u32 carry_flips(const CardPlan::Step &step, const CardPlan::Step &a, const CardPlan::Step &b,
                           u64 cut, Flips &flips) {
        const u64 scope = (a.scope | b.scope) & ~cut;
        flips = {};
        u32 k = 0;
        for (u64 bits = scope; bits; bits &= bits - 1) {
            const u64 low = (bits ^ (bits - 1)) & ~cut;
            flips[++k] = {u32(cells(low & a.scope)-1), u32(cells(low & b.scope)-1),
                          u32(cells(low & step.scope)-1)};
        }
        return k;
    }
    // Reuse the three projections of a low block for all high
    // prefixes. Sort by degree so a prefix only visits legal rows.
    // Returns the number of low bits.
    static u32 low_block(const Flips &flips, u32 k, Block &low) {
        const u32 width = std::min(k, block_bits), count = 1u << width;
        u32 i = 0, j = 0, h = 0;
        for (u32 v = 0; v < count; v++) {
            const auto &f = flips[v ? 1 + std::countr_zero(v) : 0];
            i ^= f[0]; j ^= f[1]; h ^= f[2];
            const u32 used = std::popcount(v);
            low[v] = {i, j, h, used, used - std::popcount(h)};
        }
        std::sort(low.begin(), low.begin() + count, [](auto &x, auto &y){ return x.used < y.used; });
        return width;
    }
    // Add the product of two rows, truncated at degree room, to dst.
    template<typename L, typename R, typename T>
    static void multiply(const L *p, const R *q, u32 ua, u32 ub, u32 room, T *dst) {
        for (u32 u = 0; u <= std::min(ua, room); u++) {
            if (!p[u]) continue;
            const u32 last = std::min(ub, room-u);
            for (u32 v = 0; v <= last; v++) dst[u+v] += T(p[u]) * T(q[v]);
        }
    }
    template<typename L, typename R, typename T>
    void join(const CardPlan::Step &step, u64 cut, u32 cap, const L *left, const R *right, T *out,
              const uint8_t *na, const uint8_t *nb, uint8_t *len) const {
        const auto &a = plan.tree[step.left], &b = plan.tree[step.right];
        const u32 da = std::min(a.internal, degree), db = std::min(b.internal, degree);
        const u32 stride = 1 + std::min(step.internal, degree);
        Flips flips;
        const u32 k = carry_flips(step, a, b, cut, flips);
        Block low;
        const u32 width = low_block(flips, k, low), count = 1u << width;
        const u64 size = u64(1) << (k - width);
        u32 i = 0, j = 0, h = 0;
        for (u64 x = 0; ; ) {
            const u32 ones = std::popcount(x);
            const u32 available = cap - ones, base = ones - std::popcount(h);
            for (u32 v = 0; v < count && low[v].used <= available; v++) {
                const auto &z = low[v];
                const u32 li = i + z.i, ri = j + z.j, dst_row = h + z.h;
                if (!na[li] || !nb[ri]) continue;
                const u32 room = available - z.used, shift = base + z.shift;
                const u32 ua = u32(na[li])-1, ub = u32(nb[ri])-1;
                len[dst_row] = std::max<u32>(len[dst_row], 1 + shift + std::min(room, ua + ub));
                multiply(left + u64(li)*(da+1), right + u64(ri)*(db+1), ua, ub, room,
                         out + u64(dst_row)*stride + shift);
            }
            // At the degree bound, setting any trailing zero to one
            // would exceed it. Jump to the next carry through the
            // lowest set bit. The two prefixes give the flipped range.
            if (!cap) break;
            const u64 delta = ones == cap ? x & -x : 1;
            x += delta;
            if (x == size) break;
            const auto &hi = flips[width + 1 + std::countr_zero(x)];
            const auto &lo = flips[width + std::countr_zero(delta)];
            i ^= hi[0] ^ lo[0]; j ^= hi[1] ^ lo[1]; h ^= hi[2] ^ lo[2];
        }
    }
    mpz_class run(u64 cut) {
        mpz_class total = 0;
        std::vector<mpz_class> weight(degree+1);
        for (u32 d = 0; d <= degree; d++) {
            for (u32 j = d; j <= degree; j++) if (accept[j]) {
                mpz_class choices;
                mpz_bin_uiui(choices.get_mpz_t(), plan.loose, j-d);
                weight[d] += choices;
            }
        }
        // Every private nonterminal refers to one factor only. Reserve once
        // to keep references to memoized low branches stable during recursion.
        if (nodes.size() > (384ull << 20) / sizeof(Poly)) throw Decline("large polynomial BDD");
        memo.reserve(nodes.size());
        index.resize(nodes.size());
        u64 slice = 0;
        do {
            const u32 fixed = std::popcount(slice);
            if (fixed <= degree) {
                std::vector<Table> tables(plan.tree.size());
                for (u32 s = 0; s < plan.tree.size(); s++) {
                    const auto &step = plan.tree[s];
                    const u64 rows = cells(step.scope & ~cut);
                    stats.peak = std::max(stats.peak, rows);
                    auto &out = tables[s];
                    const u64 size = rows*(1 + std::min(degree, step.internal));
                    if (wide[s]) out.broad.resize(size);
                    else out.narrow.resize(size);
                    out.length.resize(rows);
                    if (step.right == UINT32_MAX) {
                        out.with_data([&](auto *z){ leaf(step, cut, slice, z, out.length.data()); });
                    } else {
                        auto &a = tables[step.left], &b = tables[step.right];
                        a.with_data([&](auto *x) {
                            b.with_data([&](auto *y) {
                                out.with_data([&](auto *z) {
                                    join(step, cut, degree-fixed, x, y, z, a.length.data(), b.length.data(),
                                         out.length.data());
                                });
                            });
                        });
                        a = Table{};
                        b = Table{};
                    }
                }
                tables.back().with_data([&](auto *poly) {
                    for (u32 d = 0; d < tables.back().length[0] && d + fixed <= degree; d++) {
                        mpz_class ways;
                        mpz_import(ways.get_mpz_t(), 1, 1, sizeof(*poly), 0, 0, &poly[d]);
                        total += ways * weight[d+fixed];
                    }
                });
            }
            slice = (slice - cut) & cut;
        } while (slice);
        return total;
    }
  public:
    PolynomialJoin(const CardPlan &plan_, const std::vector<Node> &nodes_, const std::vector<u32> &roots_,
                   Stats &stats_, u64 limit_, u64 join_limit_, PlanObserver observer)
        : plan(plan_), nodes(nodes_), roots(roots_), stats(stats_), limit(limit_),
          join_limit(join_limit_), on_plan(observer) {}
    struct Forecast {
        u64 cut, work, suffix_bound;
    };
    Forecast forecast() {
        check_global();
        // Every coefficient counts a subset of assignments on n or fewer
        // internal variables. A layer of the full Boolean cube bounds it.
        for (const auto &step : plan.tree) {
            const u32 n = step.internal;
            mpz_class bound;
            mpz_bin_uiui(bound.get_mpz_t(), n, std::min(n/2, degree));
            const auto bits = mpz_sizeinbase(bound.get_mpz_t(), 2);
            if (bits > 128) throw Decline("large polynomial coefficients");
            wide.push_back(bits > 64);
        }
        const u64 cut = condition();
        const u64 predicted = predict(cut);
        if (on_plan) on_plan(Stage::Prediction, "polynomial", predicted);
        // No rows have been visited yet. Keep the remaining budget for the
        // ordinary sweep on a forecast miss, including a user-specified cap.
        if (predicted > join_limit || predicted > limit - std::min(stats.work, limit))
            throw Decline("large polynomial join");
        // suffix() charges each memoized private node at most once.
        return {cut, predicted, u64(nodes.size()) * (degree + 1)};
    }
    mpz_class count(const Forecast &estimate) {
        charge(estimate.work);
        return run(estimate.cut);
    }
};
