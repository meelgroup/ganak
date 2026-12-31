// SPDX-License-Identifier: MIT
// Included next to the BDD implementation. A factor can be evaluated independently
// as soon as the variables it shares with other factors have been assigned.
struct Split {
    std::vector<u32> order; // shared prefix, then one contiguous private range per factor
    std::vector<u32> start;
    std::vector<u64> masks;
    u32 shared = 0;
    u32 block = 0;
};

Split split_order(const Problem &p, const std::vector<u32> &position, u32 nx, bool weighted, u64 &work) {
    Split plan;
    if (p.functions.size() > 32 || nx > 512) return {};
    std::vector<u64> users(p.n + 1, 0);
    for (u32 i = 0; i < p.functions.size(); i++)
        for (u32 x : p.functions[i].support) users[x] |= u64(1) << i;
    std::map<u64, u32> freq;
    for (u32 x = 1; x <= p.n; x++)
        if (std::popcount(users[x]) > 1) {
            plan.order.push_back(x);
            freq[users[x]]++;
        }
    work += p.n + nx * p.functions.size();
    plan.shared = plan.order.size();
    if (plan.shared > 34) return {};
    u64 core = 0;
    if (!weighted) {
        // The small-integer kernel sums a block of identically incident
        // variables at once. Each block subtotal must fit in one word.
        for (const auto &[mask, size] : freq)
            if (size > plan.block) core = mask, plan.block = size;
        if (plan.block < 6 || nx - plan.shared > 50 || std::popcount(core) > 4) return {};
        // The ordinary sweep is preferable for a large core with few private bits.
        if (plan.shared > 16 && nx - plan.shared < plan.shared) return {};
        plan.block = std::min<u32>(plan.block, 11);
    }
    std::vector<u32> score(p.n + 1);
    if (weighted)
        for (const auto &f : p.functions) {
            u32 size = 0;
            for (u32 x : f.support) size += std::popcount(users[x]) > 1;
            for (u32 x : f.support) score[x] += size;
        }
    std::sort(plan.order.begin(), plan.order.end(), [&](u32 a, u32 b) {
        if ((users[a] == core) != (users[b] == core)) return users[b] == core;
        if (score[a] != score[b]) return score[a] > score[b];
        return position[a] < position[b];
    });
    for (u32 i = 0; i < p.functions.size(); i++) {
        const auto mask = u64(1) << i;
        u64 scope = 0;
        for (u32 j = 0; j < plan.shared; j++)
            if (users[plan.order[j]] & mask) scope |= u64(1) << j;
        if (weighted && std::popcount(scope) > 24) return {};
        plan.masks.push_back(scope);
        plan.start.push_back(plan.order.size());
        for (u32 x : p.functions[i].support)
            if (users[x] == mask) plan.order.push_back(x);
    }
    plan.start.push_back(nx);
    return plan;
}

// All weights have a common denominator for the two values of a variable.
// Unit weights are the special case (1,1). A skipped BDD test contributes
// both weights, including on an edge straight to a terminal.
struct SplitCounter {
    const Split &plan;
    const std::vector<Bdd::Node> &nodes;
    const std::vector<u32> &roots;
    Stats &stats;
    const u64 limit;
    void charge(u64 work) {
        if (work > limit - std::min(limit, stats.work)) throw Decline("work limit");
        stats.work += work;
    }
    u32 child(u32 a, u32 j, bool high) const {
        const auto &n = nodes[a];
        return n.var == j ? (high ? n.hi : n.lo) : a;
    }

    // Block kernel state. A private node's sum counts the rest of its
    // factor's private range.
    std::vector<u64> sum;
    std::vector<u32> end; // of the private range containing a position
    u32 first = 0, width = 0, slots = 0;
    std::vector<u64> tag, table; // cached dense rows over the block

    u64 suffix(u32 a, u32 from, u32 to) const {
        return sum[a] << ((a < 2 ? to : nodes[a].var) - from);
    }
    void private_sums() {
        sum.assign(nodes.size(), 0);
        sum.at(1) = 1;
        end.assign(plan.order.size(), 0);
        for (u32 i = 0; i < roots.size(); i++)
            for (u32 j = plan.start[i]; j < plan.start[i + 1]; j++) end[j] = plan.start[i + 1];
        charge(nodes.size());
        for (u32 a = 2; a < nodes.size(); a++) {
            const auto &n = nodes[a];
            if (n.var >= plan.shared)
                sum[a] = suffix(n.lo, n.var + 1, end[n.var]) + suffix(n.hi, n.var + 1, end[n.var]);
        }
    }
    // The dense row of factor i below root over the block, in a slot
    // not pinned yet. Terminal roots can belong to any factor. The key
    // must include the factor because its private range determines
    // skipped choices.
    u32 fill_row(u32 root, u32 i, const std::array<u32, 4> &pinned, u32 used) {
        const u32 start = plan.start[i], stop = plan.start[i + 1];
        const u64 key = (u64(root) << 6) | i;
        u32 slot = mix(root, i, 0) % slots;
        while (std::find(pinned.begin(), pinned.begin() + used, slot) != pinned.begin() + used)
            slot = (slot + 1) % slots;
        u64 *dst = table.data() + u64(slot) * width;
        if (tag[slot] != key) {
            charge(width / 8 + 1);
            auto fill = [&](auto &rec, u32 a, u32 j, u32 off) -> void {
                if (j == plan.shared) {
                    dst[off] = suffix(a, start, stop);
                    return;
                }
                rec(rec, child(a, j, false), j + 1, 2 * off);
                rec(rec, child(a, j, true), j + 1, 2 * off + 1);
            };
            fill(fill, root, first, 0);
            tag[slot] = key;
        }
        return slot;
    }
    // Sum over the block for one assignment of the shared bits before it.
    void block_sum(const std::vector<u32> &now, mpz_class &total) {
        const u64 tail = (u64(width) - 1) << first;
        // Pin distinct slots for the duration of this dot product.
        std::array<u32, 4> pinned{};
        std::array<const u64 *, 4> row{};
        u32 used = 0;
        u64 factor = 1;
        for (u32 i = 0; i < roots.size(); i++) {
            const u32 root = now[i];
            if (!(plan.masks[i] & tail) || nodes[root].var >= plan.shared) {
                factor *= suffix(root, plan.start[i], plan.start[i + 1]);
                if (!factor) return;
                continue;
            }
            pinned[used] = fill_row(root, i, pinned, used);
            row[used] = table.data() + u64(pinned[used]) * width;
            used++;
        }
        charge(width / 8 + 1);
        stats.states += width;
        // One work unit per eight consecutive entries. Dispatch once,
        // outside the dot product, so the inner loops have fixed arity.
        auto dot = [w = width](const auto *...rows) {
            u64 subtotal = 0;
            for (u32 j = 0; j < w; j++) subtotal += (rows[j] * ...);
            return subtotal;
        };
        u64 subtotal;
        switch (used) {
            case 0: subtotal = width; break;
            case 1: subtotal = dot(row[0]); break;
            case 2: subtotal = dot(row[0], row[1]); break;
            case 3: subtotal = dot(row[0], row[1], row[2]); break;
            default: subtotal = dot(row[0], row[1], row[2], row[3]); break;
        }
        total += subtotal * factor;
    }

    // One dense row per distinct residual BDD root, reused by all prefixes
    // reaching that root. Cache replacement only causes recomputation.
    mpz_class blocks() {
        first = plan.shared - plan.block;
        width = 1u << plan.block;
        const u64 bytes = 384ull << 20;
        slots = std::min<u64>(std::max<size_t>(8, nodes.size()), bytes / (8 * width));
        tag.assign(slots, UINT64_MAX);
        table.assign(u64(slots) * width, 0);
        private_sums();
        std::vector<std::vector<u32>> state(first + 1, roots);
        mpz_class total = 0;
        auto visit = [&](auto &self, u32 level) -> void {
            if (level == first) return block_sum(state[level], total);
            charge(2 * roots.size());
            for (u32 b = 0; b < 2; b++) {
                bool ok = true;
                for (u32 i = 0; i < roots.size(); i++) {
                    state[level + 1][i] = child(state[level][i], level, b);
                    if (!state[level + 1][i]) { ok = false; break; }
                }
                if (ok) self(self, level + 1);
            }
        };
        visit(visit, 0);
        return total;
    }
    // Sliced variable elimination on the shared variables. Choose a small
    // union of scopes and sum out every variable private to this union.
    // The mask of a table specifies the order of its axes (low bits first).
    struct Join {
        std::vector<u32> input;
        u64 scope, keep;
    };
    struct Table {
        u64 scope;
        std::vector<mpz_class> data;
    };
    static u64 cells(u64 mask) { return u64(1) << std::popcount(mask); }

    // Weighted state, by position.
    std::vector<std::array<mpz_class, 2>> cost;
    std::vector<mpz_class> mass;          // of a private node over its factor's whole range
    std::vector<mpz_class> unconstrained; // of a factor's whole private range
    u64 bits = 1;                         // of all scaled prices together

    // Price pairs by position. Returns the mass of the visible variables in no function.
    mpz_class set_costs(const Prices &prices, const std::vector<char> &visible, const std::vector<u32> &position) {
        cost.assign(plan.order.size(), {1, 1});
        mpz_class free = 1;
        for (u32 v = 1; v < visible.size(); v++) {
            if (!visible[v]) continue;
            const auto it = prices.find(v);
            const auto &pair = it == prices.end() ? unit : it->second;
            mpz_class both = pair[0] + pair[1];
            bits += mpz_sizeinbase(both.get_mpz_t(), 2);
            if (bits > 8192) throw Decline("large scaled mass");
            if (position[v] == UINT32_MAX) free *= both;
            else cost[position[v]] = pair;
        }
        return free;
    }

    // Choose a conditioning depth for which every intermediate fits.
    // Returns the depth; steps are the joins of one slice.
    u32 plan_joins(std::vector<Join> &steps) {
        for (u32 cut = 0;; cut++) {
            if (cut > 14 || cut > plan.shared) throw Decline("large shared tables");
            steps.clear();
            const u64 outer = (u64(1) << cut) - 1;
            auto scopes = plan.masks;
            u64 todo = 0, entries = 0, estimate = 0;
            for (auto &s : scopes) {
                s &= ~outer;
                todo |= s;
                entries += cells(s);
                estimate += cells(s);
            }
            while (todo) {
                u64 pick = 0, scope = UINT64_MAX;
                for (u64 remaining = todo; remaining; remaining &= remaining - 1) {
                    const u64 bit = remaining & -remaining;
                    u64 joined = 0;
                    for (u64 s : scopes) if (s & bit) joined |= s;
                    if (std::popcount(joined) < std::popcount(scope)) pick = bit, scope = joined;
                }
                u64 other = 0;
                Join join{{}, scope, 0};
                for (u32 i = 0; i < scopes.size(); i++) {
                    if (scopes[i] & pick) {
                        join.input.push_back(i);
                        scopes[i] = 0;
                    } else other |= scopes[i];
                }
                join.keep = scope & other;
                todo = other;
                estimate += cells(scope) * (1 + join.input.size());
                entries += cells(join.keep);
                scopes.push_back(join.keep);
                steps.push_back(std::move(join));
            }
            charge((1 + steps.size()) * (1 + scopes.size()) * (1 + plan.shared));
            if (entries <= (1u << 19) && (estimate << cut) <= (limit - stats.work)) {
                charge(estimate << cut);
                return cut;
            }
        }
    }

    // Each private BDD node belongs to exactly one factor. Its memoized
    // mass includes that factor's entire private range, even skipped bits.
    void private_masses() {
        const u32 n = plan.order.size();
        u64 private_nodes = 0;
        for (u32 a = 2; a < nodes.size(); a++) private_nodes += nodes[a].var >= plan.shared;
        if (private_nodes * (bits / 8 + 64) > (512ull << 20))
            throw Decline("large private tables");
        charge(nodes.size() + private_nodes);
        mass.assign(nodes.size(), 0);
        unconstrained.assign(roots.size(), 1);
        std::vector<u32> owner(n);
        for (u32 i = 0; i < roots.size(); i++) {
            for (u32 j = plan.start[i]; j < plan.start[i + 1]; j++) {
                owner[j] = i;
                unconstrained[i] *= cost[j][0] + cost[j][1];
            }
        }
        for (u32 a = 2; a < nodes.size(); a++) {
            const auto &node = nodes[a];
            const u32 j = node.var;
            if (j < plan.shared) continue;
            const auto &w = cost[j];
            mass[a] = (value(node.lo, owner[j]) * w[0] + value(node.hi, owner[j]) * w[1]) / (w[0] + w[1]);
        }
    }
    const mpz_class &value(u32 a, u32 i) const { return a == 1 ? unconstrained[i] : mass[a]; }

    // The table of factor i over its unconditioned shared bits. Multiply
    // the prices of the bits in pay, those no earlier table has paid.
    void leaf_table(u32 i, u64 slice, u32 cut, u64 pay, Table &table) const {
        u32 root = roots[i];
        for (u32 j = 0; j < cut; j++) root = child(root, j, (slice >> j) & 1);
        auto fill = [&](auto &self, u32 a, u64 remaining, u32 offset, u32 stride,
                        const mpz_class &weight) -> void {
            if (!a) return;
            if (!remaining) {
                table.data[offset] = value(a, i) * weight;
                return;
            }
            const u32 j = std::countr_zero(remaining);
            const bool multiply = (pay >> j) & 1;
            for (u32 b = 0; b < 2; b++) {
                const u32 next = child(a, j, b);
                const u64 rest = remaining & (remaining - 1);
                if (multiply) self(self, next, rest, offset + b * stride, 2 * stride, weight * cost[j][b]);
                else self(self, next, rest, offset + b * stride, 2 * stride, weight);
            }
        };
        fill(fill, root, table.scope, 0, 1, mpz_class(1));
    }

    // Multiply the input tables of a step and sum out the bits it does not keep.
    void join_step(const Join &step, std::vector<Table> &tables) {
        auto &out = tables.emplace_back(step.keep, std::vector<mpz_class>(cells(step.keep)));
        // For a binary counter increment, each compact index changes
        // by flipping its selected low bits up to the carry position.
        std::vector<std::vector<u32>> flips;
        for (u64 bits_left = step.scope; bits_left; bits_left &= bits_left - 1) {
            const u64 low = (bits_left ^ (bits_left - 1));
            auto &v = flips.emplace_back();
            for (u32 i : step.input) v.push_back(cells(low & tables[i].scope) - 1);
            v.push_back(cells(low & step.keep) - 1);
        }
        std::vector<u32> index(step.input.size() + 1, 0);
        mpz_class term;
        const u64 size = cells(step.scope);
        stats.states += size;
        stats.peak = std::max(stats.peak, size);
        for (u64 at = 0; ; ) {
            term = tables[step.input[0]].data[index[0]];
            for (u32 j = 1; j < step.input.size() && term != 0; j++)
                term *= tables[step.input[j]].data[index[j]];
            out.data[index.back()] += term;
            if (++at == size) break;
            const auto &flip = flips[std::countr_zero(at)];
            for (u32 j = 0; j < index.size(); j++) index[j] ^= flip[j];
        }
        for (u32 i : step.input) tables[i].data.clear();
    }

    // The weighted count with the first cut shared bits fixed to slice.
    mpz_class slice_total(u64 slice, u32 cut, const std::vector<Join> &steps) {
        const u64 outer = (u64(1) << cut) - 1;
        std::vector<Table> tables;
        tables.reserve(roots.size() + steps.size());
        u64 paid = outer;
        for (u32 i = 0; i < roots.size(); i++) {
            const u64 scope = plan.masks[i] & ~outer;
            const u64 pay = scope & ~paid;
            paid |= scope;
            auto &table = tables.emplace_back(scope, std::vector<mpz_class>(cells(scope)));
            leaf_table(i, slice, cut, pay, table);
        }
        for (const auto &step : steps) join_step(step, tables);
        mpz_class term = 1;
        for (auto &t : tables) if (!t.data.empty()) term *= t.data[0];
        for (u32 j = 0; j < cut; j++) term *= cost[j][(slice >> j) & 1];
        return term;
    }

    mpz_class weighted(const Prices &prices, const std::vector<char> &visible,
                       const std::vector<u32> &position) {
        const mpz_class free = set_costs(prices, visible, position);
        std::vector<Join> steps;
        const u32 cut = plan_joins(steps);
        private_masses();
        const u64 outer = (u64(1) << cut) - 1;
        stats.slices = outer + 1;
        mpz_class total = 0;
        for (u64 slice = 0; slice <= outer; slice++) total += slice_total(slice, cut, steps);
        return total * free;
    }
    const std::array<mpz_class, 2> unit{1, 1};
};
