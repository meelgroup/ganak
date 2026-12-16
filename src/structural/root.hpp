// SPDX-License-Identifier: MIT
#pragma once
#include "api.hpp"
#include <algorithm>
#include <cstddef>
#include <new>
#include <utility>

namespace Structural {

// Validated, one-based, signed clauses. Full counting and projection are
// checked in the caller, which still owns the original weight table.
// This object is shared read-only by the set counters, then consumed by
// the component partitioner. No solver may alter the parser's clause list.
class RootFormula {
    unsigned n;
    bool weighted_;
    size_t width_ = 0, literals_ = 0;
    Clauses rows_;

    RootFormula(unsigned n_, bool w) : n(n_), weighted_(w) {}
    using Seen = std::vector<unsigned>;
    static bool fresh(Seen& seen, int x, unsigned stamp) {
        if (!x || x < -int(seen.size()) || x > int(seen.size())) return false;
        auto& last = seen[unsigned(x < 0 ? -x : x) - 1];
        if (last == stamp) return false;
        last = stamp;
        return true;
    }

public:
    unsigned variables() const { return n; }
    bool weighted() const { return weighted_; }
    size_t width() const { return width_; }
    size_t literals() const { return literals_; }
    const Clauses& rows() const& { return rows_; }
    Clauses take_rows() && { return std::move(rows_); }

    bool supports_sets() const {
        return n && n <= 65536 && !rows_.empty() && rows_.size() <= 1000000 && width_ <= 65 &&
               literals_ <= 2100000;
    }
    bool oversized() const { return rows_.size() > 750000 || literals_ > 2400000; }
    bool supports_ordinary() const {
        if (!n || weighted_ || rows_.empty()) return false;
        if (oversized())
            return n <= 512 && width_ == 4 && rows_.size() <= 3000000 && literals_ == 4 * rows_.size();
        if (width_ > 256) return n <= 100000 && rows_.size() <= 500000 && literals_ <= 2000000;
        return n <= 200000;
    }

    // Reuse the caller's storage when the literals are already signed.
    static std::optional<RootFormula> residual(unsigned n, Clauses rows) try {
        if (!n || n > 200000 || rows.empty() || rows.size() > 750000) return {};
        RootFormula out(n, false);
        Seen seen(n);
        unsigned stamp = 0;
        for (const auto& c : rows) {
            if (c.empty() || c.size() > 256 || (out.literals_ += c.size()) > 2400000) return {};
            out.width_ = std::max(out.width_, c.size());
            ++stamp;
            for (int x : c)
                if (!fresh(seen, x, stamp)) return {};
        }
        out.rows_ = std::move(rows);
        return out;
    } catch (const std::bad_alloc&) {
        return {};
    }

    template <class Input>
    static std::optional<RootFormula> read(const Input& cnf, bool sets, bool ordinary,
                                           Deadline end) try {
        const auto n = cnf.nVars();
        const auto& source = cnf.get_clauses();
        sets = sets && n <= 65536 && source.size() <= 1000000;
        const bool compact = ordinary && n <= 512 && source.size() <= 3000000;
        ordinary =
            ordinary && !cnf.get_weighted() && n <= 200000 && (source.size() <= 750000 || compact);
        if (!n || source.empty() || !(sets || ordinary)) return {};
        // Only a constant-arity comparison table can exceed the normal
        // volume limit. Avoid allocating a large table on a shape mismatch.
        if (ordinary && source.size() > 750000 &&
            !std::all_of(source.begin(), source.end(), [](const auto& c) { return c.size() == 4; }))
            ordinary = false;
        if (!sets && !ordinary) return {};
        RootFormula out(n, cnf.get_weighted());
        Seen seen(n);
        out.rows_.reserve(source.size());
        for (const auto& c : source) {
            if (!(out.rows_.size() & 4095) && std::chrono::steady_clock::now() >= end) return {};
            if (c.empty() || c.size() > n) return {};
            out.width_ = std::max(out.width_, c.size());
            out.literals_ += c.size();
            if (out.literals_ > 2400000 &&
                !(compact && out.width_ == 4 && out.literals_ == 4 * (out.rows_.size() + 1)))
                return {};
            auto& row = out.rows_.emplace_back();
            row.reserve(c.size());
            for (auto lit : c) {
                if (lit.var() >= n) return {};
                const int v = int(lit.var() + 1);
                const int x = lit.sign() ? -v : v;
                if (!fresh(seen, x, unsigned(out.rows_.size()))) return {};
                row.push_back(x);
            }
        }
        if ((sets && out.supports_sets()) || (ordinary && out.supports_ordinary())) return out;
        return {};
    } catch (const std::bad_alloc&) {
        return {};
    }
};
} // namespace Structural
