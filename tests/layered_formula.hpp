// SPDX-License-Identifier: MIT
#pragma once
#include "src/direct_count/arc_process.hpp"

namespace layered_formula {
using namespace GanakInt::arc_process;
constexpr unsigned m = 3, size = 1u << m;
struct Formula {
    struct Wires {
        Clause o, marks, edges, buttons;
        int summary;
        Clauses events;
    };
    Clauses guards;
    std::vector<Wires> layers;
    int n = 0;
    Clauses rows;
    int fresh() { return ++n; }
    Clause bits(unsigned length) {
        Clause c;
        while (length--) c.push_back(fresh());
        return c;
    }
    int product(const Clause &body) {
        int x = fresh();
        Clause c{x};
        for (int y : body) {
            rows.push_back({-x, y});
            c.push_back(-y);
        }
        rows.push_back(c);
        return x;
    }
    void event(Clause &frame, int gate, const Clause &body, int output) {
        frame.push_back(gate);
        Clause c{output};
        for (int y : body) c.push_back(-y);
        rows.push_back(c);
    }
    Formula(unsigned steps, unsigned goals, bool shared, bool copies) {
        Clause o = bits(m), v = bits(m), h = bits(m * m);
        int g = fresh();
        guards.push_back(h);
        rows.push_back(o);
        for (unsigned i = 0; i < m; ++i) {
            for (unsigned j = 0; j < i; ++j)
                rows.push_back({-o[i], -o[j]});
            for (unsigned j = 0; j < m; ++j)
                if (i != j) rows.push_back({h[i * m + j]});
        }
        for (unsigned t = 0; t < steps; ++t) {
            layers.push_back({o, v, {}, {}, g, {}});
            auto &trace = layers.back();
            Clause x = bits(m), y = bits(m), e = bits(m * m);
            trace.edges = e;
            int next = fresh();
            Clause summary{g, -next};
            rows.push_back({-g, next});
            Clauses leave, enter, mark;
            for (unsigned i = 0; i < m; ++i) {
                leave.push_back({-o[i], x[i]});
                enter.push_back({o[i], -x[i]});
                mark.push_back({v[i], -y[i]});
                rows.push_back({-v[i], y[i]});
                Clause body{o[i], fresh()};
                trace.buttons.push_back(body.back());
                int a = product(body);
                event(summary, a, body, next);
                event(mark[i], shared ? a : product(body), body, y[i]);
                trace.events.push_back(shared ? Clause{a} : Clause{a, a + 1});
            }
            for (unsigned i = 0; i < m; ++i)
                for (unsigned j = 0; j < m; ++j) {
                    unsigned u = i * m + j;
                    for (unsigned k = 0; k < m; ++k)
                        if (i != j || j != k) rows.push_back({-e[u], -e[j * m + k]});
                    Clause body{o[i], h[u], e[u]};
                    int a = product(body);
                    event(leave[i], a, body, -x[i]);
                    event(enter[j], shared ? a : product(body), body, x[j]);
                    event(mark[j], shared ? a : product(body), body, y[j]);
                    trace.events.push_back(shared ? Clause{a} : Clause{a, a + 1, a + 2});
                    if (copies) {
                        int alias = fresh();
                        rows.push_back({-alias, h[u]});
                        rows.push_back({alias, -h[u]});
                        h[u] = alias;
                    }
                }
            rows.push_back(summary);
            for (auto &part : {leave, enter, mark})
                rows.insert(rows.end(), part.begin(), part.end());
            if (copies) guards.push_back(h);
            o = x;
            v = y;
            g = next;
        }
        layers.push_back({o, v, {}, {}, g, {}});
        for (unsigned i = 0; i < m; ++i)
            if ((goals >> i) & 1) rows.push_back({v[i]});
    }
};
 } // namespace layered_formula
