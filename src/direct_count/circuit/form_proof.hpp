// SPDX-License-Identifier: MIT

// Constraints over parity forms in count proofs: writing them, and what count_proof::LemmasOf needs. Shared by the
// provers of circuits and of parity equations.

#pragma once
#include "../count_proof/problem.hpp"
#include "affine_forms.hpp"

#include <map>
#include <string>

namespace GanakInt::circuit {

// Thrown when a proof gets too long or too deep.
struct TooLarge {};

inline Disjunction disjunction(const Clause &cl) {
    Disjunction d;
    d.reserve(cl.size());
    for (int l : cl) d.push_back({{var_of(l)}, l < 0});
    return d;
}

inline void write(std::string &out, const Form &f) {
    out += f.constant ? "1 " : "0 ";
    for (int v : f.vars) count_proof::word(out, uint64_t(v));
    out += "0 ";
}

inline void write_row(std::string &out, const Disjunction &d) {
    count_proof::word(out, d.size());
    for (const Form &f : d) write(out, f);
}

// `to` has to keep the order of the variables.
inline void rename_row(Disjunction &d, const std::map<int, int> &to) {
    for (Form &f : d)
        for (int &v : f.vars) v = to.at(v);
}

inline void append_key(std::vector<int> &key, const Disjunction &d) {
    for (const Form &f : d) {
        key.push_back(f.constant ? -int(f.vars.size()) : int(f.vars.size()));
        key.insert(key.end(), f.vars.begin(), f.vars.end());
    }
    key.push_back(0);
}

} // namespace GanakInt::circuit
