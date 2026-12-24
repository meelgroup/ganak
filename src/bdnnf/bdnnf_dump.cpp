/******************************************
Copyright (C) 2023 Authors of GANAK, see AUTHORS file

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
***********************************************/

// bdnnf dump: print a BDNNF file as text (spec-bdnnf.md, section 7), streaming.
//
// Usage:  bdnnf dump <in.bdnnf> [out.txt]      ("-" or omitted out => stdout)

#include <cstdlib>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>

#include "bdnnf_cli.hpp"
#include "../proof/proof_read.hpp"

namespace {

std::string ref(uint64_t r) {
  if (r == 0) return "F";
  if (r == 1) return "T";
  return std::to_string(r);
}

}  // namespace

int bdnnf_dump(int argc, char** argv) {
  bdnnf::files_only(argc, argv, 2);
  if (argc < 2) throw bdnnf::UsageError("no circuit given");
  std::ios::sync_with_stdio(false);
  uint64_t ands = 0, ors = 0, arcs = 0;
  try {
    bdnnf::Reader r;
    r.open(argv[1]);
    bdnnf::OutFile file(argc == 3 ? argv[2] : "-", {argv[1]});
    std::ostream& out = file.stream();
    out << "bdnnf " << bdnnf::VERSION << " nvars " << r.nvars << "\n";
    for (const auto& [k, v] : r.header_kv) out << "meta " << k << " " << v << "\n";
    r.scan([&](uint64_t id, const bdnnf::Node& n) {
      out << id;
      if (n.kind == bdnnf::K_AND) {
        ands++;
        out << " and";
        for (uint64_t k : n.kids) out << " " << ref(k);
        if (!n.units.empty()) {
          out << " units";
          for (int l : n.units) out << " " << l;
        }
        if (!n.free.empty()) {
          out << " free";
          for (uint32_t v : n.free) out << " " << v;
        }
      } else {
        ors++;
        arcs += n.arcs.size();
        out << " or";
        for (size_t i = 0; i < n.arcs.size(); i++) {
          out << (i ? " ;" : "");
          for (int l : n.arcs[i].lits) out << " " << l;
          out << " -> " << ref(n.arcs[i].child);
        }
      }
      out << "\n";
    });
    for (size_t j = 0; j < r.defs.nodes.size(); j++)
      out << "defnode " << r.nvars + 1 + j << " " << r.defs.nodes[j].first << " " << r.defs.nodes[j].second << "\n";
    for (const auto& [v, rf] : r.defs.defs) out << "def " << v << " " << rf << "\n";
    out << "root " << ref(r.root) << "\n";
    const std::string ps = bdnnf::props_str(r.props, r.unknown_props);
    out << "props" << (ps.empty() ? "" : " ") << ps << "\n";
    for (const auto& [k, v] : r.footer_kv) out << "meta " << k << " " << v << "\n";
    file.finish(std::to_string(r.nvars) + " vars, " + std::to_string(ands) + " AND nodes, " +
                std::to_string(ors) + " OR nodes with " + std::to_string(arcs) + " arcs");
  } catch (const bdnnf::Error& e) {
    throw bdnnf::Error(std::string(argv[1]) + ": " + e.what());
  }
  return EXIT_SUCCESS;
}

int bdnnf_dump_proof(int argc, char** argv) {
  bdnnf::files_only(argc, argv, 2);
  if (argc < 2) throw bdnnf::UsageError("no proof given");
  bdnnf::OutFile file(argc == 3 ? argv[2] : "-", {argv[1]});
  const uint64_t steps = proof_to_text(argv[1], file.stream());
  file.finish(std::to_string(steps) + " steps");
  return EXIT_SUCCESS;
}
