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

// bdnnf stats: the shape of a circuit as "key value" lines, for scripts.
// Usage: bdnnf stats <in.bdnnf>

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "bdnnf.hpp"

int bdnnf_stats(int argc, char** argv) {
  if (argc != 2 || argv[1][0] == '-') {
    std::cerr << "usage: bdnnf stats <in.bdnnf>" << std::endl;
    return EXIT_FAILURE;
  }
  const std::string path = argv[1];
  try {
    bdnnf::Reader r;
    r.open(path);
    const uint64_t n = r.nnodes + 2;
    std::vector<uint32_t> depth(n, 0), parents(n, 0);
    uint64_t ands = 0, ors = 0, and_kids = 0, and_kids_max = 0, and_units = 0, and_free = 0;
    uint64_t ands_with_units = 0, ands_with_free = 0, kids_const = 0;
    uint64_t or_arcs = 0, or_arcs_max = 0, ors_1 = 0, ors_gt2 = 0;
    uint64_t arc_lits = 0, arc_lits_max = 0, arcs_no_lits = 0, arcs_to_t = 0, arcs_to_f = 0;
    r.scan([&](uint64_t id, const bdnnf::Node& nd) {
      uint32_t d = 0;
      auto child = [&](uint64_t c) {
        parents[c]++;
        d = std::max(d, depth[c]);
      };
      if (nd.kind == bdnnf::K_AND) {
        ands++;
        and_kids += nd.kids.size();
        and_kids_max = std::max<uint64_t>(and_kids_max, nd.kids.size());
        and_units += nd.units.size();
        and_free += nd.free.size();
        ands_with_units += !nd.units.empty();
        ands_with_free += !nd.free.empty();
        for (uint64_t c : nd.kids) {
          kids_const += c < 2;
          child(c);
        }
      } else {
        ors++;
        or_arcs += nd.arcs.size();
        or_arcs_max = std::max<uint64_t>(or_arcs_max, nd.arcs.size());
        ors_1 += nd.arcs.size() == 1;
        ors_gt2 += nd.arcs.size() > 2;
        for (const auto& a : nd.arcs) {
          arc_lits += a.lits.size();
          arc_lits_max = std::max<uint64_t>(arc_lits_max, a.lits.size());
          arcs_no_lits += a.lits.empty();
          arcs_to_t += a.child == 1;
          arcs_to_f += a.child == 0;
          child(a.child);
        }
      }
      depth[id] = d + 1;
    });
    std::vector<char> reach(n, 0);
    reach[r.root] = 1;
    uint64_t reachable = 0, shared = 0;
    r.scan_backward([&](uint64_t id, const bdnnf::Node& nd) {
      if (!reach[id]) return;
      reachable++;
      shared += parents[id] > 1;
      if (nd.kind == bdnnf::K_AND) for (uint64_t c : nd.kids) reach[c] = 1;
      else for (const auto& a : nd.arcs) reach[a.child] = 1;
    });
    uint64_t frame_nodes_max = 0;
    for (const auto& fr : r.frames) frame_nodes_max = std::max<uint64_t>(frame_nodes_max, fr.nnodes);
    auto list_len = [](const std::string& s) {
      std::istringstream ss(s);
      uint64_t k = 0;
      for (std::string x; ss >> x;) k++;
      return k;
    };
    const bool projected = r.has(r.header_kv, "projection");
    const std::string props = bdnnf::props_str(r.props, r.unknown_props);

    std::cout
      << "nvars " << r.nvars << "\n"
      << "projected " << projected << "\n"
      << "projection " << (projected ? list_len(r.get(r.header_kv, "projection")) : r.nvars) << "\n"
      << "projection_defined " << list_len(r.get(r.header_kv, "projection-defined")) << "\n"
      << "nodes " << r.nnodes << "\n"
      << "and " << ands << "\n"
      << "or " << ors << "\n"
      << "edges " << r.nedges << "\n"
      << "lits " << r.nlits << "\n"
      << "root " << (r.root == 0 ? "F" : r.root == 1 ? "T" : "node") << "\n"
      << "reachable " << reachable << "\n"
      << "dead " << r.nnodes - reachable << "\n"
      << "shared " << shared << "\n"
      << "depth " << depth[r.root] << "\n"
      << "and_kids " << and_kids << "\n"
      << "and_kids_max " << and_kids_max << "\n"
      << "and_kids_const " << kids_const << "\n"
      << "and_units " << and_units << "\n"
      << "and_free " << and_free << "\n"
      << "and_with_units " << ands_with_units << "\n"
      << "and_with_free " << ands_with_free << "\n"
      << "or_arcs " << or_arcs << "\n"
      << "or_arcs_max " << or_arcs_max << "\n"
      << "or_1_arc " << ors_1 << "\n"
      << "or_gt2_arcs " << ors_gt2 << "\n"
      << "arc_lits " << arc_lits << "\n"
      << "arc_lits_max " << arc_lits_max << "\n"
      << "arcs_no_lits " << arcs_no_lits << "\n"
      << "arcs_to_T " << arcs_to_t << "\n"
      << "arcs_to_F " << arcs_to_f << "\n"
      << "defs " << r.defs.defs.size() << "\n"
      << "def_nodes " << r.defs.nodes.size() << "\n"
      << "frames " << r.frames.size() << "\n"
      << "frame_nodes_max " << frame_nodes_max << "\n"
      << "props " << (props.empty() ? "-" : props) << "\n"
      << "bytes " << std::filesystem::file_size(path) << "\n";
  } catch (const bdnnf::Error& e) {
    std::cerr << "bdnnf stats: " << path << ": " << e.what() << std::endl;
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
