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

// Usage:  bdnnf compact <in.bdnnf> <out.bdnnf>

#include <cstdlib>
#include <iostream>
#include <string>

#include "bdnnf_cli.hpp"
#include "bdnnf_compact.hpp"

int bdnnf_compact(int argc, char** argv) {
  bdnnf::files_only(argc, argv, 2);
  if (argc < 3) throw bdnnf::UsageError(argc < 2 ? "no circuit given" : "no output file given");
  const std::string in = argv[1], to = argv[2];
  if (in == to || bdnnf::same_file(in, to)) throw bdnnf::Error("input and output must differ");
  bdnnf::Reader r;
  try {
    r.open(in);
  } catch (const bdnnf::Error& e) {
    throw bdnnf::Error(in + ": " + e.what());
  }
  bdnnf::Writer w;
  w.open(to, r.nvars, r.header_kv);
  const auto st = bdnnf::compact(r, w);
  bdnnf::say_written(to, std::to_string(st.out_nodes) + " nodes, from " + std::to_string(st.in_nodes) + " (" +
                         std::to_string(st.reachable) + " reachable)");
  return EXIT_SUCCESS;
}
