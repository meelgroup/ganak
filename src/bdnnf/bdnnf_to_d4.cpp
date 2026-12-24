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

// bdnnf to-d4: convert a BDNNF file to the d4 .nnf text format, for legacy
// consumers (ddnnife and co.). Root = 1, ids contiguous, reachable nodes only;
// free variables become OR(v, -v) nodes.
//
// Usage:  bdnnf to-d4 <in.bdnnf> [out.nnf]      ("-" or omitted out => stdout)

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>

#include "bdnnf_cli.hpp"
#include "ddnnf_io.hpp"

int bdnnf_to_d4(int argc, char** argv) {
  bdnnf::files_only(argc, argv, 2);
  if (argc < 2) throw bdnnf::UsageError("no circuit given");
  ddnnf_io::Circuit c;
  std::string err;
  if (!ddnnf_io::load(argv[1], c, err)) throw bdnnf::Error(err);
  if (!c.defs.empty())
    throw bdnnf::Error(std::string(argv[1]) + " defines vars by AIGs (a definitions frame), which the d4 format cannot hold");
  bdnnf::OutFile file(argc == 3 ? argv[2] : "-", {argv[1]});
  ddnnf_io::write_d4(file.stream(), c);
  file.finish("a circuit over " + std::to_string(c.nvars) + " vars");
  return EXIT_SUCCESS;
}
