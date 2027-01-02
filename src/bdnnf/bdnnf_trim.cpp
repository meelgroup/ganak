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

#include <cstdlib>
#include <string>
#include <vector>

#include "bdnnf_cli.hpp"
#include "bdnnf_trim.hpp"

int bdnnf_trim(int argc, char** argv) {
  std::vector<std::string> files;
  size_t frame = bdnnf::Writer().frame_target;
  for (int i = 1; i < argc; i++) {
    const std::string a = argv[i];
    if (a == "--frame") frame = std::max<size_t>(1, bdnnf::uint_value(argc, argv, i));
    else if (files.size() == 4 || a[0] == '-') bdnnf::bad_arg(a);
    else files.push_back(a);
  }
  if (files.size() != 4) throw bdnnf::UsageError("needs a circuit, its proof, and two output files");
  for (size_t i = 0; i < 4; i++)
    for (size_t j = std::max<size_t>(2, i + 1); j < 4; j++)
      if (files[i] == files[j] || bdnnf::same_file(files[i], files[j])) throw bdnnf::Error("inputs and outputs must differ");
  const auto st = bdnnf::Trim::run(files[0], files[1], files[2], files[3], {}, frame);
  bdnnf::say_written(files[2], std::to_string(st.nodes_kept) + " nodes, from " + std::to_string(st.nodes));
  bdnnf::say_written(files[3], std::to_string(st.steps_kept) + " steps, from " + std::to_string(st.steps));
  return EXIT_SUCCESS;
}
