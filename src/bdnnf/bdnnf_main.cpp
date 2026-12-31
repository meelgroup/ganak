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

// bdnnf: queries and conversions of BDNNF circuits (spec-bdnnf.md).

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

#include "bdnnf_cli.hpp"

int bdnnf_verify(int argc, char** argv);
int bdnnf_dump_proof(int argc, char** argv);
int bdnnf_query(int argc, char** argv);
int bdnnf_stream(int argc, char** argv);
int bdnnf_dump(int argc, char** argv);
int bdnnf_to_d4(int argc, char** argv);
int bdnnf_to_scpog(int argc, char** argv);
int bdnnf_to_cert(int argc, char** argv);
int bdnnf_dot(int argc, char** argv);
int bdnnf_compact(int argc, char** argv);
int bdnnf_stats(int argc, char** argv);

namespace {
struct Cmd {
  const char* name;
  int (*fn)(int, char**);
  const char* args;
  const char* help;
};
const Cmd cmds[] = {
  {"verify", bdnnf_verify, "<in.bdnnf> [--expect-count N] [--cnf <file.cnf>]... [-q]",
   "check the format, every claimed property, and (--cnf) the CNF"},
  {"count", bdnnf_query, "<in.bdnnf> [--cnf <file.cnf>] [--assume L1,L2,...]",
   "weighted/projected model count, under --assume"},
  {"sample", bdnnf_query, "<in.bdnnf> [-n N] [--seed S] [--cnf <file.cnf>] [--assume L1,L2,...] [--full] [-o out]",
   "weighted/uniform random models, under --assume"},
  {"enum", bdnnf_query, "<in.bdnnf> [-n N] [--start I] [--cnf <file.cnf>] [--assume L1,L2,...] [--full] [-o out]",
   "enumerate the models, from --start I, -n at most"},
  {"lits", bdnnf_query, "<in.bdnnf> [--cnf <file.cnf>] [--assume L1,L2,...]",
   "weighted/projected count of the models with each literal"},
  {"batch", bdnnf_query, "<in.bdnnf> <queries> [--sat] [--cnf <file.cnf>] [--cache GB]",
   "answer a file of count (or --sat) queries, each a line of literals"},
  {"atomic", bdnnf_query, "<in.bdnnf> [--cross] [--cnf <file.cnf>] [--assume L1,L2,...]",
   "atomic sets: vars equal (--cross: or opposite) in every model"},
  {"twise", bdnnf_query, "<in.bdnnf> [-t T] [--seed S] [--cnf <file.cnf>] [--assume L1,L2,...] [--full] [-o out]",
   "samples covering every satisfiable t-tuple of literals (-t)"},
  {"twise-check", bdnnf_query, "<in.bdnnf> <samples> [-t T] [--cnf <file.cnf>] [--assume L1,L2,...]",
   "check that samples cover every satisfiable t-tuple (-t)"},
  {"opt", bdnnf_query, "<in.bdnnf> --obj <file> [-k K] [--min] [--full] [--cnf <file.cnf>] [--assume L1,L2,...]",
   "the k best models under a linear objective (--obj: lines of 'literal value')"},
  {"core", bdnnf_query, "<in.bdnnf> [--cnf <file.cnf>] [--assume L1,L2,...]",
   "literals true in every model (core; negated: dead)"},
  {"stream", bdnnf_stream, "<in.bdnnf> [--cnf <file.cnf>] [--cache GB]",
   "answer queries from stdin, the circuit opened once"},
  {"compact", bdnnf_compact, "<in.bdnnf> <out.bdnnf>", "drop unreachable nodes and merge identical ones"},
  {"stats", bdnnf_stats, "<in.bdnnf>", "the circuit's shape (node kinds, arcs, depth, sharing, ...) as key value lines"},
  {"dump", bdnnf_dump, "<in.bdnnf> [out.txt]", "print as text"},
  {"dump-proof", bdnnf_dump_proof, "<proof> [out.txt]", "print a proof as text"},
  {"to-d4", bdnnf_to_d4, "<in.bdnnf> [out.nnf]", "convert to d4 .nnf"},
  {"to-scpog", bdnnf_to_scpog, "<in.bdnnf> --cnf <file.cnf> --proof <proof> [out.scpog]",
   "convert a certified circuit and its proof to SCPOG"},
  {"to-cert", bdnnf_to_cert, "<in.bdnnf> --cnf <file.cnf> --proof <proof> [--arjun <proof.arjun>] [--input <out.input>] [out.cert]",
   "one certificate of the count from the proofs of Arjun and of the circuit, for a generic checker"},
  {"dot", bdnnf_dot, "<in.bdnnf> [out.dot]", "render as Graphviz DOT"},
};

bool is_help(const char* a) { return std::strcmp(a, "-h") == 0 || std::strcmp(a, "--help") == 0; }

void print_help(std::ostream& out) {
  out << "bdnnf: queries on BDNNF d-DNNF circuits, from Ganak\n"
         "Ideas and code from ddnnife by Sundermann, Raab, Hess, Thum and Schaefer,\n"
         "  \"Reusing d-DNNFs for Efficient Feature-Model Counting\", ACM TOSEM 2024,\n"
         "  practical-kc/ddnnife on GitHub\n\n"
         "Usage: bdnnf <command> [args]   (bdnnf <command> -h for its args)\n"
         "--verb 0: print only answers and errors\n\n";
  size_t w = 0;
  for (const auto& c : cmds) w = std::max(w, std::strlen(c.name));
  for (const auto& c : cmds)
    out << "  " << c.name << std::string(w + 2 - std::strlen(c.name), ' ') << c.help << "\n";
}

int run(const Cmd& c, int argc, char** argv) {
  const std::string usage = std::string("Usage: bdnnf ") + c.name + " " + c.args + " [--verb 0]\n";
  for (int i = 1; i < argc; i++)
    if (is_help(argv[i])) {
      std::cout << usage << c.help << "\n";
      return EXIT_SUCCESS;
    }
  try {
    std::vector<char*> args;
    for (int i = 0; i < argc; i++) {
      if (std::strcmp(argv[i], "--verb") == 0) bdnnf::verb = (int)bdnnf::uint_value(argc, argv, i, INT32_MAX);
      else args.push_back(argv[i]);
    }
    args.push_back(nullptr);
    return c.fn((int)args.size() - 1, args.data());
  } catch (const bdnnf::UsageError& e) {
    std::cerr << "bdnnf " << c.name << ": " << e.what() << "\n" << usage;
  } catch (const std::exception& e) {
    std::cerr << "bdnnf " << c.name << ": " << e.what() << "\n";
  }
  return EXIT_FAILURE;
}
}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    print_help(std::cerr);
    return EXIT_FAILURE;
  }
  if (is_help(argv[1])) {
    print_help(std::cout);
    return EXIT_SUCCESS;
  }
  for (const auto& c : cmds)
    if (std::strcmp(argv[1], c.name) == 0) return run(c, argc - 1, argv + 1);
  std::cerr << "bdnnf: unknown command '" << argv[1] << "', see bdnnf -h\n";
  return EXIT_FAILURE;
}
