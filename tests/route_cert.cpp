// SPDX-License-Identifier: MIT

// Unit test of RouteCert (proof/unicert.hpp): what a direct route writes is in the certificate, and nothing of a
// route that cancelled. With a file name, the certificate is kept there: check-arjun proves 4 for a CNF with 2
// variables and no clause. Also compressed, where the lines go through gzip at the end.

#include <cstdio>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "proof/unicert.hpp"

using GanakInt::RouteCert;
using GanakInt::UniCert;

// The certificate of a CNF with 2 variables and no clause (the input is entry 0), in the file `name`
static int write(const std::string& name) {
  int problems = 0;
  UniCert cert(name);
  RouteCert route(cert, false, [&] {
    problems++;
    return UniCert::Address(0);
  });
  // A route that finds out late that it has no proof, and had asked for another library
  auto p = route.begin();
  cert.library("tables");
  (void)cert.apply("formula", {p});
  route.cancel();
  if (route.certified()) {
    std::cerr << "FAILED: certified after cancel()" << std::endl;
    return 1;
  }
  // One that has: both variables are free
  p = route.begin();
  const auto formula = cert.apply("formula", {p});
  const auto learnt = cert.apply("start", {formula});
  const auto index = cert.apply("index", {learnt});
  const auto vars = cert.literal("int", "6");
  const auto empty = cert.apply("empty", {learnt, vars, vars});
  const auto kept = cert.entry("int", "6");
  const auto same = cert.apply("same", {formula, kept});
  const auto branch = cert.literal("Branch", "[[],[],[1,2],[]]");
  const auto all = cert.apply("imply", {learnt, index, empty, "[]", branch});
  cert.forget({vars, branch});
  cert.forget({kept, index});
  route.done(cert.apply("whole", {all, same, p}));
  if (!route.certified() || problems != 2) {
    std::cerr << "FAILED: not certified after done(), or " << problems << " problems" << std::endl;
    return 1;
  }
  cert.finish();
  return 0;
}

int main(int argc, char** argv) {
  const std::string name = argc > 1 ? argv[1] : "route_cert_test.out";
  if (write(name) != 0) return 1;
  std::ifstream in(name);
  std::stringstream got;
  got << in.rdbuf();
  in.close();
  if (argc <= 1) std::remove(name.c_str());
  std::string first = "library arjun input";
  first.resize(8 + UniCert::max_library + 6, ' ');  // all first lines have this length
  const std::string want = first + "\n"
    "formula 0\n"
    "start 1\n"
    "index 2\n"
    "empty 2 =6 =6\n"
    "literal int 6\n"
    "same 1 5\n"
    "imply 2 3 4 [] [[],[],[1,2],[]]\n"
    "delete 5 3\n"
    "whole 7 6 0\n";
  if (got.str() != want) {
    std::cerr << "FAILED: the certificate is\n" << got.str() << std::endl;
    return 1;
  }
#ifndef _WIN32
  // Compressed: the same lines, through gzip at the end
  const std::string packed = name + ".gz";
  if (write(packed) != 0) return 1;
  FILE* z = popen(("gzip -dc '" + packed + "'").c_str(), "r");
  std::string text;
  char buf[256];
  for (size_t n; z && (n = std::fread(buf, 1, sizeof buf, z)) > 0;) text.append(buf, n);
  const bool ok = z && pclose(z) == 0;
  const bool left = std::ifstream(packed + ".tmp").good() || std::ifstream(packed + ".tmp.gz").good();
  std::remove(packed.c_str());
  if (!ok || text != want || left) {
    std::cerr << "FAILED: the compressed certificate is\n" << text << std::endl;
    return 1;
  }
#endif
  return 0;
}
