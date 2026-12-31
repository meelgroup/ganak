// SPDX-License-Identifier: MIT

// Adds the deletion of each clause after its last use to a proof of `ganak --compile --certify`, so that a checker
// needs to keep only the clauses in use. From the end to the start, its last use is its first: only the clauses in use
// are in memory, never the whole proof.

#pragma once

#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include "../bdnnf/bdnnf.hpp"
#include "proof_write.hpp"

// blocks: of the whole proof, in order. The clauses of the CNF are not deleted.
inline void add_proof_deletes(const std::string& path, const std::vector<ProofWriter::Block>& blocks, const int64_t num_input) {
  using bdnnf::Error;
  using bdnnf::put_varint;
  using File = std::unique_ptr<FILE, int (*)(FILE*)>;
  const std::string to = std::filesystem::canonical(path).string();
  const std::string tmp = to + ".tmp";
  const std::string side = to + ".deletes";  // what to add to each block, the last block first
  const uint64_t total = std::filesystem::file_size(to);
  const File in(fopen(to.c_str(), "rb"), fclose);
  File out(fopen(tmp.c_str(), "wb"), fclose);
  File dels(fopen(side.c_str(), "w+b"), fclose);
  if (!in || !out || !dels) throw Error("cannot open for writing: " + tmp);
  try {
    const auto read = [](FILE* f, uint64_t from, uint64_t size, std::vector<uint8_t>& b) {
      b.resize(size);
      if (fseeko(f, (off_t)from, SEEK_SET) != 0 || fread(b.data(), 1, size, f) != size) throw Error("unexpected end of the proof");
    };
    const auto write = [](FILE* f, const uint8_t* p, uint64_t size) {
      if (fwrite(p, 1, size, f) != size) throw Error("write error at the deletions of the proof");
    };
    const auto size_of = [&](size_t i) { return (i + 1 < blocks.size() ? blocks[i + 1].offset : total) - blocks[i].offset; };

    struct Ended { size_t at; int64_t id; size_t hints; };  // ends of a step in the block and in all_hints
    std::vector<Ended> steps;
    std::vector<int64_t> all_hints, dead;
    std::vector<std::vector<uint8_t>> adds;
    std::vector<uint8_t> buf, extra;
    std::vector<std::pair<uint64_t, uint64_t>> places(blocks.size());
    std::unordered_set<int64_t> live;
    uint64_t at = 0;
    bool last_step = true;
    for (size_t i = blocks.size(); i-- > 0;) {
      read(in.get(), blocks[i].offset, size_of(i), buf);
      steps.clear();
      all_hints.clear();
      bdnnf::Cursor c(buf.data(), buf.size());
      int64_t id = blocks[i].last;
      while (!c.done()) {
        const uint64_t x = c.varint();
        id++;
        if ((x & 3) == 3) throw Error("the proof has deletions already");
        if ((x & 3) == 1) (void)c.varint();
        if ((x & 3) == 0) {
          for (uint64_t k = x >> 2; k > 0; k--) (void)c.varint();
          for (uint64_t k = c.varint(); k > 0; k--) {
            const uint64_t h = c.varint();
            if (!(h & 1)) all_hints.push_back(id - (int64_t)(h >> 1));
          }
        }
        steps.push_back({(size_t)(c.p - buf.data()), id, all_hints.size()});
      }
      // each: the place in the block, then the bytes to add there
      adds.clear();
      for (size_t s = steps.size(); s-- > 0;) {
        dead.clear();
        for (size_t h = s ? steps[s - 1].hints : 0; h < steps[s].hints; h++)
          if (all_hints[h] > num_input && live.insert(all_hints[h]).second) dead.push_back(all_hints[h]);
        if (live.erase(steps[s].id) == 0) dead.push_back(steps[s].id);
        if (std::exchange(last_step, false) || dead.empty()) continue;
        std::vector<uint8_t> d;
        put_varint(d, 3);
        put_varint(d, dead.size());
        for (const int64_t h : dead) put_varint(d, (uint64_t)(steps[s].id + 1 - h) << 1);
        std::vector<uint8_t> e;
        put_varint(e, steps[s].at);
        put_varint(e, d.size());
        e.insert(e.end(), d.begin(), d.end());
        adds.push_back(std::move(e));
      }
      extra.clear();
      for (size_t k = adds.size(); k-- > 0;) extra.insert(extra.end(), adds[k].begin(), adds[k].end());
      write(dels.get(), extra.data(), extra.size());
      places[i] = {at, extra.size()};
      at += extra.size();
    }

    const uint64_t start = blocks.empty() ? total : blocks[0].offset;
    read(in.get(), 0, start, buf);
    write(out.get(), buf.data(), buf.size());
    for (size_t i = 0; i < blocks.size(); i++) {
      read(in.get(), blocks[i].offset, size_of(i), buf);
      read(dels.get(), places[i].first, places[i].second, extra);
      bdnnf::Cursor c(extra.data(), extra.size());
      size_t done = 0;
      while (!c.done()) {
        const uint64_t upto = c.varint(), size = c.varint();
        write(out.get(), buf.data() + done, upto - done);
        write(out.get(), c.p, size);
        c.p += size;
        done = upto;
      }
      write(out.get(), buf.data() + done, buf.size() - done);
    }
    if (fclose(out.release()) != 0) throw Error("write error on close: " + tmp);
    std::filesystem::rename(tmp, to);
    std::remove(side.c_str());
  } catch (...) {
    std::remove(tmp.c_str());
    std::remove(side.c_str());
    throw;
  }
}
