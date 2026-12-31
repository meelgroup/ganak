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

// Delete frames, spec-bdnnf.md 3.2: a node's last use is only known once the whole circuit is written.
// From the end to the start, its last use is its first: only the nodes in use are in memory, never the whole circuit.

#pragma once

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include "bdnnf.hpp"

namespace bdnnf {

// Rewrites the file with delete frames. It must not have any yet.
inline void add_deletes(const std::string& path) {
  Reader r;
  r.open(path);
  const auto& frames = r.frames;
  if (frames.empty()) return;
  for (const auto& fr : frames) if (fr.nnodes == 0) throw Error("the circuit has delete frames already");

  using File = std::unique_ptr<FILE, int (*)(FILE*)>;
  const std::string to = std::filesystem::canonical(path).string();
  const std::string tmp = to + ".tmp";
  const std::string side = to + ".deletes";  // the delete frames' payloads, the last one first
  const File in(fopen(path.c_str(), "rb"), fclose);
  File out(fopen(tmp.c_str(), "wb"), fclose);
  File dels(fopen(side.c_str(), "w+b"), fclose);
  if (!in || !out || !dels) throw Error("cannot open for writing: " + tmp);
  try {
    uint64_t written = 0;
    std::vector<uint8_t> buf;
    const auto write = [&](const std::vector<uint8_t>& b) {
      if (fwrite(b.data(), 1, b.size(), out.get()) != b.size()) throw Error("write error: " + tmp);
      written += b.size();
    };
    const auto read_from = [&](FILE* f, uint64_t size) {
      buf.resize(size);
      if (fread(buf.data(), 1, size, f) != size) throw Error("unexpected end of file");
    };
    const auto read = [&](uint64_t size) { read_from(in.get(), size); };
    const auto frame = [](uint8_t kind, const std::vector<uint8_t>& p) {
      return frame_bytes(kind, CODEC_RAW, 0, p.data(), p.size(), p.size(), crc32c(p.data(), p.size()));
    };

    std::vector<std::pair<uint64_t, uint64_t>> places(frames.size());  // in `dels`: offset and size
    uint64_t at = 0;
    std::unordered_set<uint64_t> live;
    std::vector<uint64_t> dead;
    size_t fi = frames.size() - 1;
    const auto frame_done = [&] {
      for (uint64_t c = frames[fi].first_id; c < frames[fi].first_id + frames[fi].nnodes; c++) live.erase(c);
      std::erase(dead, r.root);
      if (!dead.empty() && fi + 1 < frames.size()) {
        std::sort(dead.begin(), dead.end());
        std::vector<uint8_t> runs;
        uint64_t nruns = 0;
        uint64_t after = 0;
        for (size_t i = 0; i < dead.size(); nruns++) {
          const uint64_t from = dead[i];
          put_varint(runs, from - after);
          for (after = from; i < dead.size() && dead[i] == after; i++) after++;
          put_varint(runs, after - from - 1);
        }
        std::vector<uint8_t> p;
        put_varint(p, nruns);
        p.insert(p.end(), runs.begin(), runs.end());
        if (fwrite(p.data(), 1, p.size(), dels.get()) != p.size()) throw Error("write error: " + side);
        places[fi] = {at, p.size()};
        at += p.size();
      }
      dead.clear();
    };
    const auto use = [&](uint64_t c) { if (c >= 2 && live.insert(c).second) dead.push_back(c); };
    r.scan_backward([&](uint64_t id, const Node& n) {
      while (id < frames[fi].first_id) {
        frame_done();
        fi--;
      }
      use(id);
      for (const uint64_t c : n.kids) use(c);
      for (const auto& a : n.arcs) use(a.child);
    });
    frame_done();

    read(frames[0].offset);
    write(buf);
    std::vector<uint8_t> index;
    uint64_t num = 0;
    for (size_t i = 0; i < frames.size(); i++) {
      read(frames[i].size);
      write(buf);
      put_varint(index, frames[i].size);
      put_varint(index, frames[i].nnodes);
      num++;
      if (places[i].second == 0) continue;
      if (fseeko(dels.get(), (off_t)places[i].first, SEEK_SET) != 0) throw Error("seek failed: " + side);
      read_from(dels.get(), places[i].second);
      const auto f = frame(FRAME_DELETE, buf);
      write(f);
      put_varint(index, f.size());
      put_varint(index, 0);
      num++;
    }

    const uint64_t rest = std::filesystem::file_size(path) - (frames.back().offset + frames.back().size);
    read(rest);
    const uint64_t footer = get_le(buf.data() + rest - TRAILER, 8) - (frames.back().offset + frames.back().size);
    write({buf.begin(), buf.begin() + footer});
    Cursor c(buf.data() + footer + FRAME_HEAD, rest - footer - FRAME_HEAD - FRAME_TAIL - TRAILER);
    std::vector<uint8_t> p;
    for (int i = 0; i < 4; i++) put_varint(p, c.varint());
    for (uint64_t k = 2 * c.varint(); k > 0; k--) (void)c.varint();
    put_varint(p, num);
    p.insert(p.end(), index.begin(), index.end());
    p.insert(p.end(), c.p, c.end);
    std::vector<uint8_t> t;
    put_le(t, written, 8);
    t.insert(t.end(), END_MAGIC, END_MAGIC + 8);
    write(frame(FRAME_FOOTER, p));
    write(t);
    if (fclose(out.release()) != 0) throw Error("write error on close: " + tmp);
    std::filesystem::rename(tmp, to);
    std::remove(side.c_str());
  } catch (...) {
    std::remove(tmp.c_str());
    std::remove(side.c_str());
    throw;
  }
}

}  // namespace bdnnf
