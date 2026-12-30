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

#pragma once

#include <cstdio>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

#include "bdnnf.hpp"

namespace bdnnf {

// Rewrites the file with delete frames. It must not have any yet.
inline void add_deletes(const std::string& path) {
  constexpr uint32_t none = UINT32_MAX;
  Reader r;
  r.open(path);
  const auto& frames = r.frames;
  if (frames.empty() || frames.size() >= none || r.nnodes >= none) return;
  std::vector<uint32_t> last(r.nnodes + 2);
  size_t fi = 0;
  r.scan([&](uint64_t id, const Node& n) {
    while (id >= frames[fi].first_id + frames[fi].nnodes) fi++;
    last[id] = fi;
    for (const uint64_t c : n.kids) last[c] = fi;
    for (const auto& a : n.arcs) last[a.child] = fi;
  }, [](uint64_t, uint64_t) { throw Error("the circuit has delete frames already"); });

  // From here on last[c] is the next node of the same list, in increasing order, 0 at its end
  std::vector<uint32_t> first(frames.size(), 0);
  for (uint64_t c = last.size(); c-- > 2;) {
    if (c == r.root) continue;
    const uint32_t at = last[c];
    last[c] = first[at];
    first[at] = c;
  }

  using File = std::unique_ptr<FILE, int (*)(FILE*)>;
  const std::string to = std::filesystem::canonical(path).string();
  const std::string tmp = to + ".tmp";
  const File in(fopen(path.c_str(), "rb"), fclose);
  File out(fopen(tmp.c_str(), "wb"), fclose);
  if (!in || !out) throw Error("cannot open for writing: " + tmp);
  try {
    uint64_t written = 0;
    std::vector<uint8_t> buf;
    const auto write = [&](const std::vector<uint8_t>& b) {
      if (fwrite(b.data(), 1, b.size(), out.get()) != b.size()) throw Error("write error: " + tmp);
      written += b.size();
    };
    const auto read = [&](uint64_t size) {
      buf.resize(size);
      if (fread(buf.data(), 1, size, in.get()) != size) throw Error("unexpected end of file");
    };
    const auto frame = [](uint8_t kind, const std::vector<uint8_t>& p) {
      return frame_bytes(kind, CODEC_RAW, 0, p.data(), p.size(), p.size(), crc32c(p.data(), p.size()));
    };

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
      if (first[i] == 0 || i + 1 == frames.size()) continue;
      std::vector<uint8_t> runs;
      uint64_t nruns = 0;
      uint64_t after = 0;
      for (uint32_t c = first[i]; c != 0;) {
        const uint64_t from = c;
        put_varint(runs, from - after);
        do {
          after = (uint64_t)c + 1;
          c = last[c];
        } while (c == after);
        put_varint(runs, after - from - 1);
        nruns++;
      }
      std::vector<uint8_t> p;
      put_varint(p, nruns);
      p.insert(p.end(), runs.begin(), runs.end());
      const auto f = frame(FRAME_DELETE, p);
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
  } catch (...) {
    std::remove(tmp.c_str());
    throw;
  }
}

}  // namespace bdnnf
