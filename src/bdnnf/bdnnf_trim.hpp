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

// Makes the circuit and proof of `ganak --certify` ready for a checker: drops the nodes and steps that nothing needs, and
// says after which place the others are not used any more (delete frames, spec-bdnnf.md 3.2, and `d` steps, spec-proof.md).
// Seen from the end, the first use is the last one, and what has no use by the time it is made is not needed. So only
// what is in use at one place is in memory, never a whole file.

#pragma once

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <queue>
#include <string>
#include <vector>

#include "../proof/proof_write.hpp"
#include "bdnnf.hpp"
#include "flat_map.hpp"

namespace bdnnf {

struct TrimStats {
  uint64_t nodes = 0, nodes_kept = 0, edges_kept = 0, steps = 0, steps_kept = 0;
};

class Trim {
public:
  // blocks: of the proof, from its ProofWriter; empty: found by reading the proof once more. frame_target: see Writer.
  // The outputs must be other files than the inputs.
  static TrimStats run(const std::string& circuit, const std::string& proof, const std::string& circuit_to,
                       const std::string& proof_to, std::vector<ProofWriter::Block> blocks = {},
                       const size_t frame_target = Writer().frame_target) {
    Trim t(circuit, proof, circuit_to, proof_to, std::move(blocks));
    try {
      t.proof_backward();
      t.circuit_backward();
      t.circuit_forward(circuit_to, frame_target);
      t.proof_forward(proof_to);
    } catch (...) {
      std::remove(circuit_to.c_str());
      std::remove(proof_to.c_str());
      throw;
    }
    return t.st;
  }

  // Replaces both files
  static TrimStats in_place(const std::string& circuit, const std::string& proof, std::vector<ProofWriter::Block> blocks,
                            const size_t frame_target) {
    const std::string c = std::filesystem::canonical(circuit).string(), p = std::filesystem::canonical(proof).string();
    const auto st = run(c, p, c + ".tmp", p + ".tmp", std::move(blocks), frame_target);
    std::filesystem::rename(c + ".tmp", c);
    std::filesystem::rename(p + ".tmp", p);
    return st;
  }

private:
  using Bytes = std::vector<uint8_t>;

  static void read_at(FILE* f, const uint64_t from, const uint64_t size, Bytes& b) {
    b.resize(size);
    if (fseeko(f, (off_t)from, SEEK_SET) != 0 || (size && fread(b.data(), 1, size, f) != size)) throw Error("unexpected end of file");
  }
  static void write(FILE* f, const Bytes& b) {
    if (!b.empty() && fwrite(b.data(), 1, b.size(), f) != b.size()) throw Error("write error");
  }

  // A temporary file of records, written once, then read by number
  struct Side {
    const std::string path;
    std::unique_ptr<FILE, int (*)(FILE*)> f;
    std::vector<uint64_t> at;  // where each record starts
    uint64_t end = 0;

    explicit Side(const std::string& _path) : path(_path), f(fopen(path.c_str(), "w+b"), fclose) {
      if (!f) throw Error("cannot open for writing: " + path);
    }
    ~Side() { std::remove(path.c_str()); }
    Side(const Side&) = delete;
    Side& operator=(const Side&) = delete;
    void add(const Bytes& b) {
      write(f.get(), b);
      at.push_back(end);
      end += b.size();
    }
    void get(const size_t i, Bytes& b) const { read_at(f.get(), at[i], (i + 1 < at.size() ? at[i + 1] : end) - at[i], b); }
  };

  TrimStats st;
  Reader r;
  std::unique_ptr<FILE, int (*)(FILE*)> pf;
  std::vector<ProofWriter::Block> blocks;
  uint64_t proof_start = 0, proof_size = 0;
  int64_t nvars = 0, num_input = 0;
  Side steps, mentions;  // of the proof's blocks, the last one first
  Side nodes, renamed;   // of the circuit's frames, the last one first; and the first one first
  uint64_t new_root = 0;

  Trim(const std::string& circuit, const std::string& proof, const std::string& circuit_to, const std::string& proof_to,
       std::vector<ProofWriter::Block> _blocks)
      : pf(fopen(proof.c_str(), "rb"), fclose), blocks(std::move(_blocks)), steps(proof_to + ".steps"), mentions(proof_to + ".nodes"),
        nodes(circuit_to + ".nodes"), renamed(circuit_to + ".names") {
    r.open(circuit);
    if (!pf) throw Error("cannot open " + proof);
    proof_size = std::filesystem::file_size(proof);
    Bytes b;
    read_at(pf.get(), 0, std::min<uint64_t>(proof_size, 32), b);
    if (b.size() < 8 || memcmp(b.data(), ProofWriter::magic, 8) != 0) throw Error(proof + " is not a proof of ganak --certify");
    Cursor c(b.data() + 8, b.size() - 8);
    nvars = (int64_t)c.varint();
    num_input = (int64_t)c.varint();
    proof_start = (uint64_t)(c.p - b.data());
    if (blocks.empty()) find_blocks();
  }

  struct Step {
    uint64_t kind = 0;  // the lowest two bits of its first number
    int64_t id = 0;
    std::vector<uint64_t> lits;   // as in the file, but a node as (its ID, 1 or 3)
    std::vector<uint64_t> lit_nodes;
    std::vector<int64_t> hints;
    uint64_t arc = 0;
    void clear() {
      lits.clear();
      lit_nodes.clear();
      hints.clear();
    }
  };
  enum Want { NODES, HINTS, ALL };
  // Reads one step, and adds what is wanted of it to s: the nodes, also the hints, also the literals.
  // id and node: of the step before, updated
  template <Want want>
  static void read_step(Cursor& c, Step& s, int64_t& id, int64_t& node) {
    const uint64_t x = c.varint();
    s.kind = x & 3;
    if (s.kind != 3) id++;
    s.id = id;
    const auto next_node = [&](const uint64_t d) {
      node += (int64_t)(d >> 1) ^ -(int64_t)(d & 1);
      if (node < 2) throw Error("the proof has no such node");
      s.lit_nodes.push_back((uint64_t)node);
    };
    if (s.kind == 1) {
      next_node(x >> 2);
      s.arc = c.varint();
      return;
    }
    if (s.kind == 0) for (uint64_t k = x >> 2; k > 0; k--) {
      const uint64_t l = c.varint();
      if (l & 1) next_node(l >> 2);
      if constexpr (want == ALL) s.lits.push_back(l & 1 ? l & 3 : l);
    } else if (x > 3) throw Error("unknown step in the proof");
    if (s.kind == 2) return;
    if (want == NODES || s.kind == 3) {
      c.skip_varints(c.varint());
      return;
    }
    const int64_t now = id;
    for (uint64_t k = c.varint(); k > 0; k--) {
      const uint64_t h = c.varint();
      const int64_t i = h & 1 ? (int64_t)(h >> 1) : now - (int64_t)(h >> 1);
      if (i <= 0 || i >= now) throw Error("the proof uses a clause before it is there");
      s.hints.push_back(i);
    }
  }

  void find_blocks() {
    int64_t id = num_input, node = 0, max_node = 0;
    Bytes b;
    Step s;
    uint64_t from = proof_start, size = ProofWriter::block_size;
    while (from < proof_size) {
      blocks.push_back({from, id, node, max_node});
      read_at(pf.get(), from, std::min(2 * size, proof_size - from), b);
      Cursor c(b.data(), b.size());
      const uint8_t* done = c.p;
      const bool all = from + b.size() == proof_size;
      while (!c.done() && (uint64_t)(done - b.data()) < ProofWriter::block_size) {
        const auto old_id = id, old_node = node;
        s.clear();
        try {
          read_step<NODES>(c, s, id, node);
        } catch (const Truncated&) {
          if (all) throw;
          id = old_id;
          node = old_node;
          break;
        }
        done = c.p;
        for (const uint64_t n : s.lit_nodes) max_node = std::max(max_node, (int64_t)n);
      }
      if (done == b.data()) {  // a step that is longer than that
        blocks.pop_back();
        size *= 2;
        if (size > 1ULL << 30) throw Error("a step of the proof is too long");
        continue;
      }
      from += (uint64_t)(done - b.data());
      size = ProofWriter::block_size;
    }
  }
  void read_block(const size_t i, Bytes& b) const {
    read_at(pf.get(), blocks[i].offset, (i + 1 < blocks.size() ? blocks[i + 1].offset : proof_size) - blocks[i].offset, b);
  }

  // Steps to keep, each with the clauses not used after it; nodes not mentioned after the block.
  void proof_backward() {
    Bytes b, rec;
    Step s;
    std::vector<int64_t> ids;
    std::vector<uint64_t> found;
    struct End { size_t hints, nodes; };  // of a step, in those
    std::vector<End> ends;
    struct Kept { uint64_t skipped; int64_t id; size_t dead; };  // skipped: dropped steps after it. dead: where its clauses end
    std::vector<Kept> kept;
    std::vector<int64_t> dead;
    FlatMap live, later;  // clauses; nodes that are mentioned later, if they can be mentioned before
    std::priority_queue<uint64_t> later_nodes;
    bool last_step = true;
    for (size_t i = blocks.size(); i-- > 0;) {
      read_block(i, b);
      ids.clear();
      s.clear();
      ends.clear();
      kept.clear();
      dead.clear();
      found.clear();
      Cursor c(b.data(), b.size());
      int64_t id = blocks[i].last, node = blocks[i].node;
      while (!c.done()) {
        read_step<HINTS>(c, s, id, node);
        if (s.kind == 3) continue;
        ids.push_back(s.id);
        ends.push_back({s.hints.size(), s.lit_nodes.size()});
      }
      uint64_t skipped = 0;
      for (size_t k = ids.size(); k-- > 0;) {
        if (!live.erase((uint64_t)ids[k]) && !last_step) {
          skipped++;
          continue;
        }
        for (size_t h = k ? ends[k - 1].hints : 0; h < ends[k].hints; h++)
          if (s.hints[h] > num_input && live.insert((uint64_t)s.hints[h]) && !last_step) dead.push_back(s.hints[h]);
        last_step = false;
        kept.push_back({skipped, ids[k], dead.size()});
        skipped = 0;
        for (size_t n = k ? ends[k - 1].nodes : 0; n < ends[k].nodes; n++)
          if (later.insert(s.lit_nodes[n])) found.push_back(s.lit_nodes[n]);
      }
      st.steps += ids.size();
      st.steps_kept += kept.size();
      rec.clear();
      put_varint(rec, skipped);  // before the first one that is kept
      put_varint(rec, kept.size());
      for (size_t k = kept.size(); k-- > 0;) {
        const size_t from = k ? kept[k - 1].dead : 0;
        put_varint(rec, kept[k].skipped);
        put_varint(rec, kept[k].dead - from);
        for (size_t d = from; d < kept[k].dead; d++) put_varint(rec, (uint64_t)(kept[k].id - dead[d]));
      }
      steps.add(rec);
      const auto max_node = (uint64_t)blocks[i].max_node;
      for (const uint64_t n : found) {
        if (n > max_node) later.erase(n);
        else later_nodes.push(n);
      }
      for (; !later_nodes.empty() && later_nodes.top() > max_node; later_nodes.pop()) later.erase(later_nodes.top());
      rec.clear();
      put_varint(rec, found.size());
      for (const uint64_t n : found) put_varint(rec, n);
      mentions.add(rec);
    }
  }

  // Reads one node. fn(where, child): for each child, the cursor is after it. Adds up the literals
  template <class Fn>
  static void read_children(Cursor& c, const uint64_t self, uint64_t& lits, Fn&& fn) {
    const uint8_t tag = c.byte();
    const auto skip_lits = [&] {
      const uint64_t k = c.varint();
      lits += k;
      c.skip_varints(k);
    };
    const auto child = [&] {
      const uint8_t* at = c.p;
      const uint64_t ref = c.varint();
      if (ref >= self) throw Error("child reference out of range at node " + std::to_string(self));
      fn(at, ref < 2 ? ref : self - ref + 1);
    };
    if (tag == K_OR) {
      for (uint64_t k = c.varint(); k > 0; k--) {
        skip_lits();
        child();
      }
    } else if ((tag & ~(TAG_UNITS | TAG_FREE)) == K_AND) {
      for (uint64_t k = c.varint(); k > 0; k--) child();
      if (tag & TAG_UNITS) skip_lits();
      if (tag & TAG_FREE) skip_lits();
    } else throw Error("unknown node kind at node " + std::to_string(self));
  }

  // Nodes to keep, and those not used after the frame.
  void circuit_backward() {
    const auto& frames = r.frames;
    FlatMap used, in_proof;  // by a later node; by the proof
    std::vector<uint64_t> kept, dead, children;
    std::vector<size_t> ends;
    Bytes raw, rec;
    size_t next_block = blocks.size();
    bool any = false;
    // The nodes of the proof's blocks that can have a node from `first` on
    const auto read_mentions = [&](const uint64_t first) {
      while (next_block > 0 && (next_block == blocks.size() || (uint64_t)blocks[next_block].max_node >= first)) {
        next_block--;
        mentions.get(blocks.size() - 1 - next_block, rec);
        Cursor c(rec.data(), rec.size());
        for (uint64_t k = c.varint(); k > 0; k--) in_proof.insert(c.varint());
      }
    };
    const auto use = [&](const uint64_t c) { if (c >= 2 && used.insert(c) && c != r.root) dead.push_back(c); };
    for (size_t fi = frames.size(); fi-- > 0;) {
      if (frames[fi].nnodes == 0) {
        nodes.add({});
        continue;
      }
      const uint64_t first = frames[fi].first_id, end = first + frames[fi].nnodes;
      read_mentions(first);
      r.load_frame(fi, raw);
      children.clear();
      ends.clear();
      kept.clear();
      dead.clear();
      Cursor c(raw.data(), raw.size());
      uint64_t lits = 0;
      for (uint64_t id = first; id < end; id++) {
        read_children(c, id, lits, [&](const uint8_t*, const uint64_t child) { children.push_back(child); });
        ends.push_back(children.size());
      }
      if (!c.done()) throw Error("trailing bytes in frame");
      for (size_t i = ends.size(); i-- > 0;) {
        const uint64_t id = first + i;
        const bool by_proof = in_proof.erase(id);
        const bool is_used = used.erase(id);
        if (!is_used && !by_proof && id != r.root) continue;
        kept.push_back((uint64_t)i << 1 | (by_proof ? 1 : 0));
        if (!is_used && id != r.root) dead.push_back(id);
        for (size_t k = i ? ends[i - 1] : 0; k < ends[i]; k++) use(children[k]);
      }
      st.nodes += frames[fi].nnodes;
      if (!any) dead.clear();  // nothing comes after it
      any |= !kept.empty();
      rec.clear();
      put_varint(rec, kept.size());
      for (size_t k = kept.size(); k-- > 0;) put_varint(rec, kept[k]);
      put_varint(rec, dead.size());
      for (const uint64_t d : dead) put_varint(rec, end - d);
      nodes.add(rec);
    }
    read_mentions(0);
    if (!in_proof.empty()) throw Error("the proof is about a node that the circuit does not have");
  }

  void circuit_forward(const std::string& to, const size_t frame_target) {
    const auto& frames = r.frames;
    Writer w;
    w.frame_target = frame_target;
    w.delete_frames = true;
    if (!r.compressed) w.zstd_level = 0;
    w.open(to, r.nvars, r.header_kv);
    FlatMap name;
    Bytes raw, rec, names, node;
    std::vector<uint64_t> dead;
    new_root = r.root;
    for (size_t fi = 0; fi < frames.size(); fi++) {
      names.clear();
      if (frames[fi].nnodes != 0) {
        nodes.get(frames.size() - 1 - fi, rec);
        Cursor k(rec.data(), rec.size());
        uint64_t kept = k.varint();
        if (kept != 0) {
          r.load_frame(fi, raw);
          Cursor c(raw.data(), raw.size());
          uint64_t at = k.varint();
          for (uint64_t i = 0; i < frames[fi].nnodes && kept > 0; i++) {
            const uint64_t id = frames[fi].first_id + i;
            const uint64_t me = w.next_id();
            uint64_t lits = 0, edges = 0;
            if (at >> 1 != i) {
              read_children(c, id, lits, [](const uint8_t*, uint64_t) {});
              continue;
            }
            node.clear();
            const uint8_t* from = c.p;
            read_children(c, id, lits, [&](const uint8_t* where, const uint64_t child) {
              edges++;
              if (child < 2) return;
              const uint64_t* now = name.find(child);
              if (!now) throw Error("a dropped node is used");
              node.insert(node.end(), from, where);
              put_varint(node, me - *now + 1);
              from = c.p;
            });
            node.insert(node.end(), from, c.p);
            w.add_record(node, edges, lits);
            name.insert(id, me);
            st.nodes_kept++;
            if (id == r.root) new_root = me;
            if (at & 1) {
              put_varint(names, id);
              put_varint(names, me);
            }
            if (--kept > 0) at = k.varint();
          }
        }
        const uint64_t end = frames[fi].first_id + frames[fi].nnodes;
        dead.clear();
        for (uint64_t d = k.varint(); d > 0; d--) {
          const uint64_t id = end - k.varint();
          dead.push_back(*name.find(id));
          name.erase(id);
        }
        if (!dead.empty()) w.unused(dead);
      }
      renamed.add(names);
    }
    st.edges_kept = w.num_edges();
    w.finish(new_root, r.props, r.footer_kv, &r.defs);
  }

  void proof_forward(const std::string& to) {
    std::unique_ptr<FILE, int (*)(FILE*)> out(fopen(to.c_str(), "wb"), fclose);
    if (!out) throw Error("cannot open for writing: " + to);
    Bytes b, rec, o, names;
    read_at(pf.get(), 0, proof_start, o);
    write(out.get(), o);
    FlatMap name, node_name;
    size_t next_frame = 0;
    const auto name_of = [&](const uint64_t node) {
      for (;;) {
        if (const uint64_t* now = node_name.find(node)) return *now;
        if (next_frame == renamed.at.size()) throw Error("the proof needs a dropped node");
        renamed.get(next_frame++, names);
        Cursor c(names.data(), names.size());
        while (!c.done()) {
          const uint64_t from = c.varint();
          node_name.insert(from, c.varint());
        }
      }
    };
    int64_t last = num_input;
    int64_t node_before = 0;
    const auto put_node = [&](const uint64_t node, const uint64_t low) {
      const int64_t d = (int64_t)name_of(node) - node_before;
      node_before += d;
      put_varint(o, (((uint64_t)d << 1) ^ (uint64_t)(d >> 63)) << 2 | low);
    };
    Step s;
    for (size_t i = 0; i < blocks.size(); i++) {
      read_block(i, b);
      steps.get(blocks.size() - 1 - i, rec);
      Cursor k(rec.data(), rec.size());
      uint64_t skip = k.varint();
      uint64_t left = k.varint();
      Cursor c(b.data(), b.size());
      int64_t id = blocks[i].last, node = blocks[i].node;
      o.clear();
      while (left > 0) {
        s.clear();
        if (skip > 0) {
          read_step<NODES>(c, s, id, node);
          skip -= s.kind != 3;
          continue;
        }
        read_step<ALL>(c, s, id, node);
        if (s.kind == 3) continue;
        left--;
        last++;
        if (s.kind == 1) {
          put_node(s.lit_nodes[0], 1);
          put_varint(o, s.arc);
        } else if (s.kind == 2) put_varint(o, 2);
        else {
          put_varint(o, (uint64_t)s.lits.size() << 2);
          size_t n = 0;
          for (const uint64_t l : s.lits) {
            if (l & 1) put_node(s.lit_nodes[n++], l);
            else put_varint(o, l);
          }
          put_varint(o, s.hints.size());
          for (const int64_t h : s.hints) put_id(o, h, last, name);
        }
        name.insert((uint64_t)id, (uint64_t)last);
        skip = k.varint();
        const uint64_t dead = k.varint();
        if (dead > 0) {
          put_varint(o, 3);
          put_varint(o, dead);
          for (uint64_t d = 0; d < dead; d++) {
            const int64_t h = id - (int64_t)k.varint();
            put_id(o, h, last + 1, name);
            name.erase((uint64_t)h);
          }
        }
      }
      write(out.get(), o);
      mentions.get(blocks.size() - 1 - i, rec);
      Cursor m(rec.data(), rec.size());
      for (uint64_t n = m.varint(); n > 0; n--) node_name.erase(m.varint());
    }
    if (fclose(out.release()) != 0) throw Error("write error on close: " + to);
  }
  void put_id(Bytes& o, const int64_t h, const int64_t now, const FlatMap& name) const {
    if (h <= num_input) {
      put_varint(o, (uint64_t)h << 1 | 1);
      return;
    }
    const uint64_t* to = name.find((uint64_t)h);
    if (!to) throw Error("a dropped step is used");
    put_varint(o, ((uint64_t)now - *to) << 1);
  }
};

}  // namespace bdnnf
