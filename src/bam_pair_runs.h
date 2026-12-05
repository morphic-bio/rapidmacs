#pragma once
#include "rapidmacs/bam_run_bytes.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <htslib/khash.h>
#include <cstring>
#include <iterator>
#include <map>

namespace chromap {
namespace peaks {
namespace bam_pairs {

inline uint32_t FloatBits(float v) {
  uint32_t u;
  std::memcpy(&u, &v, sizeof(u));
  return u;
}
inline float AsFloat(uint32_t u) {
  float v;
  std::memcpy(&v, &u, sizeof(v));
  return v;
}
inline uint64_t Key(float treatment, float background) {
  return uint64_t(FloatBits(treatment)) << 32 | FloatBits(background);
}
inline uint64_t Hash(uint64_t key) {
  key ^= key >> 30;
  key *= UINT64_C(0xbf58476d1ce4e5b9);
  key ^= key >> 27;
  key *= UINT64_C(0x94d049bb133111eb);
  return key ^ (key >> 31);
}

inline khint_t PairHash32(uint64_t key) { return static_cast<khint_t>(Hash(key)); }
KHASH_INIT(pair_ordinal, uint64_t, uint32_t, 1, PairHash32, kh_int64_hash_equal)

// Each writer owns a growing khash. Packed ordinals remain stable on resize.
class PairIndex {
 public:
  PairIndex() : table_(kh_init(pair_ordinal)) {
    if (!table_) throw std::bad_alloc();
  }
  ~PairIndex() { kh_destroy(pair_ordinal, table_); }
  PairIndex(const PairIndex&) = delete;
  PairIndex& operator=(const PairIndex&) = delete;

  // A worker reuses its own allocation for the next chromosome or key
  // partition. Ordinals start at zero in each new dictionary.
  void Clear() {
    if (!kh_size(table_)) return;
    kh_clear(pair_ordinal, table_);
    std::fill_n(recent_, 4096, Recent{});
  }

  uint32_t Intern(uint64_t key, std::vector<uint64_t>* keys, int depth_slot = -1) {
    auto& recent = recent_[depth_slot < 0 ? Hash(key) >> 52 : size_t(depth_slot)];
    if (recent.slot && recent.key == key) return recent.slot - 1;
    int inserted = 0;
    const khint_t it = kh_put(pair_ordinal, table_, key, &inserted);
    if (inserted < 0) throw std::bad_alloc();
    if (inserted) {
      if (keys->size() == UINT32_MAX) throw std::length_error("too many distinct BAM pairs");
      kh_value(table_, it) = uint32_t(keys->size());
      keys->push_back(key);
    }
    const uint32_t id = kh_value(table_, it);
    recent.key = key;
    recent.slot = id + 1;
    return id;
  }

 private:
  struct Recent { uint64_t key; uint32_t slot; };
  Recent recent_[4096]{};
  khash_t(pair_ordinal)* table_;
};

// The former shared memo admitted 75% of its 4,096 + ... + 4,194,304
// generation slots. The bounded mode divides that key budget across workers.
constexpr size_t kMemoEntries = 4193280;
KHASH_INIT(pair_score, uint64_t, float, 1, PairHash32, kh_int64_hash_equal)
class WorkerScoreMemo {
 public:
  WorkerScoreMemo() : table_(kh_init(pair_score)) {
    if (!table_) throw std::bad_alloc();
  }
  ~WorkerScoreMemo() { kh_destroy(pair_score, table_); }
  WorkerScoreMemo(const WorkerScoreMemo&) = delete;
  WorkerScoreMemo& operator=(const WorkerScoreMemo&) = delete;

  void Reset(size_t expected, size_t budget) {
    limit_ = std::min(expected, budget);
    kh_clear(pair_score, table_);
    const size_t slots = limit_ + (limit_ + 2) / 3;
    if (slots > kh_n_buckets(table_) && kh_resize(pair_score, table_, khint_t(slots)) < 0)
      throw std::bad_alloc();
  }
  void Save(uint64_t key, float score) {
    if (kh_size(table_) == limit_) return;
    int inserted;
    const khint_t it = kh_put(pair_score, table_, key, &inserted);
    if (inserted < 0) throw std::bad_alloc();
    kh_value(table_, it) = score;
  }
  bool Find(uint64_t key, float* score) const {
    const khint_t it = kh_get(pair_score, table_, key);
    if (it == kh_end(table_)) return false;
    *score = kh_value(table_, it);
    return true;
  }

 private:
  size_t limit_ = 0;
  khash_t(pair_score)* table_;
};

inline khint_t ScoreHash32(uint32_t score_bits) {
  return khint_t((uint64_t(score_bits) * UINT64_C(0x9e3779b97f4a7c15)) >> 32);
}
KHASH_INIT(score_bp, uint32_t, int64_t, 1, ScoreHash32, kh_int_hash_equal)

// One histogram per scoring worker. Only that worker may mutate it until the
// scoring barrier. Each finished histogram is then visited once for reduction.
class WorkerHistogram {
 public:
  WorkerHistogram() : table_(kh_init(score_bp)) {
    if (!table_) throw std::bad_alloc();
  }
  ~WorkerHistogram() { kh_destroy(score_bp, table_); }
  WorkerHistogram(const WorkerHistogram&) = delete;
  WorkerHistogram& operator=(const WorkerHistogram&) = delete;

  void Reserve(size_t expected) {
    // khash bucket counts are 32-bit powers of two. When a reservation cannot
    // be represented, leave sizing to incremental inserts and their error check.
    if (!expected || expected > (size_t(1) << 30)) return;
    const size_t slots = expected + (expected + 2) / 3;
    if (kh_resize(score_bp, table_, khint_t(slots)) < 0) throw std::bad_alloc();
  }

  void Add(uint32_t score_bits, int64_t bp) {
    int inserted;
    const khint_t it = kh_put(score_bp, table_, score_bits, &inserted);
    if (inserted < 0) throw std::bad_alloc();
    if (inserted) kh_value(table_, it) = bp;
    else kh_value(table_, it) += bp;
  }

  template<class Visit>
  void ForEach(Visit visit) const {
    for (khint_t i = kh_begin(table_); i != kh_end(table_); ++i) {
      if (kh_exist(table_, i)) visit(kh_key(table_, i), kh_value(table_, i));
    }
  }
  size_t size() const { return kh_size(table_); }

 private:
  khash_t(score_bp)* table_;
};

// Each coordinate tag identifies how to recover its pair ordinal. Dictionary
// ordinals are assigned in first-seen order, so a new key has an implied ID.
enum class PairCode : uint8_t { same, fresh, back, plus_one, minus_one, near, medium, absolute };

struct PairCursor {
  uint32_t id = 0, previous = 0, next = 0;

  PairCode Classify(uint32_t value) const {
    if (value == next) return PairCode::fresh;
    if (value == previous) return PairCode::back;
    const int64_t delta = int64_t(value) - id;
    if (delta == 1) return PairCode::plus_one;
    if (delta == -1) return PairCode::minus_one;
    if (delta >= -128 && delta <= 127) return PairCode::near;
    if (delta >= -32768 && delta <= 32767) return PairCode::medium;
    return PairCode::absolute;
  }

  size_t WriteChange(BamRunBytes& data, PairCode code, uint32_t value) {
    size_t bytes = 0;
    if (code == PairCode::near) {
      data.Put(uint8_t(value - id + 128));
      bytes = 1;
    } else if (code == PairCode::medium) {
      const uint16_t offset = uint16_t(value - id + 32768);
      data.Put(uint8_t(offset));
      data.Put(uint8_t(offset >> 8));
      bytes = 2;
    } else if (code == PairCode::absolute) {
      const size_t start = data.size();
      const uint32_t prefix = std::min(value, 0xffffffu);
      data.Put(uint8_t(prefix));
      data.Put(uint8_t(prefix >> 8));
      data.Put(uint8_t(prefix >> 16));
      if (value >= 0xffffffu) data.Varint(value - 0xffffffu);
      bytes = data.size() - start;
    } else if (code == PairCode::fresh) {
      ++next;
    }
    previous = id;
    id = value;
    return bytes;
  }

  void ReadChange(BamRunBytes::Reader& data, PairCode code) {
    const uint32_t old = id;
    switch (code) {
      case PairCode::fresh: id = next++; break;
      case PairCode::back: id = previous; break;
      case PairCode::plus_one: ++id; break;
      case PairCode::minus_one: --id; break;
      case PairCode::near: id += uint32_t(data.Get()) - 128; break;
      case PairCode::medium: {
        uint32_t offset = data.Get();
        offset |= uint32_t(data.Get()) << 8;
        id += offset - 32768;
        break;
      }
      case PairCode::absolute:
        id = data.Get();
        id |= uint32_t(data.Get()) << 8;
        id |= uint32_t(data.Get()) << 16;
        if (id == 0xffffffu) id += uint32_t(data.Varint());
        break;
      case PairCode::same: return;
    }
    previous = old;
  }
};

// A positive span counts aligned base pairs. After the genome-wide fold, a
// duplicate entry instead stores a negative reference to its representative.
// Each chromosome has at most INT32_MAX positive-width runs, so 31 ordinal
// bits and 32 chromosome bits fit below the sign bit.
struct PairLocation {
  uint32_t chrom, id;

  int64_t Reference() const {
    return -1 - int64_t((uint64_t(chrom) << 31) | id);
  }
  static PairLocation FromReference(int64_t reference) {
    const uint64_t bits = uint64_t(-(reference + 1));
    return {uint32_t(bits >> 31), uint32_t(bits & INT32_MAX)};
  }
};

// A block can contain a passing pair only if some passing treatment at or
// below its maximum has a background at or above its minimum.
class PassingBackgrounds {
 public:
  explicit PassingBackgrounds(float scale) : scale_(scale),
      dense_limit_(FloatBits(float(kMaxDenseDepth) * scale)),
      inverse_scale_(std::isnormal(scale) && scale > 0 &&
                     std::isfinite(AsFloat(dense_limit_)) ? 1.0 / scale : 0.0) {}

  void Add(uint64_t key) {
    const uint32_t treatment = uint32_t(key >> 32);
    // Nonnegative float bits preserve order. Adding one leaves zero for
    // "no passing pair" and allows a real background of zero to pass.
    const uint32_t value = uint32_t(key) + 1;
    if (inverse_scale_ && treatment <= dense_limit_) {
      // Use the integer slot only when scaling it reproduces the original bits.
      const size_t depth = NearestDepth(treatment);
      if (Treatment(depth) == treatment) {
        if (depth >= dense_.size()) dense_.resize(depth + 1);
        dense_[depth] = std::max(dense_[depth], value);
        return;
      }
    }
    auto& maximum = sparse_[treatment];
    maximum = std::max(maximum, value);
  }

  bool empty() const { return dense_.empty() && sparse_.empty(); }

  void BuildPrefixMaxima() {
    for (size_t i = 1; i < dense_.size(); ++i)
      dense_[i] = std::max(dense_[i], dense_[i - 1]);
    uint32_t maximum = 0;
    for (auto& entry : sparse_) {
      maximum = std::max(maximum, entry.second);
      entry.second = maximum;
    }
  }

  bool MayPass(uint32_t treatment, uint32_t background) const {
    if (!dense_.empty()) {
      size_t depth = dense_.size() - 1;
      if (treatment < Treatment(depth)) {
        depth = NearestDepth(treatment);
        // A block maximum between two grid values includes only the lower one.
        if (Treatment(depth) > treatment) --depth;
      }
      if (dense_[depth] > background) return true;
    }
    if (sparse_.empty()) return false;
    const auto upper = sparse_.upper_bound(treatment);
    return upper != sparse_.begin() && std::prev(upper)->second > background;
  }

 private:
  // At most 65,536 directly indexed depths per chromosome. Very large depths or
  // exact float keys off the integer-depth grid cost one entry per distinct depth.
  static constexpr size_t kMaxDenseDepth = 65535;
  size_t NearestDepth(uint32_t bits) const {
    return size_t(double(AsFloat(bits)) * inverse_scale_ + 0.5);
  }
  uint32_t Treatment(size_t depth) const { return FloatBits(float(depth) * scale_); }
  float scale_;
  uint32_t dense_limit_;
  double inverse_scale_;
  std::vector<uint32_t> dense_;
  std::map<uint32_t, uint32_t> sparse_;
};

struct Chromosome {
  static constexpr size_t kRegionBlockRows = 256;
  struct RegionBlock {
    size_t offset;
    PairCursor cursor;
    int32_t start;
    uint32_t max_treatment, min_background;
  };
  std::vector<RegionBlock> region_blocks;
  BamRunBytes data;
  std::vector<uint64_t> keys;
  std::vector<int64_t> bp;
  std::vector<float> scores;
  // Keep only the 64-boundary checkpoints that start a new scoring task.
  static constexpr unsigned kCheckpoint = 64;
  static constexpr unsigned kPairsPerTask = 512;
  std::vector<uint32_t> task_ends;
  size_t rows = 0, changes = 0, index_bytes = 0;
  // A piece of a chromosome begins after `start`, where the previous piece's
  // last row ends. Rows are written relative to `previous`, which starts there.
  int32_t start = 0, previous = 0;
  PairCursor cursor;
  uint64_t previous_key = 0;

  void Add(int32_t end, uint64_t key, bool summit, PairIndex& index, int depth_slot = -1) {
    if (rows % kCheckpoint == 0 &&
        keys.size() - (task_ends.empty() ? 0 : task_ends.back()) >= kPairsPerTask)
      task_ends.push_back(uint32_t(keys.size()));
    const bool change = !rows || previous_key != key;
    // Save decoder state before this row. Even an unchanged pair can start a block.
    const uint32_t treatment = key >> 32, background = uint32_t(key);
    if (rows % kRegionBlockRows == 0) {
      region_blocks.push_back({data.size(), cursor, previous, treatment, background});
    } else if (change) {
      auto& block = region_blocks.back();
      block.max_treatment = std::max(block.max_treatment, treatment);
      block.min_background = std::min(block.min_background, background);
    }
    const uint32_t gap = uint32_t(end - previous);
    const uint32_t id = change ? index.Intern(key, &keys, depth_slot) : cursor.id;
    const PairCode code = change ? cursor.Classify(id) : PairCode::same;
    data.Varint((uint64_t(gap) - 1) * 16 + uint8_t(code) * 2 + summit);
    if (change) {
      previous_key = key;
      if (id == bp.size()) bp.push_back(0);
      index_bytes += cursor.WriteChange(data, code, id);
      ++changes;
    }
    bp[id] += gap;
    previous = end;
    ++rows;
  }

  template<class Visit>
  void ForEach(Visit visit) const {
    DecodeRows(0, data.size(), rows, start, PairCursor(), visit);
  }

  template<class Pass, class Visit>
  void ForEachPassing(float treatment_scale, Pass pass, Visit visit) const {
    PassingBackgrounds passing(treatment_scale);
    for (size_t i = 0; i < keys.size(); ++i)
      if (pass(scores[i])) passing.Add(keys[i]);
    if (passing.empty()) return;
    passing.BuildPrefixMaxima();
    for (size_t b = 0; b < region_blocks.size(); ++b) {
      const auto& block = region_blocks[b];
      if (!passing.MayPass(block.max_treatment, block.min_background)) continue;
      const size_t end = b + 1 < region_blocks.size() ? region_blocks[b + 1].offset : data.size();
      const size_t count = std::min(size_t(kRegionBlockRows), rows - b * kRegionBlockRows);
      bool pair_passes = pass(scores[block.cursor.id]);
      DecodeRows(block.offset, end, count, block.start, block.cursor,
                 [&](int32_t lo, int32_t hi, uint32_t id, bool changed, bool summit) {
                   if (changed) pair_passes = pass(scores[id]);
                   if (pair_passes) visit(lo, hi, id, summit);
                 });
    }
  }

 private:
  template<class Visit>
  void DecodeRows(size_t offset, size_t end, size_t count, int32_t lo, PairCursor current,
                  Visit&& visit) const {
    BamRunBytes::Reader reader(data, offset, end);
    for (size_t i = 0; i < count; ++i) {
      const uint64_t tag = reader.Varint();
      const int32_t hi = lo + int32_t((tag >> 4) + 1);
      const auto code = PairCode((tag >> 1) & 7);
      if (code != PairCode::same) current.ReadChange(reader, code);
      visit(lo, hi, current.id, code != PairCode::same, bool(tag & 1));
      lo = hi;
    }
  }
};

}  // namespace bam_pairs
}  // namespace peaks
}  // namespace chromap
