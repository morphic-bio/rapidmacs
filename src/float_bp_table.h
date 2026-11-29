#pragma once
#include <algorithm>
#include <cstdint>
#include <vector>

namespace chromap {
namespace peaks {
// Open-addressing float32-bits -> bp-count accumulator for the p-to-q table.
class FloatBpTable {
 public:
  explicit FloatBpTable(size_t expected) {
    size_t cap = 1024;
    while (cap < expected * 2) cap <<= 1;
    Alloc(cap);
  }
  void Add(uint32_t key, int64_t bp) {
    size_t i = Hash(key) & mask_;
    while (used_[i]) {
      if (keys_[i] == key) {
        counts_[i] += bp;
        return;
      }
      i = (i + 1) & mask_;
    }
    used_[i] = 1;
    keys_[i] = key;
    counts_[i] = bp;
    if (++size_ * 10 > (mask_ + 1) * 7) Grow();
  }
  template <typename F>
  void ForEach(F f) const {
    for (size_t i = 0; i <= mask_; ++i)
      if (used_[i]) f(keys_[i], counts_[i]);
  }
  size_t size() const { return size_; }
  void Clear() {
    std::fill(used_.begin(), used_.end(), 0);
    size_ = 0;
  }

 private:
  // Murmur3's 32-bit finalizer. Score bit patterns share their high bits, and
  // the multiplicative hash used before left long runs of occupied slots when
  // many workers' scores were merged (18.6 billion slots skipped for 39 million
  // insertions on a 102 GB input; 68 million with this mixer). Entries are read
  // back and sorted by score, so the slot order never reaches the output.
  static size_t Hash(uint32_t x) {
    x ^= x >> 16;
    x *= 0x85ebca6bU;
    x ^= x >> 13;
    x *= 0xc2b2ae35U;
    x ^= x >> 16;
    return x;
  }
  void Alloc(size_t cap) {
    mask_ = cap - 1;
    size_ = 0;
    keys_.assign(cap, 0);
    counts_.assign(cap, 0);
    used_.assign(cap, 0);
  }
  void Grow() {
    std::vector<uint32_t> ok;
    std::vector<int64_t> oc;
    std::vector<uint8_t> ou;
    ok.swap(keys_);
    oc.swap(counts_);
    ou.swap(used_);
    Alloc((mask_ + 1) * 2);
    for (size_t i = 0; i < ok.size(); ++i)
      if (ou[i]) Add(ok[i], oc[i]);
  }
  size_t mask_ = 0, size_ = 0;
  std::vector<uint32_t> keys_;
  std::vector<int64_t> counts_;
  std::vector<uint8_t> used_;
};

}  // namespace peaks
}  // namespace chromap
