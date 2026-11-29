#ifndef CHROMAP_PEAK_CALLER_MACS3_PACKED_POSITIONS_H_
#define CHROMAP_PEAK_CALLER_MACS3_PACKED_POSITIONS_H_

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace chromap {
namespace peaks {

// Strictly ascending int32 positions stored as one byte per position.
//
// Controlled calling keeps the union of the treatment and control
// breakpoints of every chromosome (hundreds of millions of positions on deep
// ChIP-seq) until peak regions are known, but only ever reads the few that fall
// inside peaks. Consecutive gaps are almost always below 256, so each position
// is stored as its gap from the previous one; a gap outside 1..255 stores 0 and
// the true (int32) gap in a side array. Every kBlock-th position is also stored
// absolutely so that a range can be reached without decoding from the start.
// The sequence is returned exactly as pushed (including a first element or any
// gap of any sign), so it is interchangeable with a std::vector<int32_t> for
// the operations below.
class Macs3PackedPositions {
 public:
  void clear() {
    std::vector<uint8_t>().swap(gap_);
    std::vector<int32_t>().swap(escapes_);
    std::vector<int32_t>().swap(block_pos_);
    std::vector<size_t>().swap(block_escape_);
    last_ = 0;
  }
  void reserve(size_t n) { gap_.reserve(n); }
  bool empty() const { return gap_.empty(); }
  size_t size() const { return gap_.size(); }
  // Precondition: !empty().
  int32_t back() const { return last_; }

  void push_back(int32_t p) {
    const size_t i = gap_.size();
    if (i % kBlock == 0) {
      block_pos_.push_back(p);
      block_escape_.push_back(escapes_.size());
      gap_.push_back(1);  // placeholder; the position is in block_pos_
    } else {
      const int64_t d = static_cast<int64_t>(p) - static_cast<int64_t>(last_);
      if (d >= 1 && d <= 255) {
        gap_.push_back(static_cast<uint8_t>(d));
      } else {
        gap_.push_back(0);
        escapes_.push_back(static_cast<int32_t>(d));
      }
    }
    last_ = p;
  }

  // Calls fn(p), in order, for every stored position with lo < p < hi. The
  // sequence must be ascending (as the vector it replaces had to be).
  template <typename Fn>
  void ForEachBetween(int32_t lo, int32_t hi, Fn fn) const {
    if (gap_.empty()) return;
    // Last block whose first position is <= lo (or block 0).
    size_t b = static_cast<size_t>(
        std::upper_bound(block_pos_.begin(), block_pos_.end(), lo) -
        block_pos_.begin());
    b = b == 0 ? 0 : b - 1;
    size_t i = b * kBlock;
    size_t e = block_escape_[b];
    int32_t p = block_pos_[b];
    for (;;) {
      if (p > lo) {
        if (p >= hi) return;
        fn(p);
      }
      if (++i >= gap_.size()) return;
      if (i % kBlock == 0) {
        p = block_pos_[i / kBlock];
        e = block_escape_[i / kBlock];
      } else if (gap_[i] != 0) {
        p += gap_[i];
      } else {
        p += escapes_[e++];
      }
    }
  }

  // Where a previous ForEachBetween call stopped, so that a following call
  // with a larger lo resumes there instead of searching for its block and
  // decoding from the block start.
  struct Cursor {
    bool valid = false;
    size_t i = 0;
    size_t e = 0;
    int32_t p = 0;
  };

  // ForEachBetween that resumes from, and updates, *cur. Visits exactly the
  // same positions in the same order; *cur only decides where decoding starts
  // (at the remembered element when its position is <= lo, else at the block
  // that contains lo).
  template <typename Fn>
  void ForEachBetween(int32_t lo, int32_t hi, Fn fn, Cursor* cur) const {
    if (gap_.empty()) return;
    size_t i, e;
    int32_t p;
    // Resume only when the stored element is close behind lo; across a long
    // gap the block search is cheaper than decoding every position.
    if (cur->valid && cur->p <= lo && lo - cur->p <= kResumeSpan) {
      i = cur->i;
      e = cur->e;
      p = cur->p;
    } else {
      size_t b = static_cast<size_t>(
          std::upper_bound(block_pos_.begin(), block_pos_.end(), lo) -
          block_pos_.begin());
      b = b == 0 ? 0 : b - 1;
      i = b * kBlock;
      e = block_escape_[b];
      p = block_pos_[b];
      cur->valid = false;
    }
    for (;;) {
      if (p < hi) {
        cur->valid = true;
        cur->i = i;
        cur->e = e;
        cur->p = p;
      }
      if (p > lo) {
        if (p >= hi) return;
        fn(p);
      }
      if (++i >= gap_.size()) return;
      if (i % kBlock == 0) {
        p = block_pos_[i / kBlock];
        e = block_escape_[i / kBlock];
      } else if (gap_[i] != 0) {
        p += gap_[i];
      } else {
        p += escapes_[e++];
      }
    }
  }

  std::vector<int32_t> ToVector() const {
    std::vector<int32_t> v;
    v.reserve(gap_.size());
    size_t e = 0;
    int32_t p = 0;
    for (size_t i = 0; i < gap_.size(); ++i) {
      if (i % kBlock == 0) {
        p = block_pos_[i / kBlock];
        e = block_escape_[i / kBlock];
      } else if (gap_[i] != 0) {
        p += gap_[i];
      } else {
        p += escapes_[e++];
      }
      v.push_back(p);
    }
    return v;
  }

  void AssignFrom(const std::vector<int32_t>& v) {
    clear();
    reserve(v.size());
    for (int32_t p : v) push_back(p);
  }

 private:
  static const size_t kBlock = 64;
  static const int32_t kResumeSpan = 1024;
  std::vector<uint8_t> gap_;
  std::vector<int32_t> escapes_;
  std::vector<int32_t> block_pos_;
  std::vector<size_t> block_escape_;
  int32_t last_ = 0;
};

}  // namespace peaks
}  // namespace chromap

#endif  // CHROMAP_PEAK_CALLER_MACS3_PACKED_POSITIONS_H_
