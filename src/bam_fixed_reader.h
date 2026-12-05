#pragma once
#include <array>
#include <cstring>
#include <htslib/bgzf.h>
#include <htslib/hts_endian.h>
#include "bampe_fields.h"

namespace chromap {
namespace peaks {
// A record can span any number of BGZF blocks or buffered refills. Only
// the 36-byte fixed prefix needs to be contiguous.
class BamFixedReader {
 public:
  explicit BamFixedReader(BGZF* file, int64_t limit = -1, bool borrow_blocks = false)
      : file_(file), limit_(limit),
        borrow_(borrow_blocks && limit < 0 && bgzf_compression(file) == 2) {}
  int Next(const bam_hdr_t* header, int32_t* tid, int32_t* pos, Fragment* f) {
    uint8_t prefix[36];
    const uint8_t* p;
    if (available_ >= sizeof(prefix)) {
      p = cursor_;
      Consume(sizeof(prefix));
    } else {
      size_t copied = 0;
      while (copied < sizeof(prefix)) {
        if (!available_ && !Refill()) return copied || failed_ ? -2 : -1;
        const size_t n = std::min(available_, sizeof(prefix) - copied);
        memcpy(prefix + copied, cursor_, n);
        Consume(n);
        copied += n;
      }
      p = prefix;
    }
    const int32_t length = le_to_i32(p);
    if (length < 32) return -2;
    *tid = le_to_i32(p + 4);
    *pos = le_to_i32(p + 8);
    int64_t bp;
    const bool accept = BampeFragmentFromFields(
        le_to_u32(p + 16) >> 16, *tid, *pos, le_to_i32(p + 28), le_to_i32(p + 32), header, f, &bp);
    size_t remaining = length - 32;
    while (remaining > available_) {
      remaining -= available_;
      if (!Refill()) return -2;
    }
    Consume(remaining);
    return accept;
  }

 private:
  bool Refill() {
    if (borrow_) return BorrowBlock();
    size_t wanted = bytes_.size();
    if (limit_ >= 0) {
      if (bgzf_tell(file_) == limit_) return false;
      int peek = bgzf_peek(file_);
      if (peek < 0) {
        failed_ = true;
        return false;
      }
      const int64_t current = bgzf_tell(file_);
      if (current >= limit_) {
        failed_ = current > limit_;
        return false;
      }
      wanted = file_->block_length - file_->block_offset;
      if ((current >> 16) == (limit_ >> 16)) wanted = std::min(wanted, size_t(limit_ - current));
    }
    const ssize_t n = bgzf_read(file_, bytes_.data(), wanted);
    // With inflate workers, htslib 1.13 ends a truncated stream as an ordinary
    // end of file and records the failure only in errcode.
    failed_ = n < 0 || (n == 0 && file_->errcode != 0);
    available_ = n > 0 ? n : 0;
    cursor_ = bytes_.data();
    return n > 0;
  }
  // Keep the HTS-owned block alive until Next consumes its final byte.
  // Let htslib advance its virtual offset at the block boundary.
  bool BorrowBlock() {
    if (cursor_) {
      const int skip = file_->block_length - file_->block_offset - 1;
      file_->block_offset += skip;
      file_->uncompressed_address += skip;
      if (bgzf_getc(file_) < 0) {
        failed_ = true;
        return false;
      }
    }
    const int first = bgzf_peek(file_);
    if (first < 0) {
      failed_ = first < -1 || file_->errcode != 0;
      cursor_ = nullptr;
      return false;
    }
    cursor_ = static_cast<const uint8_t*>(file_->uncompressed_block) + file_->block_offset;
    available_ = file_->block_length - file_->block_offset;
    return true;
  }
  void Consume(size_t n) {
    cursor_ += n;
    available_ -= n;
  }
  BGZF* file_;
  int64_t limit_;
  bool borrow_;
  std::array<uint8_t, 65536> bytes_;
  const uint8_t* cursor_ = nullptr;
  size_t available_ = 0;
  bool failed_ = false;
};

}  // namespace peaks
}  // namespace chromap
