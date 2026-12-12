#ifndef RAPIDMACS_BARCODE_SET_H_
#define RAPIDMACS_BARCODE_SET_H_

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

namespace macs3 {

// An allow-list of cell barcodes: one barcode per line of a text file (plain
// or gzip), as MACS3's --barcodes reads it. Trailing white space (including
// a carriage return) is removed from each line, blank lines are skipped, and
// a barcode listed twice is stored once. Nothing else is trimmed or
// interpreted: a line is the whole barcode, so a two-column table matches no
// fragment (Load() reports how many lines contain white space).
//
// The set is immutable after Load(): Contains() only reads, so one set can be
// shared by any number of reader threads without locking. It is an
// open-addressing hash table over a single byte arena (about 16 bytes of slot
// and the barcode itself per entry), and Contains() compares against the
// bytes of the caller's input buffer: no string is built for a lookup.
class BarcodeSet {
 public:
  // Reads `path`. Returns null and sets *error when the file cannot be read or
  // names no barcode. *warning, if given, is set to a note about lines that
  // contain white space inside them (empty when there is none).
  static std::unique_ptr<const BarcodeSet> Load(const std::string& path,
                                                std::string* error,
                                                std::string* warning = nullptr);
  // Builds a set from barcodes in memory (tests, libraries). Empty strings are
  // skipped. Returns null when nothing is left.
  static std::unique_ptr<const BarcodeSet> FromList(
      const std::vector<std::string>& barcodes);

  bool Contains(const char* s, size_t n) const {
    if (n == 0 || n > max_len_ || n < min_len_) return false;
    const uint64_t h = Hash(s, n);
    size_t i = static_cast<size_t>(h) & mask_;
    for (;;) {
      const Slot& slot = slots_[i];
      if (slot.len == 0) return false;
      if (slot.hash == h && slot.len == n &&
          std::memcmp(arena_.data() + slot.off, s, n) == 0) {
        return true;
      }
      i = (i + 1) & mask_;
    }
  }

  // Distinct barcodes, and the lines read (blank lines excluded).
  size_t size() const { return count_; }
  size_t lines() const { return lines_; }
  const std::string& path() const { return path_; }

 private:
  struct Slot {
    uint64_t hash = 0;
    uint32_t off = 0;
    uint32_t len = 0;  // 0: empty slot
  };
  BarcodeSet() = default;
  // Eight bytes at a time, multiplied and folded; the tail is zero-padded. The
  // length is mixed in, so a barcode and the same barcode with trailing NULs
  // hash apart.
  static uint64_t Hash(const char* s, size_t n) {
    uint64_t h = 0x9E3779B97F4A7C15ULL ^ (static_cast<uint64_t>(n) * 0xC2B2AE3D27D4EB4FULL);
    while (n >= 8) {
      uint64_t w;
      std::memcpy(&w, s, 8);
      h = (h ^ w) * 0xFF51AFD7ED558CCDULL;
      h ^= h >> 32;
      s += 8;
      n -= 8;
    }
    if (n > 0) {
      uint64_t w = 0;
      std::memcpy(&w, s, n);
      h = (h ^ w) * 0xFF51AFD7ED558CCDULL;
      h ^= h >> 32;
    }
    h *= 0xC4CEB9FE1A85EC53ULL;
    h ^= h >> 29;
    return h;
  }
  void Insert(const char* s, size_t n);
  void Grow();

  std::vector<Slot> slots_;
  std::vector<char> arena_;
  size_t mask_ = 0;
  size_t count_ = 0;
  size_t lines_ = 0;
  size_t min_len_ = SIZE_MAX;
  size_t max_len_ = 0;
  std::string path_;
};

}  // namespace macs3

#endif  // RAPIDMACS_BARCODE_SET_H_
