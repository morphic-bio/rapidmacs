#include "rapidmacs/barcode_set.h"

#include <zlib.h>

#include <algorithm>
#include <cerrno>
#include <cstring>

namespace macs3 {
namespace {

constexpr size_t kMaxBarcodeLen = 4096;

bool IsTrailingSpace(char c) {
  return c == ' ' || c == '\t' || c == '\n' || c == '\r' || c == '\v' || c == '\f';
}

}  // namespace

void BarcodeSet::Grow() {
  const size_t capacity = slots_.empty() ? 1024 : slots_.size() * 2;
  std::vector<Slot> bigger(capacity);
  const size_t mask = capacity - 1;
  for (const Slot& s : slots_) {
    if (s.len == 0) continue;
    size_t i = static_cast<size_t>(s.hash) & mask;
    while (bigger[i].len != 0) i = (i + 1) & mask;
    bigger[i] = s;
  }
  slots_.swap(bigger);
  mask_ = mask;
}

void BarcodeSet::Insert(const char* s, size_t n) {
  // At most half full, so a probe ends quickly and always at an empty slot.
  if (slots_.empty() || (count_ + 1) * 2 > slots_.size()) Grow();
  const uint64_t h = Hash(s, n);
  size_t i = static_cast<size_t>(h) & mask_;
  for (;;) {
    Slot& slot = slots_[i];
    if (slot.len == 0) break;
    if (slot.hash == h && slot.len == n &&
        std::memcmp(arena_.data() + slot.off, s, n) == 0) {
      return;  // already listed
    }
    i = (i + 1) & mask_;
  }
  Slot& slot = slots_[i];
  slot.hash = h;
  slot.off = static_cast<uint32_t>(arena_.size());
  slot.len = static_cast<uint32_t>(n);
  arena_.insert(arena_.end(), s, s + n);
  ++count_;
  if (n < min_len_) min_len_ = n;
  if (n > max_len_) max_len_ = n;
}

std::unique_ptr<const BarcodeSet> BarcodeSet::FromList(
    const std::vector<std::string>& barcodes) {
  std::unique_ptr<BarcodeSet> set(new BarcodeSet());
  for (const std::string& b : barcodes) {
    if (b.empty() || b.size() > kMaxBarcodeLen) continue;
    ++set->lines_;
    set->Insert(b.data(), b.size());
  }
  if (set->count_ == 0) return nullptr;
  return std::unique_ptr<const BarcodeSet>(set.release());
}

std::unique_ptr<const BarcodeSet> BarcodeSet::Load(const std::string& path,
                                                   std::string* error,
                                                   std::string* warning) {
  if (warning) warning->clear();
  gzFile gz = gzopen(path.c_str(), "rb");  // reads a plain file as it is
  if (gz == nullptr) {
    *error = "cannot open the barcode list " + path +
             (errno != 0 ? std::string(": ") + std::strerror(errno) : std::string());
    return nullptr;
  }
  std::unique_ptr<BarcodeSet> set(new BarcodeSet());
  set->path_ = path;
  std::string line;
  std::vector<char> buf(1 << 16);
  size_t line_no = 0, inner_space = 0;
  std::string first_inner;
  bool failed = false;
  auto finish_line = [&]() -> bool {
    ++line_no;
    size_t n = line.size();
    while (n > 0 && IsTrailingSpace(line[n - 1])) --n;
    if (n == 0) {
      line.clear();
      return true;
    }
    if (n > kMaxBarcodeLen) {
      *error = path + ":" + std::to_string(line_no) + ": a barcode longer than " +
               std::to_string(kMaxBarcodeLen) + " bytes; is this a barcode list?";
      return false;
    }
    if (std::memchr(line.data(), '\0', n) != nullptr) {
      *error = path + ":" + std::to_string(line_no) + ": a NUL byte; is this a barcode list?";
      return false;
    }
    for (size_t i = 0; i < n; ++i) {
      if (line[i] == ' ' || line[i] == '\t') {
        if (inner_space++ == 0) first_inner = line.substr(0, std::min<size_t>(n, 60));
        break;
      }
    }
    ++set->lines_;
    set->Insert(line.data(), n);
    line.clear();
    return true;
  };
  for (;;) {
    const int got = gzread(gz, buf.data(), static_cast<unsigned>(buf.size()));
    if (got < 0) {
      int errnum = 0;
      const char* msg = gzerror(gz, &errnum);
      *error = "cannot read the barcode list " + path + ": " + (msg ? msg : "read error");
      failed = true;
      break;
    }
    if (got == 0) break;
    const char* p = buf.data();
    const char* end = p + got;
    while (p < end) {
      const char* nl = static_cast<const char*>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
      if (nl == nullptr) {
        line.append(p, static_cast<size_t>(end - p));
        if (line.size() > 4 * kMaxBarcodeLen) {
          *error = path + ":" + std::to_string(line_no + 1) +
                   ": a line longer than " + std::to_string(4 * kMaxBarcodeLen) +
                   " bytes; is this a barcode list?";
          failed = true;
        }
        break;
      }
      line.append(p, static_cast<size_t>(nl - p));
      p = nl + 1;
      if (!finish_line()) {
        failed = true;
        break;
      }
    }
    if (failed) break;
  }
  gzclose(gz);
  if (failed) return nullptr;
  if (!line.empty() && !finish_line()) return nullptr;
  if (set->count_ == 0) {
    *error = "the barcode list " + path + " names no barcode";
    return nullptr;
  }
  if (warning && inner_space > 0) {
    *warning = std::to_string(inner_space) + " line" + (inner_space == 1 ? "" : "s") +
               " of " + path + " contain a space or tab inside the line (the first: \"" +
               first_inner + "\"). Each line is taken whole as one barcode, so a table with "
               "several columns matches no fragment; give one barcode per line";
  }
  return std::unique_ptr<const BarcodeSet>(set.release());
}

}  // namespace macs3
