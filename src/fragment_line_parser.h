#ifndef RAPIDMACS_FRAGMENT_LINE_PARSER_H_
#define RAPIDMACS_FRAGMENT_LINE_PARSER_H_

// Internal header (not installed). The single implementation of the fragments
// line grammar, shared by the serial and the block-parallel iterators so that
// both accept, skip and reject exactly the same lines.

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>

#include "rapidmacs/barcode_set.h"

namespace macs3 {
namespace internal {

constexpr size_t kMaxFragmentLineLen = 65535;

inline bool ParseInt64(const char* begin, const char* end, int64_t* out) {
  if (begin == end) return false;
  bool negative = false;
  if (*begin == '-') {
    negative = true;
    if (++begin == end) return false;
  }
  uint64_t value = 0;
  const uint64_t limit = negative
                             ? static_cast<uint64_t>(
                                   std::numeric_limits<int64_t>::max()) + 1U
                             : static_cast<uint64_t>(
                                   std::numeric_limits<int64_t>::max());
  for (const char* p = begin; p != end; ++p) {
    if (*p < '0' || *p > '9') return false;
    const uint64_t digit = static_cast<uint64_t>(*p - '0');
    if (value > (limit - digit) / 10U) return false;
    value = value * 10U + digit;
  }
  if (negative) {
    if (value == limit) {
      *out = std::numeric_limits<int64_t>::min();
    } else {
      *out = -static_cast<int64_t>(value);
    }
  } else {
    *out = static_cast<int64_t>(value);
  }
  return true;
}

inline bool ParseInt32(const char* begin, const char* end, int32_t* out) {
  int64_t value = 0;
  if (!ParseInt64(begin, end, &value) ||
      value < std::numeric_limits<int32_t>::min() ||
      value > std::numeric_limits<int32_t>::max()) {
    return false;
  }
  *out = static_cast<int32_t>(value);
  return true;
}

struct ParsedFragmentLine {
  const char* chrom = nullptr;  // NUL-terminated inside the caller's buffer
  int32_t start = 0;
  int32_t end = 0;
  uint32_t count = 1;
  // Column 4 of a barcoded row, inside the caller's buffer (not terminated:
  // use barcode_len). has_barcode is false for rows without that column and
  // for the seven-column Chromap bulk schema, whose column 4 is a name.
  const char* barcode = nullptr;
  uint32_t barcode_len = 0;
  bool has_barcode = false;
};

enum class LineStatus { kSkip, kRecord, kError };

// Parses one line. `line` must be NUL-terminated at line[len] and writable
// (tabs are overwritten). Trailing '\r' is removed; empty and '#' lines are
// skipped. On kError, *error names the reason (a string literal). With
// need_barcode, a row that has no barcode column is an error (a selection by
// barcode cannot be made on it); the barcode itself is always located and
// returned, at no extra scanning.
inline LineStatus ParseFragmentLine(char* line, size_t len,
                                    ParsedFragmentLine* out,
                                    const char** error,
                                    bool need_barcode = false) {
  if (len > 0 && line[len - 1] == '\r') line[--len] = '\0';
  if (len == 0 || line[0] == '#') return LineStatus::kSkip;

  // Cell Ranger/Chromap barcoded FRAG:
  //   chrom \t start \t end [\t barcode [\t count]]
  // Chromap bulk fragment BED:
  //   chrom \t start \t end \t N \t mapq \t strand \t count
  char* tab1 = std::strchr(line, '\t');
  if (tab1 == nullptr) {
    *error = "missing chrom tab";
    return LineStatus::kError;
  }
  *tab1 = '\0';
  if (line[0] == '\0') {
    *error = "empty chrom";
    return LineStatus::kError;
  }
  const char* chrom = line;

  char* tab2 = std::strchr(tab1 + 1, '\t');
  if (tab2 == nullptr) {
    *error = "missing end";
    return LineStatus::kError;
  }
  int32_t start = 0;
  if (!ParseInt32(tab1 + 1, tab2, &start)) {
    *error = "bad start";
    return LineStatus::kError;
  }
  if (start < 0) {
    *error = "negative start";
    return LineStatus::kError;
  }

  char* tab3 = std::strchr(tab2 + 1, '\t');
  const char* end_field_end = tab3 == nullptr ? line + len : tab3;
  int32_t end = 0;
  if (!ParseInt32(tab2 + 1, end_field_end, &end)) {
    *error = "bad end";
    return LineStatus::kError;
  }
  if (end <= start) {
    *error = "end <= start";
    return LineStatus::kError;
  }

  uint32_t count = 1;
  const char* barcode = nullptr;
  uint32_t barcode_len = 0;
  bool has_barcode = false;
  if (tab3 != nullptr) {
    char* tab4 = std::strchr(tab3 + 1, '\t');
    barcode = tab3 + 1;
    barcode_len = static_cast<uint32_t>((tab4 == nullptr ? line + len : tab4) - barcode);
    has_barcode = true;
    if (tab4 != nullptr) {
      const char* count_begin = tab4 + 1;
      const char* count_end = line + len;
      char* tab5 = std::strchr(tab4 + 1, '\t');
      char* tab6 = tab5 == nullptr ? nullptr : std::strchr(tab5 + 1, '\t');
      char* tab7 = tab6 == nullptr ? nullptr : std::strchr(tab6 + 1, '\t');
      if (tab6 != nullptr && tab7 == nullptr) {
        // Exactly seven columns are the Chromap bulk schema. Validate the
        // identifying BED fields so a malformed/extended five-column
        // FRAG row cannot silently reinterpret MAPQ as duplicate count.
        if (tab4 != tab3 + 2 || tab3[1] != 'N') {
          *error = "bad Chromap bulk name (expected N)";
          return LineStatus::kError;
        }
        int64_t mapq = 0;
        if (!ParseInt64(tab4 + 1, tab5, &mapq) || mapq < 0 || mapq > 60) {
          *error = "bad Chromap bulk MAPQ";
          return LineStatus::kError;
        }
        if (tab6 != tab5 + 2 || (tab5[1] != '+' && tab5[1] != '-')) {
          *error = "bad Chromap bulk strand";
          return LineStatus::kError;
        }
        count_begin = tab6 + 1;
        has_barcode = false;  // column 4 is the name "N"
      } else {
        // Historical 5-column FRAG behavior: column 5 is count and any
        // extra non-Chromap columns are ignored.
        count_end = tab5 == nullptr ? line + len : tab5;
      }
      int64_t c = 0;
      if (!ParseInt64(count_begin, count_end, &c)) {
        *error = "bad count (trailing junk)";
        return LineStatus::kError;
      }
      if (c < 1) {
        *error = "non-positive count";
        return LineStatus::kError;
      }
      if (static_cast<uint64_t>(c) >
          static_cast<uint64_t>(std::numeric_limits<uint32_t>::max())) {
        *error = "bad count";
        return LineStatus::kError;
      }
      count = static_cast<uint32_t>(c);
    }
  }

  if (need_barcode && !has_barcode) {
    *error = "no barcode column (column 4); selecting by barcode needs a "
             "barcoded fragment file (chrom, start, end, barcode, count)";
    return LineStatus::kError;
  }
  out->chrom = chrom;
  out->start = start;
  out->end = end;
  out->count = count;
  out->barcode = barcode;
  out->barcode_len = barcode_len;
  out->has_barcode = has_barcode;
  return LineStatus::kRecord;
}

}  // namespace internal
}  // namespace macs3

#endif  // RAPIDMACS_FRAGMENT_LINE_PARSER_H_
