#include "rapidmacs/fragments.h"

#include "fragment_line_parser.h"
#include "fragments_internal.h"

#include <htslib/bgzf.h>
#include <zlib.h>

#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <unordered_map>
#include <utility>

namespace macs3 {
namespace {

class FileFragmentIterator final : public FragmentIterator {
 public:
  FileFragmentIterator(const std::string& path, const BarcodeSet* barcodes)
      : path_(path), barcodes_(barcodes) {
    // BGZF files are read through htslib, whose inflate (libdeflate where it
    // is built in) is about twice as fast as zlib's; the bytes are the same.
    if (internal::IsBgzfFile(path)) {
      bgzf_ = bgzf_open(path.c_str(), "r");
    }
    if (bgzf_ == nullptr) {
      fp_ = gzopen(path.c_str(), "rb");
    }
    if (fp_ == nullptr && bgzf_ == nullptr) {
      error_ = "failed to open fragments file: " + path;
    }
  }

  ~FileFragmentIterator() override {
    if (fp_ != nullptr) gzclose(fp_);
    if (bgzf_ != nullptr) bgzf_close(bgzf_);
  }

  std::string InputPath() const override { return path_; }

  bool RowTotals(FragmentRowTotals* totals) const override {
    if (barcodes_ == nullptr) return false;
    *totals = totals_;
    return true;
  }

  bool Next(FragmentRecord* out) override {
    if (fp_ == nullptr && bgzf_ == nullptr) return false;
    while (true) {
      char* line = nullptr;
      size_t len = 0;
      if (!ReadLine(&line, &len)) return false;
      ++line_no_;
      internal::ParsedFragmentLine parsed;
      const char* reason = nullptr;
      const internal::LineStatus status = internal::ParseFragmentLine(
          line, len, &parsed, &reason, barcodes_ != nullptr);
      if (status == internal::LineStatus::kSkip) continue;
      if (status == internal::LineStatus::kError) {
        error_ = ErrPrefix() + reason;
        return false;
      }
      if (barcodes_ != nullptr) {
        ++totals_.rows;
        totals_.row_bp += static_cast<int64_t>(parsed.end) - parsed.start;
        if (!barcodes_->Contains(parsed.barcode, parsed.barcode_len)) continue;
      }
      out->chrom_id = InternChrom(parsed.chrom);
      out->start = parsed.start;
      out->end = parsed.end;
      out->count = parsed.count;
      return true;
    }
  }

  const std::vector<std::string>& ChromNames() const override { return chrom_names_; }
  const std::string& Error() const override { return error_; }

 private:
  static constexpr size_t kReadBufLen = 1U << 20;
  static constexpr size_t kMaxLineLen = internal::kMaxFragmentLineLen;

  bool ReadLine(char** line, size_t* len) {
    size_t carried = 0;
    for (;;) {
      if (read_pos_ == read_end_) {
        int got;
        if (bgzf_ != nullptr) {
          got = static_cast<int>(bgzf_read(bgzf_, read_buf_, kReadBufLen));
          if (got < 0 || bgzf_->errcode != 0) {
            error_ = "bgzf read error (corrupt or truncated file)";
            return false;
          }
        } else {
          got = gzread(fp_, read_buf_, static_cast<unsigned int>(kReadBufLen));
          if (got < 0) {
            int errnum = 0;
            const char* msg = gzerror(fp_, &errnum);
            error_ = std::string("gz read error: ") +
                     (msg == nullptr ? "unknown error" : msg);
            return false;
          }
        }
        if (got == 0) {
          if (carried == 0) return false;
          line_buf_[carried] = '\0';
          *line = line_buf_;
          *len = carried;
          return true;
        }
        read_pos_ = 0;
        read_end_ = static_cast<size_t>(got);
      }

      char* begin = read_buf_ + read_pos_;
      const size_t available = read_end_ - read_pos_;
      char* newline = static_cast<char*>(std::memchr(begin, '\n', available));
      const size_t piece = newline == nullptr
                               ? available
                               : static_cast<size_t>(newline - begin);
      if (carried + piece > kMaxLineLen) {
        error_ = path_ + ":" + std::to_string(line_no_ + 1) +
                 ": line exceeds buffer (65536 bytes)";
        return false;
      }
      if (newline != nullptr && carried == 0) {
        *newline = '\0';
        *line = begin;
        *len = piece;
        read_pos_ += piece + 1;
        return true;
      }
      if (piece > 0) {
        std::memcpy(line_buf_ + carried, begin, piece);
        carried += piece;
      }
      read_pos_ += piece;
      if (newline != nullptr) {
        ++read_pos_;
        line_buf_[carried] = '\0';
        *line = line_buf_;
        *len = carried;
        return true;
      }
    }
  }

  std::string ErrPrefix() const {
    return path_ + ":" + std::to_string(line_no_) + ": ";
  }

  int32_t InternChrom(const char* name) {
    if (last_chrom_id_ >= 0 && last_chrom_name_ == name) {
      return last_chrom_id_;
    }
    auto it = chrom_index_.find(name);
    if (it == chrom_index_.end()) {
      const int32_t id = static_cast<int32_t>(chrom_names_.size());
      chrom_names_.emplace_back(name);
      it = chrom_index_.emplace(chrom_names_.back(), id).first;
    }
    last_chrom_name_ = name;
    last_chrom_id_ = it->second;
    return last_chrom_id_;
  }

  std::string path_;
  const BarcodeSet* barcodes_ = nullptr;
  FragmentRowTotals totals_;
  gzFile fp_ = nullptr;
  BGZF* bgzf_ = nullptr;
  char read_buf_[kReadBufLen];
  char line_buf_[kMaxLineLen + 1];
  size_t read_pos_ = 0;
  size_t read_end_ = 0;
  int64_t line_no_ = 0;
  std::vector<std::string> chrom_names_;
  std::unordered_map<std::string, int32_t> chrom_index_;
  std::string last_chrom_name_;
  int32_t last_chrom_id_ = -1;
  std::string error_;
};

}  // namespace

std::unique_ptr<FragmentIterator> OpenFileFragmentIterator(
    const std::string& path) {
  return std::unique_ptr<FragmentIterator>(new FileFragmentIterator(path, nullptr));
}

std::unique_ptr<FragmentIterator> OpenFileFragmentIterator(
    const std::string& path, int threads) {
  return OpenFileFragmentIterator(path, threads, nullptr);
}

std::unique_ptr<FragmentIterator> OpenFileFragmentIterator(
    const std::string& path, int threads, const BarcodeSet* barcodes) {
  if (threads > 1 && internal::IsBgzfFile(path)) {
    std::unique_ptr<FragmentIterator> it =
        internal::OpenBgzfParallelFragmentIterator(path, threads, barcodes);
    if (it) return it;
  }
  return std::unique_ptr<FragmentIterator>(new FileFragmentIterator(path, barcodes));
}

bool FragmentIterator::NextBatch(const FragmentRecord** records,
                                 size_t* count) {
  const size_t kBatch = 4096;
  default_batch_.clear();
  // Next() does not latch an error; a batch that ended at one must not resume.
  if (!Error().empty()) return false;
  FragmentRecord rec;
  while (default_batch_.size() < kBatch && Next(&rec)) {
    default_batch_.push_back(rec);
  }
  if (default_batch_.empty()) return false;
  *records = default_batch_.data();
  *count = default_batch_.size();
  return true;
}

namespace {

class VectorFragmentIterator final : public FragmentIterator {
 public:
  VectorFragmentIterator(std::vector<FragmentRecord> fragments,
                         std::vector<std::string> chrom_names)
      : fragments_(std::move(fragments)),
        chrom_names_(std::move(chrom_names)),
        cursor_(0) {}

  bool Next(FragmentRecord* out) override {
    if (cursor_ >= fragments_.size()) return false;
    *out = fragments_[cursor_++];
    return true;
  }

  const std::vector<std::string>& ChromNames() const override {
    return chrom_names_;
  }

  const std::string& Error() const override { return error_; }

 private:
  std::vector<FragmentRecord> fragments_;
  std::vector<std::string> chrom_names_;
  size_t cursor_;
  std::string error_;
};

}  // namespace

std::unique_ptr<FragmentIterator> WrapVectorFragmentIterator(
    std::vector<FragmentRecord> fragments,
    std::vector<std::string> chrom_names) {
  return std::unique_ptr<FragmentIterator>(new VectorFragmentIterator(
      std::move(fragments), std::move(chrom_names)));
}

}  // namespace macs3
