#pragma once
#include <htslib/bgzf.h>
#include <unistd.h>

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

// Line readers shared by the single-end and BEDPE/FRAG streams: a file read by
// pread in byte ranges, so several readers can share one descriptor, and any
// input htslib opens as a byte stream (plain, gzip, BGZF, standard input).
namespace chromap {
namespace peaks {
namespace textio {

class LineSource {
 public:
  virtual ~LineSource() {}
  // The next line without its newline; false at the end of the input.
  bool Next(const char** line, size_t* n) {
    for (;;) {
      if (pos_ < len_) {
        const char* b = buf_.data() + pos_;
        const char* nl = static_cast<const char*>(std::memchr(b, '\n', len_ - pos_));
        if (nl) {
          *line = b;
          *n = size_t(nl - b);
          pos_ += *n + 1;
          return true;
        }
      }
      if (eof_) {
        if (pos_ >= len_) return false;
        *line = buf_.data() + pos_;
        *n = len_ - pos_;
        pos_ = len_;
        return true;
      }
      // Keep the partial line, then refill behind it.
      std::memmove(buf_.data(), buf_.data() + pos_, len_ - pos_);
      len_ -= pos_;
      pos_ = 0;
      if (len_ == buf_.size()) buf_.resize(buf_.size() * 2);
      const int64_t got = Fill(buf_.data() + len_, buf_.size() - len_);
      if (got < 0) throw std::runtime_error("read error");
      if (!got) eof_ = true;
      len_ += size_t(got);
    }
  }

 protected:
  LineSource() : buf_(size_t(4) << 20) {}
  virtual int64_t Fill(char* dst, size_t room) = 0;

 private:
  std::vector<char> buf_;
  size_t pos_ = 0, len_ = 0;
  bool eof_ = false;
};

// Bytes [begin, end) of a regular file, read with pread so that several
// readers can share one descriptor.
class RangeSource : public LineSource {
 public:
  RangeSource(int fd, int64_t begin, int64_t end) : fd_(fd), at_(begin), end_(end) {}

 protected:
  int64_t Fill(char* dst, size_t room) override {
    const size_t want = size_t(std::min<int64_t>(int64_t(room), end_ - at_));
    if (!want) return 0;
    ssize_t got;
    do got = pread(fd_, dst, want, at_);
    while (got < 0 && errno == EINTR);
    if (got < 0) return -1;
    at_ += got;
    return got;
  }

 private:
  int fd_;
  int64_t at_, end_;
};

// Any input htslib can open as a byte stream: plain, gzip, BGZF or stdin.
class BgzfSource : public LineSource {
 public:
  BgzfSource(const std::string& path, int threads) : fp_(bgzf_open(path.c_str(), "r")) {
    if (!fp_) throw std::runtime_error("failed to open BED input: " + path);
    if (threads > 1 && bgzf_compression(fp_) == 2) bgzf_mt(fp_, threads, 256);
  }
  ~BgzfSource() override {
    if (fp_) bgzf_close(fp_);
  }

 protected:
  int64_t Fill(char* dst, size_t room) override { return bgzf_read(fp_, dst, room); }

 private:
  BGZF* fp_;
};

}  // namespace textio
}  // namespace peaks
}  // namespace chromap
