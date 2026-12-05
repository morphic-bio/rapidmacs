#pragma once
#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <deque>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <unistd.h>

namespace chromap {
namespace peaks {

// Only encoded runs can enter this store. Sealed pages share a process-wide
// RAM allowance. Each overflow page is written once, then read sequentially.
class BamRunBytes {
  static constexpr size_t kPage = 256 * 1024;
  struct Pool {
    std::atomic<size_t> resident{0}, spill{0};
    size_t limit = 0;
    Pool() {
      std::ifstream mem("/proc/meminfo");
      std::string line;
      while (std::getline(mem, line))
        if (line.find("MemAvailable:") == 0) limit = std::stoull(line.substr(13)) * 1024 / 2;
      if (!limit) limit = size_t(256) << 20;
      std::ifstream cg("/proc/self/cgroup");
      while (std::getline(cg, line)) {
        if (line.compare(0, 3, "0::")) continue;
        std::string dir = "/sys/fs/cgroup" + line.substr(3);
        for (;;) {
          std::string max;
          std::ifstream cap(dir + "/memory.max");
          if (cap >> max && max != "max") limit = std::min(limit, size_t(std::stoull(max) / 4));
          if (dir.size() <= 14) break;
          dir.resize(dir.find_last_of('/'));
        }
      }
    }
  };
  static Pool& Budget() {
    static Pool p;
    return p;
  }
  struct Page {
    std::vector<uint8_t> bytes;
    off_t offset = -1;
    ~Page() {
      if (offset == -1) Budget().resident.fetch_sub(bytes.size());
    }
  };

 public:
  BamRunBytes() = default;
  BamRunBytes(const BamRunBytes&) = delete;
  BamRunBytes& operator=(const BamRunBytes&) = delete;
  BamRunBytes(BamRunBytes&&) = default;
  BamRunBytes& operator=(BamRunBytes&&) = default;
  size_t size() const { return pages_.size() * kPage + tail_.size(); }
  static size_t SpillTotal() { return Budget().spill.load(); }
  void Put(uint8_t b) {
    if (tail_.size() == kPage) Seal();
    tail_.push_back(b);
  }
  void AppendRange(const uint8_t* data, size_t size) {
    while (size) {
      if (tail_.size() == kPage) Seal();
      const size_t n = std::min(size, kPage - tail_.size());
      tail_.insert(tail_.end(), data, data + n);
      data += n;
      size -= n;
    }
  }
  void Put32(uint32_t v) {
    for (int shift = 0; shift < 32; shift += 8) Put(uint8_t(v >> shift));
  }
  void Varint(uint64_t v) {
    while (v >= 128) {
      Put(uint8_t(v) | 128);
      v >>= 7;
    }
    Put(uint8_t(v));
  }
  class Reader {
   public:
    explicit Reader(const BamRunBytes& s, size_t start = 0, size_t end = SIZE_MAX)
        : store_(s), next_(start), limit_(std::min(end, s.size())) {}
    uint8_t Get() {
      if (left_ == 0) Refill();
      --left_;
      return *p_++;
    }
    uint32_t Get32() {
      uint32_t v = 0;
      for (int shift = 0; shift < 32; shift += 8) v |= uint32_t(Get()) << shift;
      return v;
    }
    uint64_t Varint() {
      uint64_t v = Get();
      if (v < 128) return v;
      v &= 127;
      for (unsigned shift = 7;; shift += 7) {
        const uint8_t b = Get();
        v |= uint64_t(b & 127) << shift;
        if (b < 128) return v;
      }
    }

   private:
    void Refill() {
      if (next_ >= limit_) throw std::runtime_error("invalid compact BAM run length");
      const size_t page_id = next_ / kPage, skip = next_ % kPage;
      left_ = std::min(limit_ - next_, kPage - skip);
      next_ += left_;
      if (page_id == store_.pages_.size()) {
        p_ = store_.tail_.data() + skip;
        return;
      }
      const auto& page = store_.pages_[page_id];
      if (page.offset < 0) {
        p_ = page.bytes.data() + skip;
        return;
      }
      scratch_.resize(left_);
      size_t n = 0;
      while (n < left_) {
        const auto got = pread(fileno(store_.file_.get()), scratch_.data() + n, left_ - n,
                               page.offset + skip + n);
        if (got < 0 && errno == EINTR) continue;
        if (got <= 0) throw std::runtime_error("failed to read spilled BAM runs");
        n += got;
      }
      p_ = scratch_.data();
    }
    const BamRunBytes& store_;
    size_t next_, limit_, left_ = 0;
    const uint8_t* p_ = nullptr;
    std::vector<uint8_t> scratch_;
  };

 private:
  void Seal() {
    pages_.emplace_back();
    auto& page = pages_.back();
    if (Budget().resident.fetch_add(kPage) + kPage <= Budget().limit) {
      tail_.swap(page.bytes);
    } else {
      Budget().resident.fetch_sub(kPage);
      if (!file_) file_.reset(tmpfile());
      if (!file_ || (page.offset = ftello(file_.get())) < 0 ||
          fwrite(tail_.data(), 1, kPage, file_.get()) != kPage || fflush(file_.get()))
        throw std::runtime_error(std::string("failed to spill compact BAM runs: ") +
                                 strerror(errno));
      tail_.clear();
      Budget().spill.fetch_add(kPage);
    }
    tail_.reserve(kPage);
  }
  std::deque<Page> pages_;
  std::vector<uint8_t> tail_;
  std::unique_ptr<FILE, decltype(&fclose)> file_{nullptr, fclose};
};
}  // namespace peaks
}  // namespace chromap
