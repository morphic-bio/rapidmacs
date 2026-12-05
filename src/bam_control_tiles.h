#pragma once
#include "rapidmacs/bampe_stream.h"
#include <array>
#include <chrono>
#include <condition_variable>
#include <deque>
#include <exception>
#include <mutex>
#include <thread>

namespace chromap {
namespace peaks {

// Controls use a stream of endpoint centers. Each worker owns a disjoint
// interval of output coordinates and receives the centers in its two halos.
// The producer commits finished tiles in order, fixing only their first gap.
class BamControlTiles {
  using Clock = std::chrono::steady_clock;
  static constexpr int32_t kSpan = 131072;
  struct Width { int left, right; };
  struct Result {
    int32_t first = 0, last = 0, first_change = 0, encoded = 0;
    int64_t first_delta = 0;
    size_t changes = 0;
    bool touched = false;
    std::vector<uint8_t> bytes;
    void Add(int32_t pos, int64_t delta) {
      if (!touched) {
        first = pos;
        touched = true;
      }
      last = pos;
      if (!delta) return;
      if (changes) {
        BamDepthCurve::EncodeChange(int64_t(pos) - encoded, delta, [&](uint8_t b) { bytes.push_back(b); });
      } else {
        first_change = pos;
        first_delta = delta;
      }
      encoded = pos;
      ++changes;
    }
    void AppendTo(BamDepthCurve& out) const {
      if (!touched) return;
      out.Append(first, 0);
      if (changes) {
        out.Append(first_change, first_delta);
        out.bytes.AppendRange(bytes.data(), bytes.size());
        out.changes += changes - 1;
        out.encoded_pos = encoded;
      }
      out.last = last;
    }
  };
  struct Tile {
    explicit Tile(int64_t core) : lo(core * kSpan) {}
    int64_t lo;
    std::vector<EndpointCounts> input;
    std::array<Result, 3> result;
    bool done = false;
  };

 public:
  // A halo shorter than half the core keeps each center in at most two tiles.
  static bool Supports(const BamWindowParams& p) {
    return p.control && p.d > 0 && p.slocal > 0 && p.llocal > p.slocal &&
           std::max(p.llocal, p.d) < kSpan / 2 &&
           p.piece_lo == INT32_MIN && p.piece_hi == INT32_MAX;
  }
  BamControlTiles(const BamWindowParams& p, BamChromRuns* chrom, unsigned workers)
      : chrom_(*chrom), high_(chrom->reference_length > 0 ? chrom->reference_length : INT32_MAX),
        halo_(std::max(p.d, p.llocal)), limit_(2 * workers) {
    unsigned i = 0;
    for (int w : {p.d, p.slocal, p.llocal})
      widths_[i++] = {w / 2, p.fragment_windows ? w - w / 2 : w / 2};
    try {
      workers_.reserve(workers);
      for (unsigned n = 0; n < workers; ++n) workers_.emplace_back([this] { Work(); });
    } catch (...) {
      Stop();
      throw;
    }
  }
  ~BamControlTiles() { Stop(); }
  void Add(const EndpointCounts* rows, size_t count) {
    if (clipped_end_) return;
    // Beyond this point every event clips to high_ and cancels. Keep one
    // zero-delta event, including when the reference header is too short.
    const int64_t end = high_ + halo_;
    if (rows[count - 1].pos < end) {
      Feed(rows, count);
    } else {
      const auto* it = std::lower_bound(rows, rows + count, end,
          [](const EndpointCounts& row, int64_t limit) { return row.pos < limit; });
      Feed(rows, size_t(it - rows));
      const EndpointCounts clipped = {int32_t(end), 0, 0};
      Feed(&clipped, 1);
      clipped_end_ = true;
    }
  }
  void Finish(BamStreamTracks* out) {
    while (!active_.empty()) Submit();
    while (!ordered_.empty()) Retire();
    out->queued_bytes += copies_ * sizeof(EndpointCounts);
    out->producer_wait_ns += blocked_;
    out->consumer_idle_ns += idle_;
  }
 private:
  int64_t Clip(int64_t pos) const { return std::min(high_, std::max<int64_t>(0, pos)); }
  void Feed(const EndpointCounts* batch, size_t count) {
    const int64_t final_tile = high_ / kSpan;
    for (size_t i = 0; i < count;) {
      const int64_t pos = batch[i].pos;
      const int64_t first = Clip(pos - halo_) / kSpan;
      const int64_t last = Clip(pos + halo_) / kSpan;
      while (!active_.empty() && active_.front()->lo < first * kSpan) Submit();
      const int64_t next = active_.empty() ? first : active_.back()->lo / kSpan + 1;
      for (int64_t id = next; id <= last; ++id) active_.emplace_back(new Tile(id));
      // Until either end of the halo crosses a boundary the same tiles
      // can accept a contiguous range of the batch in one copy.
      int64_t boundary = INT64_MAX;
      if (first < final_tile) boundary = (first + 1) * kSpan + halo_;
      if (last < final_tile) boundary = std::min(boundary, (last + 1) * kSpan - halo_);
      size_t j = i + 1;
      while (j < count && batch[j].pos < boundary) ++j;
      for (auto& tile : active_) {
        tile->input.insert(tile->input.end(), batch + i, batch + j);
        copies_ += j - i;
      }
      i = j;
    }
  }
  static int64_t Weight(const EndpointCounts& row) { return int64_t(row.starts) + row.ends; }
  template <bool boundary>
  void Sweep(Tile& tile, const Width& width, Result& result) {
    const auto& input = tile.input;
    const int64_t lo = tile.lo, hi = lo + kSpan;
    auto event = [&](size_t i, int shift) {
      if (i == input.size()) return INT64_MAX;
      const int64_t pos = int64_t(input[i].pos) + shift;
      return boundary ? Clip(pos) : pos;
    };
    size_t i = 0, j = 0;
    int64_t open = event(i, -width.left), close = event(j, width.right);
    while (open < lo) open = event(++i, -width.left);
    while (close < lo) close = event(++j, width.right);
    while (open < hi || close < hi) {
      const int64_t pos = std::min(open, close);
      int64_t delta = 0;
      if (open == pos) {
        do {
          delta += Weight(input[i]);
          open = event(++i, -width.left);
        } while (boundary && open == pos);
      }
      if (close == pos) {
        do {
          delta -= Weight(input[j]);
          close = event(++j, width.right);
        } while (boundary && close == pos);
      }
      result.Add(int32_t(pos), delta);
    }
  }
  void Submit() {
    if (ordered_.size() == limit_) Retire();
    ordered_.push_back(std::move(active_.front()));
    active_.pop_front();
    {
      std::lock_guard<std::mutex> lock(mutex_);
      if (error_) std::rethrow_exception(error_);
      ready_.push_back(ordered_.back().get());
    }
    available_.notify_one();
  }
  void Retire() {
    auto& tile = *ordered_.front();
    {
      std::unique_lock<std::mutex> lock(mutex_);
      if (!tile.done && !error_) {
        const auto start = Clock::now();
        completed_.wait(lock, [&] { return tile.done || error_; });
        blocked_ += Elapsed(start);
      }
      if (error_) std::rethrow_exception(error_);
    }
    for (size_t i = 0; i < widths_.size(); ++i) tile.result[i].AppendTo(chrom_.curves[i]);
    ordered_.pop_front();
  }
  void Work() {
    std::unique_lock<std::mutex> lock(mutex_);
    for (;;) {
      if (!stop_ && ready_.empty()) {
        const auto start = Clock::now();
        available_.wait(lock, [&] { return stop_ || !ready_.empty(); });
        idle_ += Elapsed(start);
      }
      if (stop_) return;
      Tile* tile = ready_.front();
      ready_.pop_front();
      lock.unlock();
      try {
        for (size_t i = 0; i < widths_.size(); ++i) {
          if (tile->lo == 0 || tile->lo + kSpan > high_)
            Sweep<true>(*tile, widths_[i], tile->result[i]);
          else
            Sweep<false>(*tile, widths_[i], tile->result[i]);
        }
      } catch (...) {
        lock.lock();
        error_ = std::current_exception();
        completed_.notify_one();
        return;
      }
      lock.lock();
      tile->done = true;
      completed_.notify_one();
    }
  }
  static uint64_t Elapsed(Clock::time_point start) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start).count();
  }
  void Stop() {
    {
      std::lock_guard<std::mutex> lock(mutex_);
      stop_ = true;
    }
    available_.notify_all();
    for (auto& worker : workers_) worker.join();
  }

  BamChromRuns& chrom_;
  const int64_t high_, halo_;
  const size_t limit_;
  std::array<Width, 3> widths_;
  uint64_t copies_ = 0, blocked_ = 0;
  std::atomic<uint64_t> idle_{0};
  std::deque<std::unique_ptr<Tile>> active_, ordered_;
  std::deque<Tile*> ready_;
  std::mutex mutex_;
  std::condition_variable available_, completed_;
  bool stop_ = false, clipped_end_ = false;
  std::exception_ptr error_;
  std::vector<std::thread> workers_;
};
}  // namespace peaks
}  // namespace chromap
