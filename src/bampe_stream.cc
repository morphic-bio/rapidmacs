#include "rapidmacs/bampe_stream.h"
#include "bam_control_tiles.h"
#include "bam_merge_sources.h"
#include "bam_pair_history.h"
#include "bam_chunk_readers.h"
#include "pooled_bam_input.h"
#include "text_lines.h"
#include <fcntl.h>
#include <omp.h>
#include <numeric>
#include "fragment_line_parser.h"
#include <htslib/bgzf.h>
#include <htslib/kstring.h>
#include <atomic>
#include <htslib/hts_endian.h>
#include <array>
#include <cerrno>
#include <climits>
#include <cstring>
#include <set>
#include <condition_variable>
#include <chrono>
#include <thread>
#include <sys/stat.h>
#include <sys/wait.h>
#include <mutex>
#include <deque>
#include <unordered_map>
#include <unistd.h>

namespace chromap {
namespace peaks {

void BamDepthCurve::Append(int32_t pos, int64_t change) {
  if (!touched) {
    first = encoded_pos = pos;
    touched = true;
  }
  last = pos;
  if (!change) return;
  const uint64_t gap = uint64_t(int64_t(pos) - encoded_pos);
  EncodeChange(gap, change, [&](uint8_t b) { bytes.Put(b); });
  encoded_pos = pos;
  ++changes;
}
BamDepthCurve::Cursor::Cursor(const BamDepthCurve& c)
    : reader_(c.bytes), left_(c.changes), pos_(c.first) {}
BamDepthCurve::Cursor::Cursor(const BamDepthCurve& c, const Position& at)
    : reader_(c.bytes, at.offset), left_(at.left), pos_(at.pos) {}

BamDepthCurve::Position BamDepthCurve::Skip(int64_t through) const {
  Position at = Start();
  if (!changes) return at;
  BamRunBytes::Reader reader(bytes);
  size_t used = 0;
  auto get = [&] {
    ++used;
    return reader.Get();
  };
  auto varint = [&] {
    uint64_t value = 0;
    for (unsigned shift = 0;; shift += 7) {
      const uint8_t b = get();
      value |= uint64_t(b & 127) << shift;
      if (b < 128) return value;
    }
  };
  // The decoding of Cursor::Next. Stop before the first change past `through`.
  while (at.left) {
    used = 0;
    const unsigned tag = get();
    uint64_t gap = tag >> 4;
    if (gap == 15) gap += varint();
    int64_t magnitude_minus_one = (tag >> 1) & 7;
    if (magnitude_minus_one == 7) magnitude_minus_one += int64_t(varint());
    const int64_t pos = at.pos + int64_t(gap);
    if (pos > through) break;
    at.pos = pos;
    at.sum += tag & 1 ? -1 - magnitude_minus_one : 1 + magnitude_minus_one;
    at.offset += used;
    --at.left;
  }
  return at;
}

namespace {
using Pair = std::pair<int32_t, int32_t>;
constexpr int kWait = kBamPairWait, kSlots = kBamPairSlots, kMask = kSlots - 1;
// The only pending window events are closes for opens still inside the window.
// Both ends arrive in monotone order, including when clipped at a reference end.
class LiveCurve {
 public:
  void Init(BamDepthCurve* curve, int left, int right, int32_t low, int32_t high) {
    out_ = curve;
    left_ = left;
    right_ = right;
    low_ = low;
    high_ = high;
  }
  void Limit(int32_t lo, int32_t hi) {
    piece_lo_ = lo;
    piece_hi_ = hi;
    if (bin_) {
      if (lo != INT32_MIN) piece_lo_ = (int64_t(lo) + bin_ - 1) / bin_;
      if (hi != INT32_MAX) piece_hi_ = (int64_t(hi) + bin_ - 1) / bin_;
    }
  }
  void Binned(BamDepthCurve* curve, int bin, int extension) {
    Init(curve, extension / 2, extension / 2, 0, INT32_MAX);
    bin_ = bin;
  }
  void Add(const EndpointCounts& row) {
    if (bin_) {
      // The right cut of [start,end) is end-1. Emit it first so both
      // streams of bin opens and closes stay ordered across adjacent rows.
      if (row.ends) AddWindow(int64_t(row.pos) - 1, row.ends);
      if (row.starts) AddWindow(row.pos, row.starts);
      return;
    }
    if (left_ < 0) {
      Event(row.pos, int64_t(row.starts) - row.ends);
      return;
    }
    AddWindow(row.pos, int64_t(row.starts) + row.ends);
  }
  void AddWindow(int64_t pos, int64_t weight) {
    const int32_t open =
        bin_ ? int32_t(std::max<int64_t>(0, pos - left_) / bin_) : Clip(pos - left_);
    const int32_t close =
        bin_ ? int32_t(std::min<int64_t>(INT32_MAX, (pos + right_ + bin_ - 1) / bin_))
             : Clip(pos + right_);
    CloseThrough(open);
    Event(open, weight);
    if (!closes_.empty() && closes_.back().first == close)
      closes_.back().second += weight;
    else
      closes_.emplace_back(close, weight);
  }
  void Finish() {
    CloseThrough(INT32_MAX);
    if (pending_) out_->Append(pos_, change_);
  }

 private:
  int32_t Clip(int64_t p) const { return std::min<int64_t>(high_, std::max<int64_t>(low_, p)); }
  void CloseThrough(int32_t pos) {
    while (!closes_.empty() && closes_.front().first <= pos) {
      Event(closes_.front().first, -closes_.front().second);
      closes_.pop_front();
    }
  }
  void Event(int32_t p, int64_t d) {
    p = std::max(piece_lo_, std::min(piece_hi_, p));
    if (pending_ && p != pos_) {
      out_->Append(pos_, change_);
      change_ = 0;
    }
    pending_ = true;
    pos_ = p;
    change_ += d;
  }
  BamDepthCurve* out_ = nullptr;
  int left_ = -1, right_ = 0, bin_ = 0;
  int32_t piece_lo_ = INT32_MIN, piece_hi_ = INT32_MAX;
  int32_t low_ = 0, high_ = INT32_MAX, pos_ = 0;
  bool pending_ = false;
  int64_t change_ = 0;
  std::deque<std::pair<int32_t, int64_t>> closes_;
};

class LiveConsumers {
 public:
  LiveConsumers(const BamWindowParams& pr, BamChromRuns* chrom, bool side, unsigned threads,
                bool split_control = false) {
    auto* curves = side ? chrom->corrections : chrom->curves;
    const int32_t hi = chrom->reference_length > 0 ? chrom->reference_length : INT32_MAX;
    auto window = [&](int w, int right, int32_t low, int32_t high) {
      workers_[n_].Init(&curves[n_], w / 2, right, low, high);
      ++n_;
    };
    // A fragment-file window is exactly as wide as asked (MACS3 PETrackII,
    // pileup_from_LRC_centers_as_list); a BAMPE or BEDPE window is twice half
    // the width (PETrackI.pileup_a_chromosome_c).
    const auto right = [&](int w) { return pr.fragment_windows ? w - w / 2 : w / 2; };
    if (pr.control) {
      if (pr.d) {
        window(pr.d, right(pr.d), 0, hi);
        if (pr.slocal) window(pr.slocal, right(pr.slocal), 0, hi);
        if (pr.llocal > pr.slocal) window(pr.llocal, right(pr.llocal), 0, hi);
      }
    } else {
      workers_[0].Init(&curves[0], -1, 0, 0, hi);
      ++n_;
      if (pr.treatment_local) {
        window(pr.llocal, right(pr.llocal), INT32_MIN, INT32_MAX);
      }
    }
    chrom->fields = n_;
    if (!pr.control && pr.bin_width) {
      workers_[n_++].Binned(&curves[3], pr.bin_width, pr.extension);
    }
    for (size_t i = 0; i < n_; ++i) workers_[i].Limit(pr.piece_lo, pr.piece_hi);
    if (split_control) {
      tiles_.reset(new BamControlTiles(pr, chrom, threads));
      return;
    }
    thread_count_ = std::min<size_t>(threads, n_);
    try {
      for (size_t i = 0; i < thread_count_; ++i)
        threads_[i] = std::thread([this, i] { Consume(i); });
    } catch (...) {
      Stop();
      throw;
    }
  }
  ~LiveConsumers() { Stop(); }
  void Add(EndpointCounts row) {
    if (!n_) return;
    if (thread_count_ && !used_) {
      std::unique_lock<std::mutex> lock(mutex_);
      if (published_ - consumed_ == blocks_.size()) {
        const auto start = std::chrono::steady_clock::now();
        space_.wait(lock, [&] { return failure_ || published_ - consumed_ < blocks_.size(); });
        blocked_ += Elapsed(start);
      }
      if (failure_) std::rethrow_exception(failure_);
    }
    blocks_[published_ % blocks_.size()].rows[used_++] = row;
    if (used_ == kBlock) Publish();
  }
  void Finish(BamStreamTracks* stats) {
    if (used_) Publish();
    if (tiles_) {
      stats->released_coordinates += rows_;
      tiles_->Finish(stats);
      return;
    }
    if (thread_count_) {
      std::unique_lock<std::mutex> lock(mutex_);
      space_.wait(lock, [&] { return failure_ || consumed_ == published_; });
      if (failure_) std::rethrow_exception(failure_);
    }
    for (size_t i = 0; i < n_; ++i) workers_[i].Finish();
    stats->released_coordinates += rows_;
    if (thread_count_) stats->queued_bytes += rows_ * sizeof(EndpointCounts);
    stats->producer_wait_ns += blocked_;
    stats->consumer_idle_ns += idle_;
  }

 private:
  static constexpr size_t kBlock = 1024;
  struct Block {
    EndpointCounts rows[kBlock];
    size_t n;
  };
  void Stop() {
    if (!thread_count_) return;
    {
      std::lock_guard<std::mutex> lock(mutex_);
      stop_ = true;
    }
    ready_.notify_all();
    for (auto& thread : threads_)
      if (thread.joinable()) thread.join();
  }
  void Apply(const Block& b, size_t index, size_t stride) {
    for (size_t j = index; j < n_; j += stride)
      for (size_t i = 0; i < b.n; ++i) workers_[j].Add(b.rows[i]);
  }
  void Publish() {
    auto& b = blocks_[published_ % blocks_.size()];
    b.n = used_;
    rows_ += used_;
    used_ = 0;
    if (tiles_) {
      tiles_->Add(b.rows, b.n);
      return;
    }
    if (!thread_count_) {
      Apply(b, 0, 1);
      ++published_;
      return;
    }
    {
      std::lock_guard<std::mutex> lock(mutex_);
      ++published_;
    }
    if (thread_count_ == 1) ready_.notify_one();
    else ready_.notify_all();
  }
  void Consume(size_t index) {
    size_t& next = progress_[index];
    std::unique_lock<std::mutex> lock(mutex_);
    for (;;) {
      if (next == published_ && !stop_) {
        const auto start = std::chrono::steady_clock::now();
        ready_.wait(lock, [&] { return next < published_ || stop_; });
        idle_ += Elapsed(start);
      }
      if (stop_) return;
      const auto& b = blocks_[next % blocks_.size()];
      lock.unlock();
      try {
        Apply(b, index, thread_count_);
      } catch (...) {
        lock.lock();
        failure_ = std::current_exception();
        space_.notify_one();
        return;
      }
      lock.lock();
      ++next;
      // The producer may recycle a block only when every curve has consumed it.
      const size_t complete = *std::min_element(progress_.begin(), progress_.begin() + thread_count_);
      if (complete > consumed_) {
        consumed_ = complete;
        space_.notify_one();
      }
    }
  }
  static uint64_t Elapsed(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() -
                                                                start)
        .count();
  }
  uint64_t rows_ = 0, blocked_ = 0;
  std::atomic<uint64_t> idle_{0};
  size_t thread_count_ = 0;
  std::array<size_t, 4> progress_{};
  std::unique_ptr<BamControlTiles> tiles_;
  LiveCurve workers_[4];
  size_t n_ = 0, used_ = 0, published_ = 0, consumed_ = 0;
  std::array<Block, 4> blocks_;
  bool stop_ = false;
  std::exception_ptr failure_;
  std::mutex mutex_;
  std::condition_variable ready_, space_;
  std::array<std::thread, 4> threads_;
};

class ChromosomeRing {
 public:
  ChromosomeRing(BamStreamTracks* output, BamChromRuns* chrom, int cap,
                 const BamWindowParams& params, unsigned consumer_threads, bool split_control = false)
      : output_(output),
        chrom_(chrom),
        cap_(cap),
        params_(params),
        consumers_(params, chrom, false, consumer_threads, split_control),
        history_(cap > 0) {}
  void AddEdgeCopy(const Fragment& f, int32_t weight = 1) {
    side_[f.start].first += weight;
    side_[f.end].second += weight;
  }
  bool Add(int32_t pos, const Fragment& f, std::string* error, int32_t weight = 1) {
    const bool side = AdvanceEndpoints(pos, f);
    const Decision decision = Cap(pos, f, error);
    if (decision != Decision::keep) return decision == Decision::drop;
    return Endpoints(f, side, weight, error);
  }

 private:
  friend class BamEndpointWorker;
  enum class Decision { keep, drop, invalid };
  bool AdvanceEndpoints(int32_t pos, const Fragment& f) {
    Drain(std::max(0, pos - kWait));
    const bool long_pair = f.end - f.start >= kWait;
    const bool outside = f.start < frontier_ || int64_t(f.end) - frontier_ >= kSlots;
    if (long_pair)
      ++output_->long_pairs;
    else if (outside)
      ++output_->late_pairs;
    return long_pair || outside;
  }
  Decision Cap(int32_t pos, const Fragment& f, std::string* error) {
    if (cap_ > 0) {
      int32_t* count;
      if (f.end - f.start >= kWait)
        count = &long_caps_[{f.start, f.end}];
      else {
        count = history_.Count(f.start, f.end);
        if (!count) {
          *error = "cannot apply duplicate cap " + std::to_string(cap_) + " exactly: read POS " +
                   std::to_string(int64_t(pos) + 1) + ", fragment [" + std::to_string(f.start) +
                   "," + std::to_string(f.end) + ") is behind retained pair history";
          return Decision::invalid;
        }
      }
      if (*count == cap_) return Decision::drop;
      ++*count;
    }
    return Decision::keep;
  }
  bool Endpoints(const Fragment& f, bool side, int32_t weight, std::string* error) {
    if (side) {
      side_[f.start].first += weight;
      side_[f.end].second += weight;
    } else {
      if (slots_[f.start & kMask].starts > INT32_MAX - weight ||
          slots_[f.end & kMask].ends > INT32_MAX - weight) {
        *error = "32-bit endpoint count overflow at fragment start " + std::to_string(f.start);
        return false;
      }
      slots_[f.start & kMask].starts += weight;
      slots_[f.end & kMask].ends += weight;
      Mark(f.start);
      Mark(f.end);
    }
    output_->stats.fragments_retained += weight;
    output_->retained_bp += int64_t(f.end - f.start) * weight;
    return true;
  }

 public:
  bool Finish(std::string* error) {
    Drain(int64_t(INT32_MAX) + 1);
    consumers_.Finish(output_);
    if (side_.empty()) return true;
    LiveConsumers side(params_, chrom_, true, false);
    for (const auto& entry : side_) {
      if (entry.second.first > INT32_MAX || entry.second.second > INT32_MAX) {
        *error = "32-bit side endpoint count overflow at " + std::to_string(entry.first);
        return false;
      }
      side.Add({entry.first, int32_t(entry.second.first), int32_t(entry.second.second)});
    }
    side.Finish(output_);
    return true;
  }

 private:
  struct Slot {
    int32_t starts = 0, ends = 0;
  };
  void Mark(int32_t pos) { occupied_[(pos & kMask) / 64] |= uint64_t(1) << (pos & 63); }
  void Drain(int64_t target) {
    const int64_t hi = std::min(target, frontier_ + kSlots);
    for (int64_t p = frontier_; p < hi;) {
      auto& word = occupied_[(p & kMask) / 64];
      const uint64_t bits = word >> (p & 63);
      if (!bits) {
        p += 64 - (p & 63);
        continue;
      }
      p += __builtin_ctzll(bits);
      if (p >= hi) break;
      auto& slot = slots_[p & kMask];
      consumers_.Add({int32_t(p), slot.starts, slot.ends});
      slot = Slot();
      word &= ~(uint64_t(1) << (p & 63));
      ++p;
    }
    frontier_ = target;
  }
  BamStreamTracks* output_;
  BamChromRuns* chrom_;
  int cap_;
  BamWindowParams params_;
  LiveConsumers consumers_;
  std::array<Slot, kSlots> slots_;
  BamPairHistory history_;
  std::array<uint64_t, kSlots / 64> occupied_{};
  int64_t frontier_ = 0;
  std::map<Pair, int32_t> long_caps_;
  std::map<int32_t, std::pair<int64_t, int64_t>> side_;
};
// Cap decisions belong to the merge thread. The endpoint thread sees every
// watermark in order, even when the cap rejected the associated fragment.
class BamEndpointWorker {
 public:
  BamEndpointWorker(ChromosomeRing& ring, const std::vector<std::string>& paths,
                    const std::string& chromosome)
      : ring_(ring), paths_(paths), chromosome_(chromosome), blocks_(4),
        thread_([this] { Run(); }) {}
  ~BamEndpointWorker() {
    {
      std::lock_guard<std::mutex> lock(mutex_);
      stop_ = true;
    }
    ready_.notify_one();
    thread_.join();
  }
  bool Add(int32_t pos, const Fragment& f, size_t file, std::string* error) {
    const auto decision = ring_.Cap(pos, f, error);
    if (!used_) {
      std::unique_lock<std::mutex> lock(mutex_);
      space_.wait(lock, [&] { return failure_ || published_ - consumed_ < blocks_.size(); });
      if (failure_) std::rethrow_exception(failure_);
    }
    auto& block = blocks_[published_ % blocks_.size()];
    block.rows[used_++] = {pos, f.start, f.end,
                           decision == ChromosomeRing::Decision::keep ? int32_t(file) : -1};
    if (used_ == block.rows.size()) Publish();
    return decision != ChromosomeRing::Decision::invalid;
  }
  // On an input error only preceding records must complete. At a chromosome
  // boundary the endpoint worker must also finish the curves and corrections.
  void Flush(bool finish_chromosome) {
    if (used_) Publish();
    std::unique_lock<std::mutex> lock(mutex_);
    if (finish_chromosome) {
      finish_ = true;
      ready_.notify_one();
    }
    space_.wait(lock, [&] {
      return failure_ || (consumed_ == published_ && (!finish_chromosome || done_));
    });
    if (failure_) std::rethrow_exception(failure_);
  }
 private:
  struct Row { int32_t pos, start, end, file; };
  struct Block {
    std::array<Row, 4096> rows;
    size_t size;
  };
  void Publish() {
    blocks_[published_ % blocks_.size()].size = used_;
    used_ = 0;
    {
      std::lock_guard<std::mutex> lock(mutex_);
      ++published_;
    }
    ready_.notify_one();
  }
  void Apply(const Block& block) {
    std::string error;
    for (size_t i = 0; i < block.size; ++i) {
      const auto& row = block.rows[i];
      Fragment f;
      f.start = row.start;
      f.end = row.end;
      const bool side = ring_.AdvanceEndpoints(row.pos, f);
      if (row.file >= 0 && !ring_.Endpoints(f, side, 1, &error))
        throw std::runtime_error(paths_[row.file] + " (" + chromosome_ + "): " + error);
    }
  }
  void Run() {
    try {
      std::unique_lock<std::mutex> lock(mutex_);
      for (;;) {
        ready_.wait(lock, [&] { return stop_ || consumed_ < published_ || finish_; });
        if (stop_) return;
        if (consumed_ == published_) break;
        const auto& block = blocks_[consumed_ % blocks_.size()];
        lock.unlock();
        Apply(block);
        lock.lock();
        ++consumed_;
        space_.notify_one();
      }
      lock.unlock();
      std::string error;
      if (!ring_.Finish(&error)) throw std::runtime_error(error);
      lock.lock();
      done_ = true;
      space_.notify_one();
    } catch (...) {
      std::lock_guard<std::mutex> lock(mutex_);
      failure_ = std::current_exception();
      space_.notify_one();
    }
  }
  ChromosomeRing& ring_;
  const std::vector<std::string>& paths_;
  const std::string& chromosome_;
  std::vector<Block, BamHistoryAllocator<Block>> blocks_;
  size_t published_ = 0, consumed_ = 0, used_ = 0;
  std::mutex mutex_;
  std::condition_variable ready_, space_;
  std::exception_ptr failure_;
  bool stop_ = false, finish_ = false, done_ = false;
  std::thread thread_;
};

struct Cut {
  int64_t offset = 0, after = 0;
  int32_t tid = -1, pos = -1;
  bool accepted = false;
  Fragment fragment;
};
struct Piece {
  BamStreamTracks tracks;
  std::map<int32_t, std::map<Pair, int64_t>> side_pairs;
  struct Range {
    int32_t tid, first, last;
  };
  std::vector<Range> order;
  BamStreamResult result = BamStreamResult::ok;
  std::string error;
};

using ReaderPtr = std::unique_ptr<BGZF, decltype(&bgzf_close)>;
using HeaderPtr = std::unique_ptr<bam_hdr_t, decltype(&sam_hdr_destroy)>;

// Choose disjoint physical ranges from index chunk starts. A cut need not
// coincide with the requested genomic coordinate. Read its first record
// once here and hand it to its owner along with the offset of the next one.
bool FindCuts(const std::string& path, const bam_hdr_t* hdr, int64_t start, int threads,
              std::vector<Cut>* cuts, std::string* error) {
  struct stat st;
  if (stat(path.c_str(), &st) || !S_ISREG(st.st_mode)) return false;
  std::unique_ptr<samFile, decltype(&hts_close)> sf(sam_open(path.c_str(), "rb"), hts_close);
  if (!sf) return false;
  std::unique_ptr<hts_idx_t, decltype(&hts_idx_destroy)> idx(
      sam_index_load3(sf.get(), path.c_str(), nullptr, HTS_IDX_SILENT_FAIL), hts_idx_destroy);
  if (!idx) return false;
  const int64_t chunk = std::max<int64_t>(1, st.st_size / (3 * int64_t(threads)));
  std::vector<int64_t> candidates;
  for (int tid = 0; tid < hdr->n_targets; ++tid) {
    uint64_t mapped, unmapped;
    if (hts_idx_get_stat(idx.get(), tid, &mapped, &unmapped) || !(mapped + unmapped)) continue;
    const int64_t len = hdr->target_len[tid];
    const int64_t stride =
        std::max<int64_t>(16384, std::min<int64_t>(4 << 20, len / (3 * threads)));
    for (int64_t p = 0; p < len; p += stride) {
      std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> it(
          sam_itr_queryi(idx.get(), tid, p, p + 1), hts_itr_destroy);
      if (it && it->n_off && int64_t(it->off[0].u) > start) candidates.push_back(it->off[0].u);
    }
  }
  std::sort(candidates.begin(), candidates.end());
  Cut first;
  first.offset = first.after = start;
  cuts->push_back(first);
  std::unique_ptr<bam1_t, decltype(&bam_destroy1)> b(bam_init1(), bam_destroy1);
  for (const int64_t offset : candidates) {
    if ((offset >> 16) - (cuts->back().offset >> 16) < chunk) continue;
    if (bgzf_seek(sf->fp.bgzf, offset, SEEK_SET) < 0 || bam_read1(sf->fp.bgzf, b.get()) < 0) {
      *error = path + ": cannot read indexed BAM joint at virtual offset " + std::to_string(offset);
      return false;
    }
    Cut c;
    c.offset = offset;
    c.after = bgzf_tell(sf->fp.bgzf);
    c.tid = b->core.tid;
    c.pos = b->core.pos;
    int64_t bp;
    c.accepted = BampeFragmentFromFields(b->core.flag, c.tid, c.pos, b->core.mpos, b->core.isize,
                                         hdr, &c.fragment, &bp);
    cuts->push_back(c);
  }
  return cuts->size() > 1;
}

BamStreamResult ReadIndexedPieces(const std::string& path, int threads, int cap,
                                  const BamWindowParams& params, const bam_hdr_t* hdr,
                                  const std::vector<Cut>& cuts, BamStreamTracks* out,
                                  std::string* error) {
  std::vector<std::vector<int32_t>> joints(hdr->n_targets);
  for (size_t i = 1; i < cuts.size(); ++i)
    if (cuts[i].tid >= 0 && cuts[i].tid < hdr->n_targets && cuts[i].pos >= 0)
      joints[cuts[i].tid].push_back(cuts[i].pos);
  // Invalid cross-piece ordering is handled by the same announced fallback
  // used by the sequential path.
  for (const auto& j : joints)
    if (!std::is_sorted(j.begin(), j.end())) return BamStreamResult::unsorted;
  auto piece_params = [&](size_t i, int32_t tid) {
    auto p = params;
    if (i && cuts[i].tid == tid) p.piece_lo = cuts[i].pos;
    if (i + 1 < cuts.size() && cuts[i + 1].tid == tid) p.piece_hi = cuts[i + 1].pos;
    return p;
  };
  // Include every pair which can affect the neighbouring span or window.
  // The extra wait distance protects cap history for inconsistent short mates.
  int64_t reach = (int64_t(params.llocal) + 1) / 2;
  if (params.bin_width) reach = std::max(reach, int64_t(params.extension) / 2 + params.bin_width);
  const int64_t guard = std::max(reach, int64_t(cap > 0 ? kWait : 0));
  std::vector<Piece> pieces(cuts.size());
  const int workers = std::min<size_t>(threads, cuts.size());
  auto read_piece = [&](size_t i) {
    auto& piece = pieces[i];
    auto& file = piece.tracks;
    auto& stats = file.stats;
    int32_t active = -1;
    try {
      ReaderPtr fp(bgzf_open(path.c_str(), "r"), bgzf_close);
      if (!fp || bgzf_seek(fp.get(), cuts[i].after, SEEK_SET) < 0)
        throw std::runtime_error("cannot seek to indexed BAM piece");
      BamFixedReader reader(fp.get(), i + 1 < cuts.size() ? cuts[i + 1].offset : -1);
      std::unique_ptr<ChromosomeRing> ring;
      std::set<int32_t> seen;
      bool bootstrap = i > 0;
      for (;;) {
        int32_t tid, pos;
        Fragment f;
        int status;
        if (bootstrap) {
          tid = cuts[i].tid;
          pos = cuts[i].pos;
          f = cuts[i].fragment;
          status = cuts[i].accepted;
          bootstrap = false;
        } else
          status = reader.Next(hdr, &tid, &pos, &f);
        if (status == -1) break;
        if (status == -2)
          throw std::runtime_error("truncated or invalid BAM record in indexed piece");
        ++stats.records_read;
        if (tid >= 0 && pos >= 0) {
          if (active != tid) {
            if (!seen.insert(tid).second) {
              piece.result = BamStreamResult::unsorted;
              break;
            }
            if (ring && !ring->Finish(&piece.error)) throw std::runtime_error(piece.error);
            ring.reset();
            active = tid;
            piece.order.push_back({tid, pos, pos});
          } else if (piece.order.back().last > pos) {
            piece.result = BamStreamResult::unsorted;
            break;
          }
          piece.order.back().last = pos;
        }
        if (!status) {
          ++stats.records_skipped;
          continue;
        }
        ++stats.fragments_parsed;
        stats.fragment_bp_parsed += f.end - f.start;
        if (!ring) {
          auto& chrom = file.chroms[hdr->target_name[tid]];
          chrom.reference_length = hdr->target_len[tid] <= INT32_MAX ? hdr->target_len[tid] : 0;
          ring.reset(new ChromosomeRing(&file, &chrom, cap, piece_params(i, tid), false));
        }
        const bool long_pair = f.end - f.start >= kWait;
        const auto& js = joints[tid];
        // Both orientations of a pair choose the same side table. For a
        // finite cap keep an extra wait interval at either side of a joint.
        auto bound = std::lower_bound(js.begin(), js.end(), int64_t(f.start) - guard);
        const bool edge = bound != js.end() && *bound <= int64_t(f.end) + guard;
        const bool past_joint = i && tid == cuts[i].tid && f.end < cuts[i].pos;
        if (long_pair || edge || past_joint) {
          if (long_pair) ++file.long_pairs;
          if (edge) ++file.joint_pairs;
          if (past_joint && !edge && !long_pair) {
            ++file.late_pairs;
            if (cap > 0)
              throw std::runtime_error("cannot apply duplicate cap " + std::to_string(cap) +
                                       " exactly: read POS " + std::to_string(int64_t(pos) + 1) +
                                       ", fragment [" + std::to_string(f.start) + "," +
                                       std::to_string(f.end) +
                                       ") is behind retained pair history at an indexed joint");
          }
          // A producer never waits for a neighbouring piece. Rejected
          // copies beyond the local cap cannot change the joint's result.
          auto& copies = piece.side_pairs[tid][{f.start, f.end}];
          if (cap < 0 || copies < cap) {
            ++copies;
            ring->AddEdgeCopy(f);
          }
        } else if (!ring->Add(pos, f, &piece.error))
          throw std::runtime_error(piece.error);
      }
      if (piece.result == BamStreamResult::ok && ring && !ring->Finish(&piece.error))
        throw std::runtime_error(piece.error);
    } catch (const std::exception& e) {
      piece.result = BamStreamResult::error;
      piece.error = path +
                    (active >= 0 && active < hdr->n_targets
                         ? std::string(" (") + hdr->target_name[active] + ")"
                         : "") +
                    ": " + e.what();
    }
  };
  // One job owns one physical piece. The submitting thread enters flush as
  // soon as the jobs are ready, letting the native pool schedule every worker.
  auto* pool = params.pool->Workers(workers);
  std::unique_ptr<hts_tpool_process, decltype(&hts_tpool_process_destroy)> queue(
      hts_tpool_process_init(pool, cuts.size(), 1), hts_tpool_process_destroy);
  if (!queue) {
    *error = path + ": failed to initialize indexed reader queue";
    return BamStreamResult::error;
  }
  struct PieceTask {
    decltype(read_piece)* read;
    size_t index;
    static void* Execute(void* arg) {
      auto* task = static_cast<PieceTask*>(arg);
      (*task->read)(task->index);
      return nullptr;
    }
  };
  std::vector<PieceTask> tasks(cuts.size());
  bool submitted = true;
  for (size_t i = 0; i < cuts.size(); ++i) {
    tasks[i] = {&read_piece, i};
    if (hts_tpool_dispatch(pool, queue.get(), PieceTask::Execute, &tasks[i]) < 0) {
      submitted = false;
      break;
    }
  }
  if (hts_tpool_process_flush(queue.get()) < 0 || !submitted) {
    *error = path + ": indexed reader task failed";
    return BamStreamResult::error;
  }
  std::set<int32_t> seen;
  int32_t active = -1, previous = -1;
  for (auto& piece : pieces) {
    if (piece.result != BamStreamResult::ok) {
      *error = piece.error;
      return piece.result;
    }
    for (const auto& range : piece.order) {
      if (range.tid != active) {
        if (!seen.insert(range.tid).second) return BamStreamResult::unsorted;
        active = range.tid;
        previous = -1;
      }
      if (range.first < previous) return BamStreamResult::unsorted;
      previous = range.last;
    }
  }
  for (auto& piece : pieces) {
    auto& x = piece.tracks;
    out->stats.records_read += x.stats.records_read;
    out->stats.records_skipped += x.stats.records_skipped;
    out->stats.fragments_parsed += x.stats.fragments_parsed;
    out->stats.fragment_bp_parsed += x.stats.fragment_bp_parsed;
    out->stats.fragments_retained += x.stats.fragments_retained;
    out->released_coordinates += x.released_coordinates;
    out->queued_bytes += x.queued_bytes;
    out->producer_wait_ns += x.producer_wait_ns;
    out->consumer_idle_ns += x.consumer_idle_ns;
    out->retained_bp += x.retained_bp;
    out->late_pairs += x.late_pairs;
    out->long_pairs += x.long_pairs;
    out->joint_pairs += x.joint_pairs;
    for (auto& c : x.chroms) {
      auto it = out->chroms.find(c.first);
      if (it == out->chroms.end())
        out->chroms.emplace(c.first, std::move(c.second));
      else
        it->second.pieces.emplace_back(new BamChromRuns(std::move(c.second)));
    }
  }
  std::map<int32_t, std::map<Pair, int64_t>> joint_counts;
  for (auto& piece : pieces) {
    for (const auto& ch : piece.side_pairs) {
      auto& counts = joint_counts[ch.first];
      for (const auto& pair : ch.second) {
        auto inserted = counts.emplace(pair.first, 0);
        if (!inserted.second) ++out->shared_edge_pairs;
        auto& total = inserted.first->second;
        total += pair.second;
        if (cap > 0) total = std::min<int64_t>(total, cap);
      }
    }
  }
  for (const auto& entry : joint_counts) {
    const int tid = entry.first;
    auto& chrom = out->chroms.at(hdr->target_name[tid]);
    std::vector<size_t> domains;
    for (size_t j = 1; j < cuts.size(); ++j)
      if (cuts[j].tid == tid) {
        if (domains.empty()) domains.push_back(j - 1);
        domains.push_back(j);
      }
    for (const auto& pair : entry.second) {
      out->stats.fragments_retained += pair.second;
      out->retained_bp += int64_t(pair.first.second - pair.first.first) * pair.second;
    }
    for (size_t owner : domains) {
      const auto bounds = piece_params(owner, tid);
      const auto local = pieces[owner].side_pairs.find(tid);
      std::map<int32_t, std::pair<int64_t, int64_t>> endpoints;
      for (const auto& pair : entry.second) {
        const int32_t start = pair.first.first, end = pair.first.second;
        if (int64_t(end) + reach < bounds.piece_lo || int64_t(start) - reach > bounds.piece_hi)
          continue;
        int64_t delta = pair.second;
        if (local != pieces[owner].side_pairs.end()) {
          auto it = local->second.find(pair.first);
          if (it != local->second.end()) delta -= it->second;
        }
        if (!delta) continue;
        endpoints[start].first += delta;
        endpoints[end].second += delta;
      }
      if (endpoints.empty()) continue;
      chrom.pieces.emplace_back(new BamChromRuns());
      auto& c = *chrom.pieces.back();
      c.reference_length = chrom.reference_length;
      LiveConsumers side(bounds, &c, true, false);
      for (const auto& row : endpoints) {
        if (row.second.first > INT32_MAX || row.second.second > INT32_MAX) {
          *error = path + ": indexed joint endpoint count exceeds signed 32 bits";
          return BamStreamResult::error;
        }
        side.Add({row.first, int32_t(row.second.first), int32_t(row.second.second)});
      }
      side.Finish(out);
    }
  }
  fprintf(stderr, "[RapidMACS] %s: %zu disjoint indexed pieces, %d readers\n", path.c_str(),
          cuts.size(), workers);
  return BamStreamResult::ok;
}
}  // namespace

static BamStreamResult StreamBamTracksImpl(const std::string& path, int threads, int cap,
                                           const BamWindowParams& params, BamStreamTracks* out,
                                           std::string* error) {
  if (!out || !error) return BamStreamResult::error;
  *out = BamStreamTracks();
  BamCommand command;
  ReaderPtr fp(nullptr, bgzf_close);
  const bool from_command = !params.reader_command.empty();
  if (from_command || path == "-") {
    const int fd = from_command ? command.Start(params.reader_command, path) : dup(STDIN_FILENO);
    if (fd >= 0) {
      fp.reset(bgzf_dopen(fd, "r"));
      if (!fp) close(fd);
    }
  } else
    fp.reset(bgzf_open(path.c_str(), "r"));
  const bool threaded = threads >= 3;
  const int inflate = threads - 1 - int(threaded);
  *error = "failed to open or initialize BAM reader for " + path;
  if (!fp || threads < 1 || cap == 0 || cap < -1) return BamStreamResult::error;
  std::unique_ptr<bam_hdr_t, decltype(&sam_hdr_destroy)> hdr(bam_hdr_read(fp.get()),
                                                             sam_hdr_destroy);
  if (!hdr) return BamStreamResult::error;
  std::vector<Cut> cuts;
  error->clear();
  if (threads > 1 && !from_command && path != "-" &&
      FindCuts(path, hdr.get(), bgzf_tell(fp.get()), threads, &cuts, error)) {
    auto result = ReadIndexedPieces(path, threads, cap, params, hdr.get(), cuts, out, error);
    if (result != BamStreamResult::ok) return result;
  } else {
    if (!error->empty()) return BamStreamResult::error;
    if (inflate > 0 && bgzf_compression(fp.get()) == 2 &&
        bgzf_thread_pool(fp.get(), params.pool->Workers(inflate), 2 * inflate) < 0) {
      *error = path + ": cannot start BGZF inflate workers";
      return BamStreamResult::error;
    }
    BamFixedReader reader(fp.get());
    int32_t tid, pos, active = -1, prev = -1;
    std::set<int32_t> seen;
    std::unique_ptr<ChromosomeRing> ring;
    std::string issue;
    auto fail = [&]() {
      *error = path +
               (active >= 0 && active < hdr->n_targets
                    ? std::string(" (") + hdr->target_name[active] + ")"
                    : "") +
               ": " + issue;
      return BamStreamResult::error;
    };
    for (;;) {
      Fragment f;
      int status = reader.Next(hdr.get(), &tid, &pos, &f);
      if (status == -2) {
        issue = "truncated or invalid BAM record";
        return fail();
      }
      if (status == -1) break;
      ++out->stats.records_read;
      if (tid >= 0 && pos >= 0) {
        if (tid != active) {
          if (!seen.insert(tid).second) return BamStreamResult::unsorted;
          if (ring && !ring->Finish(&issue)) return fail();
          ring.reset();
          prev = -1;
          active = tid;
        }
        if (pos < prev) return BamStreamResult::unsorted;
        prev = pos;
      }
      if (!status) {
        ++out->stats.records_skipped;
        continue;
      }
      if (!ring) {
        auto& chrom = out->chroms[hdr->target_name[tid]];
        chrom.reference_length = hdr->target_len[tid] <= INT32_MAX ? hdr->target_len[tid] : 0;
        ring.reset(new ChromosomeRing(out, &chrom, cap, params, threaded));
      }
      ++out->stats.fragments_parsed;
      out->stats.fragment_bp_parsed += f.end - f.start;
      if (!ring->Add(pos, f, &issue)) return fail();
    }
    if (ring && !ring->Finish(&issue)) return fail();
  }
  fp.reset();
  if (!command.Wait(error)) {
    *error = path + ": " + *error;
    return BamStreamResult::error;
  }
  out->stats.duplicates_removed = out->stats.fragments_parsed - out->stats.fragments_retained;
  fprintf(stderr,
          "[RapidMACS] %s: %lld parsed, %lld retained, %lld duplicate removals, %lld skipped "
          "records; long=%lld late=%lld joint=%lld shared_edge_pairs=%lld\n",
          path.c_str(), (long long)out->stats.fragments_parsed,
          (long long)out->stats.fragments_retained, (long long)out->stats.duplicates_removed,
          (long long)out->stats.records_skipped, (long long)out->long_pairs,
          (long long)out->late_pairs, (long long)out->joint_pairs,
          (long long)out->shared_edge_pairs);
  fprintf(stderr,
          "[RapidMACS] released_coordinates=%llu queued_bytes=%llu producer_wait_s=%.6f "
          "consumer_idle_s=%.6f\n",
          (unsigned long long)out->released_coordinates, (unsigned long long)out->queued_bytes,
          double(out->producer_wait_ns) * 1e-9, double(out->consumer_idle_ns) * 1e-9);
  error->clear();
  return BamStreamResult::ok;
}

BamStreamResult StreamBamTracks(const std::string& path, int threads, int cap,
                                const BamWindowParams& params, BamStreamTracks* out,
                                std::string* error) {
  const BamInputRecorder record({path}, out);
  try {
    BamWindowParams configured = params;
    std::unique_ptr<BamReaderPool> own;
    if (threads > 1 && !configured.pool) {
      own.reset(new BamReaderPool);
      configured.pool = own.get();
    }
    return StreamBamTracksImpl(path, threads, cap, configured, out, error);
  } catch (const std::exception& e) {
    if (error) *error = path + ": " + e.what();
    return BamStreamResult::error;
  }
}

namespace {
using BamIndex = std::unique_ptr<hts_idx_t, decltype(&hts_idx_destroy)>;

PooledInputs OpenPool(const std::vector<std::string>& paths, const std::string& command) {
  PooledInputs inputs;
  for (const auto& path : paths) inputs.emplace_back(new PooledBamInput(path, command));
  return inputs;
}

struct PooledWorker {
  BamStreamTracks tracks;
  std::vector<BamFragmentTotals> totals;
  std::string error;
};

template <bool parallel_endpoints = false, class Sources>
void MergeBamPiece(Sources& sources, const std::vector<std::string>& paths,
                   const PooledReferences& refs, int cap,
                   const BamWindowParams& params, unsigned consumer_threads, PooledWorker& worker,
                   bool split_control = false) {
  auto later = [&](size_t i, size_t j) {
    const auto &a = *sources[i], &b = *sources[j];
    return std::tie(a.rank, a.position, i) > std::tie(b.rank, b.position, j);
  };
  std::vector<size_t> ready;
  ready.reserve(sources.size());
  auto& out = worker.tracks;
  for (size_t i = 0; i < sources.size(); ++i) {
    if (sources[i]->Advance(out.stats)) ready.push_back(i);
  }
  std::unique_ptr<ChromosomeRing> ring;
  std::unique_ptr<BamEndpointWorker> endpoints;
  int active = -1;
  std::string error;
  BamMergeSources<decltype(later)> pending(std::move(ready), later);
  auto finish = [&] {
    if (endpoints) endpoints->Flush(true);
    else if (ring && !ring->Finish(&error)) throw std::runtime_error(error);
  };
  try {
    while (!pending.Empty()) {
      const size_t i = pending.Take();
      auto& input = *sources[i];
      if (active != input.rank) {
        finish();
        endpoints.reset();
        active = input.rank;
        auto& chrom = out.chroms[refs.names[active]];
        chrom.reference_length = refs.lengths[active];
        ring.reset(new ChromosomeRing(&out, &chrom, cap, params, consumer_threads, split_control));
        if (parallel_endpoints)
          endpoints.reset(new BamEndpointWorker(*ring, paths, refs.names[active]));
      }
      ++worker.totals[i].count;
      worker.totals[i].bases += input.fragment.end - input.fragment.start;
      const bool ok = parallel_endpoints ? endpoints->Add(input.position, input.fragment, i, &error)
                                         : ring->Add(input.position, input.fragment, &error);
      if (!ok)
        throw std::runtime_error(input.path + " (" + refs.names[active] + "): " + error);
      pending.Advanced(input.Advance(out.stats));
    }
  } catch (...) {
    // Honor an earlier endpoint failure before a later input or cap error.
    if (endpoints) endpoints->Flush(false);
    throw;
  }
  finish();
}

// Several indexed files of one role, read in pieces within chromosomes
// (SPEC_STREAMING.md, requirement 12). Every file is cut at the record its
// index gives for the same genomic position, so no record is read twice and
// each piece merges the files' streams into one ring. At a cut the files'
// first positions can differ by up to an index window: every fragment within
// the guard distance of that zone goes to the side records, which are added
// with one cap across pieces, as for the pieces of one file.
struct PooledStart {
  int64_t offset = -1, after = -1;  // offset -1: no record of the file in this piece
  int32_t pos = -1;
  int accepted = 0;
  Fragment fragment;
};
struct PooledSpan {
  int rank = -1;  // -1: the unplaced records, which are only counted
  int32_t lo = INT32_MIN, hi = INT32_MAX;  // domain of the piece's tracks
  int64_t bytes = 0;                       // compressed bytes of all files
  std::vector<int> tids;                   // per file; -1 where the reference is absent
  std::vector<PooledStart> starts;         // per file
  std::vector<int64_t> limits;             // per file: the next cut in that file, -1 = end
  int inflate = 0;                         // inflate helpers for a piece the index cannot cut
};
struct PooledZone {
  int32_t lo, hi;  // first positions of the files at one cut
};
constexpr int64_t kMaxPooledZone = 1 << 16;

int64_t CompressedBytes(uint64_t from, uint64_t to) {
  return to > from ? int64_t(to >> 16) - int64_t(from >> 16) : 0;
}

// Physical bounds of the index chunks selected by a genomic interval.
bool IndexedRange(const hts_idx_t* index, int tid, int64_t lo, int64_t hi,
                  uint64_t* begin, uint64_t* end) {
  std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> it(
      sam_itr_queryi(index, tid, lo, hi), hts_itr_destroy);
  if (!it) throw std::runtime_error("cannot query BAM index");
  if (!it->n_off) return false;
  *begin = it->off[0].u;
  *end = it->off[0].v;
  for (int i = 1; i < it->n_off; ++i) {
    *begin = std::min<uint64_t>(*begin, it->off[i].u);
    *end = std::max<uint64_t>(*end, it->off[i].v);
  }
  return true;
}

std::vector<PooledSpan> PlanPooledSpans(const std::vector<std::string>& paths,
                                        const PooledInputs& inputs, const PooledReferences& refs,
                                        const std::vector<BamIndex>& indexes, int threads,
                                        std::map<int, std::vector<PooledZone>>* zones,
                                        int64_t* not_taken) {
  const size_t nf = paths.size();
  int64_t total = 0;
  for (const auto& path : paths) {
    struct stat st;
    if (!stat(path.c_str(), &st)) total += st.st_size;
  }
  const int64_t chunk = std::max<int64_t>(1, total / (3 * int64_t(threads)));
  std::vector<ReaderPtr> readers;
  for (const auto& path : paths) {
    readers.emplace_back(bgzf_open(path.c_str(), "r"), bgzf_close);
    if (!readers.back()) throw std::runtime_error(path + ": cannot open BAM");
  }
  std::unique_ptr<bam1_t, decltype(&bam_destroy1)> b(bam_init1(), bam_destroy1);
  // Read each cut's first record once here; its piece starts with it.
  auto read_start = [&](size_t f, uint64_t offset, int tid, PooledStart* s) {
    if (bgzf_seek(readers[f].get(), offset, SEEK_SET) < 0 || bam_read1(readers[f].get(), b.get()) < 0)
      throw std::runtime_error(paths[f] + ": cannot read indexed BAM joint at virtual offset " +
                               std::to_string(offset));
    if (b->core.tid != tid)
      throw std::runtime_error(paths[f] + ": BAM index points outside its reference");
    s->offset = offset;
    s->after = bgzf_tell(readers[f].get());
    s->pos = b->core.pos;
    int64_t bp;
    s->accepted = BampeFragmentFromFields(b->core.flag, b->core.tid, b->core.pos, b->core.mpos,
                                          b->core.isize, inputs[f]->header.get(), &s->fragment, &bp);
  };
  std::vector<PooledSpan> spans;
  for (int r = 0; r < int(refs.names.size()); ++r) {
    std::vector<int> tids(nf, -1);
    std::vector<uint64_t> begin(nf), end(nf);
    bool any = false;
    int64_t span_bytes_left = 0;
    for (size_t f = 0; f < nf; ++f) {
      const int tid = sam_hdr_name2tid(inputs[f]->header.get(), refs.names[r].c_str());
      if (tid < 0) continue;
      try {
        if (!IndexedRange(indexes[f].get(), tid, 0, HTS_POS_MAX, &begin[f], &end[f])) continue;
      } catch (const std::exception& e) {
        throw std::runtime_error(paths[f] + ": " + e.what());
      }
      tids[f] = tid;
      span_bytes_left += CompressedBytes(begin[f], end[f]);
      any = true;
    }
    if (!any) continue;
    PooledSpan span;
    span.rank = r;
    span.tids = tids;
    span.starts.assign(nf, PooledStart());
    for (size_t f = 0; f < nf; ++f)
      if (tids[f] >= 0) read_start(f, begin[f], tids[f], &span.starts[f]);
    const int64_t length = refs.lengths[r];
    std::vector<uint64_t> grid = begin;  // offsets at the last grid position
    int64_t bytes = 0;                   // since the span's start
    int32_t previous_hi = INT32_MIN;
    const int64_t stride =
        std::max<int64_t>(16384, std::min<int64_t>(4 << 20, length / (3 * int64_t(threads))));
    // A cut must leave at least a quarter chunk on the right.
    std::vector<uint64_t> at(nf);
    std::vector<bool> has(nf, false);
    for (int64_t p = stride; p < length && span_bytes_left >= chunk + chunk / 4; p += stride) {
      int64_t remaining = 0;
      for (size_t f = 0; f < nf; ++f) {
        if (tids[f] < 0) continue;
        uint64_t first = 0, last = 0;
        // Any indexed record boundary is a candidate; read_start checks the
        // actual positions before accepting a joint. In a coverage gap the
        // suffix query can still locate data farther along this chromosome.
        has[f] = IndexedRange(indexes[f].get(), tids[f], p, p + 1, &first, &last) ||
                 IndexedRange(indexes[f].get(), tids[f], p, HTS_POS_MAX, &first, &last);
        at[f] = has[f] ? std::max(first, grid[f]) : end[f];
        if (at[f] >= end[f]) {  // no record of the reference from here on
          has[f] = false;
          at[f] = end[f];
        }
        bytes += CompressedBytes(grid[f], at[f]);
        remaining += CompressedBytes(at[f], end[f]);
        grid[f] = at[f];
      }
      if (remaining < chunk / 4) break;
      if (bytes < chunk) continue;
      // Every file of the chromosome must be cut at a record of its own: a
      // file left whole would hold records beyond the new piece's start.
      bool all = true;
      for (size_t f = 0; f < nf; ++f) all = all && (tids[f] < 0 || has[f]);
      if (!all) {
        ++*not_taken;
        continue;
      }
      PooledSpan next;
      next.rank = r;
      next.tids = tids;
      next.starts.assign(nf, PooledStart());
      int32_t lo = INT32_MAX, hi = INT32_MIN;
      for (size_t f = 0; f < nf; ++f) {
        if (!has[f]) continue;
        read_start(f, at[f], tids[f], &next.starts[f]);
        lo = std::min(lo, next.starts[f].pos);
        hi = std::max(hi, next.starts[f].pos);
      }
      // A cut must leave its zone narrow and after the previous one.
      if (lo > hi || int64_t(hi) - lo > kMaxPooledZone || lo <= previous_hi ||
          (span.lo != INT32_MIN && lo <= span.lo)) {
        ++*not_taken;
        continue;
      }
      for (size_t f = 0; f < nf; ++f)
        if (has[f] && span.starts[f].offset == int64_t(at[f])) span.starts[f] = PooledStart();
      span.hi = lo;
      span.bytes = bytes;
      spans.push_back(span);
      (*zones)[r].push_back({lo, hi});
      previous_hi = hi;
      span = next;
      span.lo = lo;
      span_bytes_left = remaining;
      bytes = 0;
    }
    for (size_t f = 0; f < nf; ++f)
      if (tids[f] >= 0) bytes += CompressedBytes(grid[f], end[f]);
    span.bytes = bytes;
    spans.push_back(span);
  }
  // Each file's piece ends where that file's next piece, or its unplaced records, begin.
  std::vector<std::vector<int64_t>> cuts(nf);
  int64_t unplaced = 0;
  for (size_t f = 0; f < nf; ++f) {
    for (const auto& s : spans)
      if (s.starts[f].offset >= 0) cuts[f].push_back(s.starts[f].offset);
    std::unique_ptr<hts_itr_t, decltype(&hts_itr_destroy)> it(
        sam_itr_queryi(indexes[f].get(), HTS_IDX_NOCOOR, 0, 0), hts_itr_destroy);
    // htslib starts unplaced records after the last placed one (curr_off).
    if (it && !it->finished) {
      cuts[f].push_back(int64_t(it->curr_off));
      struct stat st;
      if (!stat(paths[f].c_str(), &st))
        unplaced += std::max<int64_t>(0, st.st_size - int64_t(it->curr_off >> 16));
    }
    std::sort(cuts[f].begin(), cuts[f].end());
  }
  for (auto& s : spans) {
    s.limits.assign(nf, -1);
    for (size_t f = 0; f < nf; ++f) {
      if (s.starts[f].offset < 0) continue;
      auto next = std::upper_bound(cuts[f].begin(), cuts[f].end(), s.starts[f].offset);
      if (next != cuts[f].end()) s.limits[f] = *next;
    }
  }
  // A piece more than twice the target size could not be cut (a pile within
  // one index window, such as chrM in ATAC-seq). Its files are inflated on
  // helper threads, about one per further target size, taken from the readers;
  // at most half of the threads help.
  int helpers = 0;
  std::vector<size_t> heavy;
  for (size_t i = 0; i < spans.size(); ++i)
    if (spans[i].bytes >= 2 * chunk) heavy.push_back(i);
  std::stable_sort(heavy.begin(), heavy.end(),
                   [&](size_t a, size_t b) { return spans[a].bytes > spans[b].bytes; });
  for (size_t i : heavy) {
    const int want = int(std::min<int64_t>(threads, spans[i].bytes / chunk)) - 1;
    const int k = std::min(want, threads / 2 - helpers);
    if (k <= 0) break;
    spans[i].inflate = k;
    helpers += k;
  }
  PooledSpan rest;
  rest.bytes = unplaced;
  spans.push_back(rest);
  return spans;
}

// One piece of one chromosome: the files' records in the piece, merged by
// position into one ring; fragments near a joint or longer than the ring go to
// the side records, as ReadIndexedPieces does for one file.
void ReadPooledSpan(const std::vector<std::string>& paths, const PooledInputs& inputs,
                    const PooledReferences& refs, const PooledSpan& span,
                    const std::vector<PooledZone>* zones, int cap, const BamWindowParams& params,
                    int64_t guard, htsThreadPool* inflate, Piece* piece,
                    std::vector<BamFragmentTotals>* totals) {
  struct Source {
    size_t file;
    ReaderPtr fp{nullptr, bgzf_close};
    std::unique_ptr<BamFixedReader> reader;
    bool boot = true;
    int32_t pos = -1, last = -1;
    Fragment f;
  };
  auto& stats = piece->tracks.stats;
  std::vector<Source> sources;
  sources.reserve(paths.size());
  for (size_t f = 0; f < paths.size(); ++f) {
    if (span.starts[f].offset < 0) continue;
    sources.emplace_back();
    auto& s = sources.back();
    s.file = f;
    s.fp.reset(bgzf_open(paths[f].c_str(), "r"));
    if (s.fp && inflate && bgzf_thread_pool(s.fp.get(), inflate->pool, inflate->qsize) < 0)
      throw std::runtime_error(paths[f] + ": cannot start BGZF inflate workers");
    if (!s.fp || bgzf_seek(s.fp.get(), span.starts[f].after, SEEK_SET) < 0)
      throw std::runtime_error(paths[f] + ": cannot seek to indexed BAM piece");
    s.reader.reset(new BamFixedReader(s.fp.get(), span.limits[f]));
  }
  auto advance = [&](Source& s) {
    const auto& start = span.starts[s.file];
    for (;;) {
      int32_t tid, pos;
      Fragment f;
      int status;
      if (s.boot) {
        s.boot = false;
        tid = span.tids[s.file];
        pos = start.pos;
        f = start.fragment;
        status = start.accepted;
      } else
        status = s.reader->Next(inputs[s.file]->header.get(), &tid, &pos, &f);
      if (status == -1) return false;
      if (status == -2)
        throw std::runtime_error(paths[s.file] + ": truncated or invalid BAM record");
      ++stats.records_read;
      // A BAI linear index holds mapped reads only, so the indexed start of
      // the next reference can follow its unmapped reads placed at a mate.
      if (tid != span.tids[s.file] && !status) {
        ++stats.records_skipped;
        continue;
      }
      if (tid != span.tids[s.file])
        throw std::runtime_error(paths[s.file] + ": the indexed piece of " + refs.names[span.rank] +
                                 " from " + std::to_string(span.lo) + " to " + std::to_string(span.hi) +
                                 " (virtual offsets " + std::to_string(start.offset) + " to " +
                                 std::to_string(span.limits[s.file]) + ") holds a record of reference " +
                                 std::to_string(tid) + " at " + std::to_string(pos));
      if (pos >= 0) {
        if (pos < s.last)
          throw std::runtime_error(paths[s.file] + ": BAM records out of coordinate order while pooling");
        s.last = pos;
      }
      if (!status) {
        ++stats.records_skipped;
        continue;
      }
      s.pos = pos;
      s.f = f;
      return true;
    }
  };
  auto later = [&](size_t i, size_t j) {
    return std::tie(sources[i].pos, sources[i].file) > std::tie(sources[j].pos, sources[j].file);
  };
  std::vector<size_t> ready;
  ready.reserve(sources.size());
  for (size_t i = 0; i < sources.size(); ++i)
    if (advance(sources[i])) ready.push_back(i);
  const std::string& name = refs.names[span.rank];
  auto bounds = params;
  bounds.piece_lo = span.lo;
  bounds.piece_hi = span.hi;
  std::unique_ptr<ChromosomeRing> ring;
  std::string error;
  BamMergeSources<decltype(later)> pending(std::move(ready), later);
  while (!pending.Empty()) {
    const size_t i = pending.Take();
    auto& s = sources[i];
    const Fragment& f = s.f;
    auto& total = (*totals)[s.file];
    ++total.count;
    total.bases += f.end - f.start;
    if (!ring) {
      auto& chrom = piece->tracks.chroms[name];
      chrom.reference_length = refs.lengths[span.rank];
      ring.reset(new ChromosomeRing(&piece->tracks, &chrom, cap, bounds, false));
    }
    const bool long_pair = f.end - f.start >= kWait;
    bool edge = false;
    if (zones) {
      auto z = std::lower_bound(zones->begin(), zones->end(), int64_t(f.start) - guard,
                                [](const PooledZone& a, int64_t v) { return int64_t(a.hi) < v; });
      edge = z != zones->end() && int64_t(z->lo) <= int64_t(f.end) + guard;
    }
    const bool past_joint = span.lo != INT32_MIN && f.end < span.lo;
    if (long_pair || edge || past_joint) {
      if (long_pair) ++piece->tracks.long_pairs;
      if (edge) ++piece->tracks.joint_pairs;
      if (past_joint && !edge && !long_pair) {
        ++piece->tracks.late_pairs;
        if (cap > 0)
          throw std::runtime_error(paths[s.file] + " (" + name + "): cannot apply duplicate cap " +
                                   std::to_string(cap) + " exactly: read POS " +
                                   std::to_string(int64_t(s.pos) + 1) + ", fragment [" +
                                   std::to_string(f.start) + "," + std::to_string(f.end) +
                                   ") is behind retained pair history at an indexed joint");
      }
      auto& copies = piece->side_pairs[span.rank][{f.start, f.end}];
      if (cap < 0 || copies < cap) {
        ++copies;
        ring->AddEdgeCopy(f);
      }
    } else if (!ring->Add(s.pos, f, &error))
      throw std::runtime_error(paths[s.file] + " (" + name + "): " + error);
    pending.Advanced(advance(s));
  }
  if (ring && !ring->Finish(&error)) throw std::runtime_error(paths[0] + " (" + name + "): " + error);
}

// Adds the side records of all pieces with one cap across pieces: each piece
// that a pair can reach gets the copies held by other pieces, within its domain.
void AddPooledCorrections(const std::vector<PooledSpan>& spans, std::vector<Piece>& pieces,
                          const PooledReferences& refs, int cap, const BamWindowParams& params,
                          int64_t reach, BamStreamTracks* out) {
  std::map<int, std::map<Pair, int64_t>> joint_counts;
  for (auto& piece : pieces)
    for (const auto& ch : piece.side_pairs) {
      auto& counts = joint_counts[ch.first];
      for (const auto& pair : ch.second) {
        auto inserted = counts.emplace(pair.first, 0);
        if (!inserted.second) ++out->shared_edge_pairs;
        auto& total = inserted.first->second;
        total += pair.second;
        if (cap > 0) total = std::min<int64_t>(total, cap);
      }
    }
  for (const auto& entry : joint_counts) {
    const int rank = entry.first;
    auto& chrom = out->chroms.at(refs.names[rank]);
    std::vector<size_t> domains;
    for (size_t j = 0; j < spans.size(); ++j)
      if (spans[j].rank == rank) domains.push_back(j);
    for (const auto& pair : entry.second) {
      out->stats.fragments_retained += pair.second;
      out->retained_bp += int64_t(pair.first.second - pair.first.first) * pair.second;
    }
    if (domains.size() < 2) continue;  // the only piece holds every copy
    for (size_t owner : domains) {
      auto bounds = params;
      bounds.piece_lo = spans[owner].lo;
      bounds.piece_hi = spans[owner].hi;
      const auto local = pieces[owner].side_pairs.find(rank);
      std::map<int32_t, std::pair<int64_t, int64_t>> endpoints;
      for (const auto& pair : entry.second) {
        const int32_t start = pair.first.first, end = pair.first.second;
        if (int64_t(end) + reach < bounds.piece_lo || int64_t(start) - reach > bounds.piece_hi)
          continue;
        int64_t delta = pair.second;
        if (local != pieces[owner].side_pairs.end()) {
          auto it = local->second.find(pair.first);
          if (it != local->second.end()) delta -= it->second;
        }
        if (!delta) continue;
        endpoints[start].first += delta;
        endpoints[end].second += delta;
      }
      if (endpoints.empty()) continue;
      chrom.pieces.emplace_back(new BamChromRuns());
      auto& c = *chrom.pieces.back();
      c.reference_length = chrom.reference_length;
      LiveConsumers side(bounds, &c, true, false);
      for (const auto& row : endpoints) {
        if (row.second.first > INT32_MAX || row.second.second > INT32_MAX)
          throw std::runtime_error("pooled joint endpoint count exceeds signed 32 bits");
        side.Add({row.first, int32_t(row.second.first), int32_t(row.second.second)});
      }
      side.Finish(out);
    }
  }
}

}  // namespace

bool StreamPooledBamTracks(const std::vector<std::string>& paths, int threads, int cap,
                           const BamWindowParams& params, BamStreamTracks* output,
                           std::vector<BamFragmentTotals>* totals, std::string* error) {
  const BamInputRecorder record(paths, output);
  try {
    if (paths.empty() || threads < 1 || cap == 0 || cap < -1)
      throw std::runtime_error("invalid pooled BAM reader parameters");
    BamReaderPool local_pool;  // Outlive files attached to it even on read errors.
    PooledInputs initial = OpenPool(paths, params.reader_command);
    std::vector<BamIndex> indexes;
    for (auto& input : initial) {
      struct stat info;
      if (params.reader_command.empty() && input->path != "-" &&
          stat(input->path.c_str(), &info) == 0 && S_ISREG(info.st_mode)) {
        indexes.emplace_back(sam_index_load3(input->file.get(), input->path.c_str(), nullptr,
                                             HTS_IDX_SILENT_FAIL), hts_idx_destroy);
        if (indexes.back()) continue;
      }
      indexes.clear();
      break;
    }
    const bool indexed = !indexes.empty();
    const PooledReferences refs(initial, indexed);
    BamStreamTracks out;
    std::vector<BamFragmentTotals> file_totals(paths.size());
    std::string how = "coordinate stream";
    if (indexed) {
      // Pieces within chromosomes, cut at the same genomic positions in every
      // file; the largest are read first.
      int64_t reach = (int64_t(params.llocal) + 1) / 2;
      if (params.bin_width) reach = std::max(reach, int64_t(params.extension) / 2 + params.bin_width);
      const int64_t guard = std::max(reach, int64_t(cap > 0 ? kWait : 0));
      std::map<int, std::vector<PooledZone>> zones;
      int64_t not_taken = 0;
      const std::vector<PooledSpan> spans =
          PlanPooledSpans(paths, initial, refs, indexes, threads, &zones, &not_taken);
      std::vector<Piece> pieces(spans.size());
      std::vector<std::vector<BamFragmentTotals>> piece_totals(
          spans.size(), std::vector<BamFragmentTotals>(paths.size()));
      std::vector<size_t> order(spans.size());
      std::iota(order.begin(), order.end(), size_t(0));
      std::stable_sort(order.begin(), order.end(),
                       [&](size_t a, size_t b) { return spans[a].bytes > spans[b].bytes; });
      // Inflate helpers of pieces the index could not cut come out of the
      // readers, so that no more than `threads` threads work at once.
      int helpers = 0;
      for (const auto& span : spans) helpers += span.inflate;
      std::unique_ptr<hts_tpool, decltype(&hts_tpool_destroy)> helper_pool(
          helpers ? hts_tpool_init(helpers) : nullptr, hts_tpool_destroy);
      if (helpers && !helper_pool) throw std::runtime_error("cannot allocate BGZF inflate workers");
      htsThreadPool inflate = {helper_pool.get(), 2 * helpers};
      const int n = int(std::max<size_t>(1, std::min<size_t>(size_t(threads - helpers), spans.size())));
      std::vector<std::string> errors(n);
      std::atomic<size_t> next(0);
#pragma omp parallel num_threads(n)
      {
        // All exceptions must leave the OpenMP region through the caller.
        const int w = omp_get_thread_num();
        try {
          for (size_t j; (j = next.fetch_add(1)) < order.size();) {
            const size_t k = order[j];
            if (spans[k].rank < 0) {  // Count unplaced records as skipped.
              auto sources = OpenPool(paths, params.reader_command);
              refs.SetRanks(sources);
              PooledWorker worker;
              worker.totals.resize(paths.size());
              for (size_t f = 0; f < sources.size(); ++f)
                sources[f]->Select(indexes[f].get(), nullptr);
              MergeBamPiece(sources, paths, refs, cap, params, false, worker);
              for (auto& input : sources) input->Finish();
              pieces[k].tracks = std::move(worker.tracks);
            } else {
              const auto z = zones.find(spans[k].rank);
              ReadPooledSpan(paths, initial, refs, spans[k], z == zones.end() ? nullptr : &z->second,
                             cap, params, guard, spans[k].inflate ? &inflate : nullptr, &pieces[k],
                             &piece_totals[k]);
            }
          }
        } catch (const std::exception& e) {
          errors[w] = e.what();
          next.store(order.size());
        }
      }
      for (const auto& e : errors)
        if (!e.empty()) throw std::runtime_error(e);
      for (size_t k = 0; k < spans.size(); ++k) {
        for (size_t i = 0; i < paths.size(); ++i) {
          file_totals[i].count += piece_totals[k][i].count;
          file_totals[i].bases += piece_totals[k][i].bases;
        }
        auto& x = pieces[k].tracks;
        out.stats.records_read += x.stats.records_read;
        out.stats.records_skipped += x.stats.records_skipped;
        out.stats.fragments_retained += x.stats.fragments_retained;
        out.retained_bp += x.retained_bp;
        out.long_pairs += x.long_pairs;
        out.late_pairs += x.late_pairs;
        out.joint_pairs += x.joint_pairs;
        out.released_coordinates += x.released_coordinates;
        out.queued_bytes += x.queued_bytes;
        out.producer_wait_ns += x.producer_wait_ns;
        out.consumer_idle_ns += x.consumer_idle_ns;
        for (auto& c : x.chroms) {
          auto it = out.chroms.find(c.first);
          if (it == out.chroms.end())
            out.chroms.emplace(c.first, std::move(c.second));
          else
            it->second.pieces.emplace_back(new BamChromRuns(std::move(c.second)));
        }
        x = BamStreamTracks();
      }
      AddPooledCorrections(spans, pieces, refs, cap, params, reach, &out);
      size_t joints = 0;
      for (const auto& z : zones) joints += z.second.size();
      how = "indexed pieces (" + std::to_string(spans.size()) + " pieces, " + std::to_string(n) +
            " readers, " + std::to_string(helpers) + " inflate helpers, " + std::to_string(joints) +
            " joints, " + std::to_string(not_taken) + " cuts not taken)";
    } else {
      // A reader blocked on a pipe or external producer must remain under the
      // merge's control. Regular files are inflated and parsed in chunks by
      // workers that do both, each on its own blocks.
      const bool regular_files = params.reader_command.empty() &&
          std::all_of(paths.begin(), paths.end(), [](const std::string& path) {
            struct stat st;
            return path != "-" && stat(path.c_str(), &st) == 0 && S_ISREG(st.st_mode);
          });
      const bool chunked = regular_files && threads >= 3;
      const bool parallel_endpoints = chunked && threads >= 24;
      int consumer_threads = threads >= 2;
      if (regular_files && threads >= 8 && params.control && params.d)
        consumer_threads += int(params.slocal != 0) + int(params.llocal > params.slocal);
      const bool split_control = regular_files && threads >= 8 && BamControlTiles::Supports(params);
      if (split_control) consumer_threads = std::min(threads >= 16 ? 6 : 3, threads / 4);
      PooledWorker worker;
      refs.SetRanks(initial);
      worker.totals.resize(paths.size());
      if (chunked) {
        const int workers = std::max(1, threads - 1 - consumer_threads - int(parallel_endpoints));
        BamChunkReaders readers(initial, workers);
        if (parallel_endpoints)
          MergeBamPiece<true>(readers.sources, paths, refs, cap, params, consumer_threads, worker,
                              split_control);
        else
          MergeBamPiece(readers.sources, paths, refs, cap, params, consumer_threads, worker,
                        split_control);
        how += " (" + std::to_string(workers) + " inflate-and-parse workers; " +
               std::to_string(readers.joined()) + " chunks joined, " +
               std::to_string(readers.reread()) + " read again)";
        if (parallel_endpoints) how += " (endpoint worker)";
      } else {
        htsThreadPool inflate = {};
        if (threads >= 3) {
          auto& pool = params.pool ? *params.pool : local_pool;
          const int workers = threads - 1 - consumer_threads;
          inflate.pool = pool.Workers(workers);
          inflate.qsize = std::max(2, workers);
        }
        for (auto& input : initial) input->UseStream(inflate.pool ? &inflate : nullptr, regular_files);
        MergeBamPiece(initial, paths, refs, cap, params, consumer_threads, worker, split_control);
      }
      if (split_control) how += " (control tiles)";
      if (consumer_threads > 1)
        how += " (" + std::to_string(consumer_threads) + " pileup workers)";
      for (auto& input : initial) input->Finish();
      file_totals = worker.totals;
      auto& w = worker.tracks;
      for (auto& c : w.chroms) out.chroms.emplace(c.first, std::move(c.second));
      out.stats.records_read += w.stats.records_read;
      out.stats.records_skipped += w.stats.records_skipped;
      out.stats.fragments_retained += w.stats.fragments_retained;
      out.retained_bp += w.retained_bp;
      out.long_pairs += w.long_pairs;
      out.late_pairs += w.late_pairs;
      out.released_coordinates += w.released_coordinates;
      out.queued_bytes += w.queued_bytes;
      out.producer_wait_ns += w.producer_wait_ns;
      out.consumer_idle_ns += w.consumer_idle_ns;
    }
    for (const auto& f : file_totals) {
      out.stats.fragments_parsed += f.count;
      out.stats.fragment_bp_parsed += f.bases;
    }
    out.stats.duplicates_removed = out.stats.fragments_parsed - out.stats.fragments_retained;
    fprintf(stderr, "[RapidMACS] pooled %zu %s BAMs by %s: %lld parsed, %lld retained, "
                    "%lld duplicate removals; long=%lld late=%lld\n",
            paths.size(), params.control ? "control" : "treatment", how.c_str(),
            (long long)out.stats.fragments_parsed, (long long)out.stats.fragments_retained,
            (long long)out.stats.duplicates_removed, (long long)out.long_pairs, (long long)out.late_pairs);
    *output = std::move(out);
    *totals = std::move(file_totals);
    error->clear();
    return true;
  } catch (const std::exception& e) {
    *error = e.what();
    return false;
  }
}

bool StreamSortedFragmentTracks(macs3::FragmentIterator& iter,
                                const Macs3FragPeakPipelineParams& params, BamStreamTracks* out,
                                std::string* error) {
  const BamInputRecorder record({iter.InputPath()}, out);
  BamWindowParams windows;
  windows.treatment_local = !params.no_lambda;
  windows.fragment_windows = true;
  windows.llocal = params.llocal_bp;
  int32_t chrom_id = -1, previous = -1;
  std::unique_ptr<ChromosomeRing> ring;
  const macs3::FragmentRecord* batch;
  size_t size;
  while (iter.NextBatch(&batch, &size)) {
    for (size_t i = 0; i < size; ++i) {
      const auto& rec = batch[i];
      if (rec.chrom_id < 0 || rec.end <= rec.start) continue;
      if (rec.chrom_id < chrom_id) {
        *error = "input not chrom-grouped (chrom_id decreased after transition)";
        return false;
      }
      if (rec.chrom_id != chrom_id) {
        if (ring && !ring->Finish(error)) return false;
        if (size_t(rec.chrom_id) >= iter.ChromNames().size()) {
          *error = "iterator chromosome table is smaller than observed chrom ids";
          return false;
        }
        chrom_id = rec.chrom_id;
        previous = -1;
        auto& chrom = out->chroms[iter.ChromNames()[chrom_id]];
        ring.reset(new ChromosomeRing(out, &chrom, -1, windows, false));
      }
      if (rec.start < previous) {
        *error = "input not start-sorted within chromosome";
        return false;
      }
      previous = rec.start;
      if (!rec.count || rec.count > INT32_MAX) {
        *error = "fragment count outside positive int32 range";
        return false;
      }
      ++out->stats.records_read;
      int32_t w = rec.count;
      if (params.frag_pileup_max_count > 0) w = std::min(w, params.frag_pileup_max_count);
      if (params.macs3_uint8_counts) w = uint8_t(w);
      if (!w) continue;
      Fragment f;
      f.start = rec.start;
      f.end = rec.end;
      f.count = w;
      if (!ring->Add(f.start, f, error, w)) return false;
    }
  }
  if (!iter.Error().empty()) {
    *error = iter.Error();
    return false;
  }
  // A file iterator counts every row it read, kept by a selection by barcode or
  // not: MACS3's fragment length comes from all of them.
  macs3::FragmentRowTotals totals;
  if (iter.RowTotals(&totals)) {
    out->stats.rows_parsed = totals.rows;
    out->stats.row_bp_parsed = totals.row_bp;
  }
  return !ring || ring->Finish(error);
}

namespace {
// A BGZF block header as htslib and bgzip write it: the BC subfield is the
// only extra field and holds the compressed block size minus one.
bool IsBgzfHeader(const unsigned char* p) {
  return p[0] == 0x1f && p[1] == 0x8b && p[2] == 8 && p[3] == 4 && p[10] == 6 && p[11] == 0 &&
         p[12] == 'B' && p[13] == 'C' && p[14] == 2 && p[15] == 0;
}
// File offset of the first block at or after `from` whose stated size leads
// to another block header or to the end of the file. No index is needed.
int64_t NextBgzfBlock(FILE* f, int64_t from, int64_t size) {
  // Kept under 128 KiB on purpose. glibc serves larger blocks by mmap and, the
  // first time one is freed, raises that limit to its size for the rest of the
  // run; blocks below the new limit then come from the heap and are not handed
  // back when freed. A scratch block here cost about 0.1 GiB at the peak.
  std::vector<unsigned char> buf(size_t(126976));
  if (fseeko(f, from, SEEK_SET)) return -1;
  const size_t n = fread(buf.data(), 1, buf.size(), f);
  for (size_t i = 0; i + 18 <= n; ++i) {
    if (!IsBgzfHeader(&buf[i])) continue;
    const size_t next = i + (size_t(buf[i + 16]) | size_t(buf[i + 17]) << 8) + 1;
    if (from + int64_t(next) == size) return from + i;
    if (next + 18 <= n) {
      if (IsBgzfHeader(&buf[next])) return from + i;
      continue;
    }
    // The header that should follow lies beyond what was read: look at it in the file.
    unsigned char head[18];
    if (!fseeko(f, from + int64_t(next), SEEK_SET) && fread(head, 1, sizeof head, f) == sizeof head &&
        IsBgzfHeader(head))
      return from + i;
  }
  return -1;
}
struct FragmentCut {
  int64_t after = 0;  // virtual offset of the piece's first line
  int32_t tid = -1, pos = -1;
};
class ChromTable {
 public:
  int32_t Intern(const char* name) {
    std::lock_guard<std::mutex> lock(mutex_);
    auto it = index_.find(name);
    if (it == index_.end()) {
      it = index_.emplace(name, int32_t(names_.size())).first;
      names_.push_back(name);
    }
    return it->second;
  }
  std::vector<std::string> Names() {
    std::lock_guard<std::mutex> lock(mutex_);
    return names_;
  }

 private:
  std::mutex mutex_;
  std::unordered_map<std::string, int32_t> index_;
  std::vector<std::string> names_;
};
struct LineBuffer {
  kstring_t s = {0, 0, nullptr};
  ~LineBuffer() { free(s.s); }
};

// Cut the file at block starts. A piece begins at the first line that starts
// after its block start, so the piece before it owns the line in progress.
// The first record after each cut gives the joint's chromosome and position.
bool FindFragmentCuts(const std::string& path, int threads, ChromTable* table,
                      std::vector<FragmentCut>* cuts) {
  struct stat st;
  if (stat(path.c_str(), &st) || !S_ISREG(st.st_mode)) return false;
  std::unique_ptr<FILE, int (*)(FILE*)> raw(fopen(path.c_str(), "rb"), fclose);
  ReaderPtr fp(bgzf_open(path.c_str(), "r"), bgzf_close);
  if (!raw || !fp || bgzf_compression(fp.get()) != 2) return false;
  const int64_t size = st.st_size, target = 3 * int64_t(threads);
  cuts->assign(1, FragmentCut());
  int64_t last_block = 0;
  LineBuffer line;
  for (int64_t k = 1; k < target; ++k) {
    const int64_t block = NextBgzfBlock(raw.get(), size / target * k, size);
    if (block <= last_block) continue;
    last_block = block;
    if (bgzf_seek(fp.get(), block << 16, SEEK_SET) < 0 || bgzf_getline(fp.get(), '\n', &line.s) < 0)
      continue;
    FragmentCut c;
    c.after = bgzf_tell(fp.get());
    // An offset of zero inside a block cannot be told from the block start.
    if (!(c.after & 0xffff) || c.after <= cuts->back().after) continue;
    for (;;) {
      if (bgzf_getline(fp.get(), '\n', &line.s) < 0) break;
      macs3::internal::ParsedFragmentLine rec;
      const char* reason = nullptr;
      const auto status = macs3::internal::ParseFragmentLine(line.s.s, line.s.l, &rec, &reason);
      if (status == macs3::internal::LineStatus::kSkip) continue;
      if (status == macs3::internal::LineStatus::kError) return false;
      c.tid = table->Intern(rec.chrom);
      c.pos = rec.start;
      break;
    }
    if (c.tid < 0) break;  // nothing but skipped lines to the end of the file
    if (c.tid == cuts->back().tid && c.pos == cuts->back().pos) continue;
    cuts->push_back(c);
  }
  return cuts->size() > 1;
}

// Several producers on one coordinate-sorted BGZF fragments file. Each reads
// its own piece through its own ring; fragments within reach of a joint go to
// side tables, and each neighbouring piece receives the difference at the end,
// as for indexed BAM pieces. Fragment input has no duplicate cap.
bool ReadFragmentPieces(const std::string& path, int threads,
                        const Macs3FragPeakPipelineParams& params,
                        const std::vector<FragmentCut>& cuts, ChromTable* table,
                        BamStreamTracks* out, std::string* error) {
  BamWindowParams windows;
  windows.treatment_local = !params.no_lambda;
  windows.fragment_windows = true;
  windows.llocal = params.llocal_bp;
  std::vector<std::vector<int32_t>> joints(table->Names().size());
  for (size_t i = 1; i < cuts.size(); ++i) joints[cuts[i].tid].push_back(cuts[i].pos);
  for (const auto& j : joints)
    if (!std::is_sorted(j.begin(), j.end())) return false;
  auto piece_params = [&](size_t i, int32_t tid) {
    auto p = windows;
    if (i && cuts[i].tid == tid) p.piece_lo = cuts[i].pos;
    if (i + 1 < cuts.size() && cuts[i + 1].tid == tid) p.piece_hi = cuts[i + 1].pos;
    return p;
  };
  const int64_t reach = (int64_t(windows.llocal) + 1) / 2;
  static const std::vector<int32_t> no_joints;
  std::vector<Piece> pieces(cuts.size());
  auto read_piece = [&](size_t i) {
    auto& piece = pieces[i];
    auto& file = piece.tracks;
    LineBuffer line;
    try {
      ReaderPtr fp(bgzf_open(path.c_str(), "r"), bgzf_close);
      if (!fp || (i && bgzf_seek(fp.get(), cuts[i].after, SEEK_SET) < 0))
        throw std::runtime_error("cannot seek to fragment piece");
      const int64_t stop = i + 1 < cuts.size() ? cuts[i + 1].after : -1;
      std::unique_ptr<ChromosomeRing> ring;
      std::set<int32_t> seen;
      std::string name;
      int32_t active = -1;
      const std::vector<int32_t>* js = &no_joints;
      for (;;) {
        if (stop >= 0 && bgzf_tell(fp.get()) >= stop) break;
        const int got = bgzf_getline(fp.get(), '\n', &line.s);
        if (got == -1) break;
        if (got < -1) throw std::runtime_error("BGZF read error in fragment piece");
        macs3::internal::ParsedFragmentLine rec;
        const char* reason = nullptr;
        const auto status = macs3::internal::ParseFragmentLine(line.s.s, line.s.l, &rec, &reason,
                                                               params.barcodes != nullptr);
        if (status == macs3::internal::LineStatus::kSkip) continue;
        if (status == macs3::internal::LineStatus::kError) throw std::runtime_error(reason);
        // Every row counts toward MACS3's fragment length; with a selection by
        // barcode only the selected ones go on, before the order and chromosome
        // checks below.
        ++file.stats.rows_parsed;
        file.stats.row_bp_parsed += int64_t(rec.end) - rec.start;
        if (params.barcodes != nullptr && !params.barcodes->Contains(rec.barcode, rec.barcode_len))
          continue;
        if (active < 0 || name != rec.chrom) {
          const int32_t tid = table->Intern(rec.chrom);
          if (!seen.insert(tid).second) {
            piece.result = BamStreamResult::unsorted;
            break;
          }
          if (ring && !ring->Finish(&piece.error)) throw std::runtime_error(piece.error);
          ring.reset();
          active = tid;
          name = rec.chrom;
          js = size_t(tid) < joints.size() ? &joints[tid] : &no_joints;
          piece.order.push_back({tid, rec.start, rec.start});
        } else if (piece.order.back().last > rec.start) {
          piece.result = BamStreamResult::unsorted;
          break;
        }
        piece.order.back().last = rec.start;
        if (!rec.count || rec.count > uint32_t(INT32_MAX))
          throw std::runtime_error("fragment count outside positive int32 range");
        ++file.stats.records_read;
        int32_t w = int32_t(rec.count);
        if (params.frag_pileup_max_count > 0) w = std::min(w, params.frag_pileup_max_count);
        if (params.macs3_uint8_counts) w = uint8_t(w);
        if (!w) continue;
        Fragment f;
        f.start = rec.start;
        f.end = rec.end;
        f.count = w;
        if (!ring) {
          auto& chrom = file.chroms[name];
          ring.reset(new ChromosomeRing(&file, &chrom, -1, piece_params(i, active), false));
        }
        const bool long_pair = f.end - f.start >= kWait;
        auto bound = std::lower_bound(js->begin(), js->end(), int64_t(f.start) - reach);
        const bool edge = bound != js->end() && *bound <= int64_t(f.end) + reach;
        if (long_pair || edge) {
          if (long_pair) ++file.long_pairs;
          if (edge) ++file.joint_pairs;
          piece.side_pairs[active][{f.start, f.end}] += w;
          ring->AddEdgeCopy(f, w);
        } else if (!ring->Add(f.start, f, &piece.error, w))
          throw std::runtime_error(piece.error);
      }
      if (piece.result == BamStreamResult::ok && ring && !ring->Finish(&piece.error))
        throw std::runtime_error(piece.error);
    } catch (const std::exception& e) {
      piece.result = BamStreamResult::error;
      piece.error = e.what();
    }
  };
  const int workers = int(std::min<size_t>(threads, cuts.size()));
  std::atomic<size_t> next(0);
  std::vector<std::thread> pool;
  for (int w = 0; w < workers; ++w)
    pool.emplace_back([&] {
      for (size_t i; (i = next.fetch_add(1)) < pieces.size();) read_piece(i);
    });
  for (auto& t : pool) t.join();
  const std::vector<std::string> names = table->Names();
  std::set<int32_t> seen;
  int32_t active = -1, previous = -1;
  for (auto& piece : pieces) {
    if (piece.result != BamStreamResult::ok) {
      *error = piece.error.empty() ? "fragment pieces are not coordinate sorted" : piece.error;
      return false;
    }
    for (const auto& range : piece.order) {
      if (range.tid != active) {
        if (!seen.insert(range.tid).second) return false;
        active = range.tid;
        previous = -1;
      }
      if (range.first < previous) return false;
      previous = range.last;
    }
  }
  for (auto& piece : pieces) {
    auto& x = piece.tracks;
    out->stats.records_read += x.stats.records_read;
    out->stats.rows_parsed += x.stats.rows_parsed;
    out->stats.row_bp_parsed += x.stats.row_bp_parsed;
    out->stats.fragments_retained += x.stats.fragments_retained;
    out->released_coordinates += x.released_coordinates;
    out->retained_bp += x.retained_bp;
    out->late_pairs += x.late_pairs;
    out->long_pairs += x.long_pairs;
    out->joint_pairs += x.joint_pairs;
    for (auto& c : x.chroms) {
      auto it = out->chroms.find(c.first);
      if (it == out->chroms.end())
        out->chroms.emplace(c.first, std::move(c.second));
      else
        it->second.pieces.emplace_back(new BamChromRuns(std::move(c.second)));
    }
  }
  std::map<int32_t, std::map<Pair, int64_t>> joint_counts;
  for (auto& piece : pieces)
    for (const auto& ch : piece.side_pairs) {
      auto& counts = joint_counts[ch.first];
      for (const auto& pair : ch.second) {
        auto inserted = counts.emplace(pair.first, 0);
        if (!inserted.second) ++out->shared_edge_pairs;
        inserted.first->second += pair.second;
      }
    }
  for (const auto& entry : joint_counts) {
    const int32_t tid = entry.first;
    auto& chrom = out->chroms.at(names[tid]);
    std::vector<size_t> domains;
    for (size_t j = 1; j < cuts.size(); ++j)
      if (cuts[j].tid == tid) {
        if (domains.empty()) domains.push_back(j - 1);
        domains.push_back(j);
      }
    for (const auto& pair : entry.second) {
      out->stats.fragments_retained += pair.second;
      out->retained_bp += int64_t(pair.first.second - pair.first.first) * pair.second;
    }
    for (size_t owner : domains) {
      const auto bounds = piece_params(owner, tid);
      const auto local = pieces[owner].side_pairs.find(tid);
      std::map<int32_t, std::pair<int64_t, int64_t>> endpoints;
      for (const auto& pair : entry.second) {
        const int32_t start = pair.first.first, end = pair.first.second;
        if (int64_t(end) + reach < bounds.piece_lo || int64_t(start) - reach > bounds.piece_hi)
          continue;
        int64_t delta = pair.second;
        if (local != pieces[owner].side_pairs.end()) {
          auto it = local->second.find(pair.first);
          if (it != local->second.end()) delta -= it->second;
        }
        if (!delta) continue;
        endpoints[start].first += delta;
        endpoints[end].second += delta;
      }
      if (endpoints.empty()) continue;
      chrom.pieces.emplace_back(new BamChromRuns());
      auto& c = *chrom.pieces.back();
      c.reference_length = chrom.reference_length;
      LiveConsumers side(bounds, &c, true, false);
      for (const auto& row : endpoints) {
        if (row.second.first > INT32_MAX || row.second.second > INT32_MAX) {
          *error = path + ": fragment joint endpoint count exceeds signed 32 bits";
          return false;
        }
        side.Add({row.first, int32_t(row.second.first), int32_t(row.second.second)});
      }
      side.Finish(out);
    }
  }
  fprintf(stderr, "[RapidMACS] %s: %zu disjoint fragment pieces, %d readers\n", path.c_str(),
          cuts.size(), workers);
  return true;
}
}  // namespace

bool StreamSortedFragmentFilePieces(const std::string& path, int threads,
                                    const Macs3FragPeakPipelineParams& params,
                                    BamStreamTracks* out, std::string* error) {
  if (threads < 2 || path == "-") return false;
  ChromTable table;
  std::vector<FragmentCut> cuts;
  if (!FindFragmentCuts(path, threads, &table, &cuts)) return false;
  BamStreamTracks tracks;
  const BamInputRecorder record({path}, out);
  if (!ReadFragmentPieces(path, threads, params, cuts, &table, &tracks, error)) return false;
  *out = std::move(tracks);
  return true;
}

bool CountUnsortedBam(const std::string& path, int threads, int cap, const BamWindowParams& params,
                      BamStreamTracks* out, std::string* error) {
  const BamInputRecorder record({path}, out);
  std::vector<ChromFragments> sorted;
  FragmentInputStats stats;
  *out = BamStreamTracks();
  *error = "failed to collect and sort unsorted BAM " + path;
  if (!LoadFragmentsFromBampe(path, &sorted, &stats, threads, cap)) return false;
  for (auto& ch : sorted) {
    if (ch.frags.empty()) continue;
    auto& chrom = out->chroms[ch.name];
    chrom.reference_length = ch.reference_length;
    ChromosomeRing ring(out, &chrom, -1, params, false);
    for (const auto& f : ch.frags)
      if (!ring.Add(f.start, f, error)) return false;
    if (!ring.Finish(error)) return false;
    std::vector<Fragment>().swap(ch.frags);
  }
  if (out->stats.fragments_retained != stats.fragments_retained) return false;
  out->stats = stats;
  error->clear();
  return true;
}
// ===========================================================================
// Text fragments (BEDPE and FRAG) through the rings and the joint corrections
// of this file.
// ===========================================================================
namespace {
using namespace textio;

// Edge fragments lie within this distance of a joint: the reach of their
// windows plus the cap history (kWait) a joint could otherwise cut off.
struct TextReach {
  explicit TextReach(const BamWindowParams& w) {
    const int64_t span = std::max<int64_t>(w.d, std::max<int64_t>(w.slocal, w.llocal));
    reach = (span + 1) / 2 + 1;
    if (w.bin_width) reach = std::max<int64_t>(reach, int64_t(w.extension) / 2 + w.bin_width);
    guard = reach + kWait;
  }
  int64_t reach, guard;
};

struct TextFragment {
  int32_t start, end;
  int32_t weight;  // pileup weight (FRAG: after the count options)
  int32_t raw;     // FRAG: the count column; BEDPE: 1
};

class TextFragmentParser {
 public:
  TextFragmentParser(const TextFragmentOptions& options, TextFragmentStats* stats, std::string path)
      : options_(options), stats_(stats), path_(std::move(path)) {}
  // 1 for a fragment, 0 for a line that gives none (comment, malformed BEDPE
  // line, FRAG row of weight zero). A malformed FRAG line throws.
  int Parse(const char* b, size_t n, const char** chrom, size_t* chrom_len, TextFragment* f) {
    const char* e = b + n;
    while (e > b && IsSpace(e[-1])) --e;
    while (b < e && IsSpace(*b)) ++b;
    if (b == e || *b == '#') return 0;
    if (!options_.frag && (StartsWith(b, e, "track") || StartsWith(b, e, "browser"))) return 0;
    return options_.frag ? ParseFrag(b, e, chrom, chrom_len, f)
                         : ParseBedpe(b, e, chrom, chrom_len, f);
  }

 private:
  static bool IsSpace(char c) {
    return c == ' ' || c == '\t' || c == '\n' || c == '\v' || c == '\f' || c == '\r';
  }
  static bool StartsWith(const char* b, const char* e, const char* prefix) {
    const size_t n = std::strlen(prefix);
    return size_t(e - b) >= n && !std::memcmp(b, prefix, n);
  }
  // strtol's base-10 grammar over a whole field, within int32.
  static bool Int32(const char* b, const char* e, int32_t* out) {
    while (b < e && IsSpace(*b)) ++b;
    bool neg = false;
    if (b < e && (*b == '+' || *b == '-')) neg = *b++ == '-';
    if (b == e) return false;
    int64_t v = 0;
    for (; b < e; ++b) {
      if (*b < '0' || *b > '9') return false;
      v = v * 10 + (*b - '0');
      if (v > (int64_t(1) << 40)) return false;
    }
    if (neg) v = -v;
    if (v < INT32_MIN || v > INT32_MAX) return false;
    *out = int32_t(v);
    return true;
  }
  int ParseBedpe(const char* b, const char* e, const char** chrom, size_t* chrom_len,
                 TextFragment* f) {
    // Six or more fields mean bedtools' mate columns.
    const char* fb[7];
    int nf = 0;
    const char* at = b;
    fb[nf++] = b;
    while (nf < 7) {
      const char* t = static_cast<const char*>(std::memchr(at, '\t', size_t(e - at)));
      if (!t) break;
      fb[nf++] = at = t + 1;
    }
    auto end_of = [&](int i) { return i + 1 < nf ? fb[i + 1] - 1 : e; };
    int32_t s1, e1, s2, e2;
    bool ok = false;
    if (nf >= 6) {
      const size_t l0 = size_t(end_of(0) - fb[0]), l3 = size_t(end_of(3) - fb[3]);
      if (l0 == l3 && !std::memcmp(fb[0], fb[3], l0) && Int32(fb[1], end_of(1), &s1) &&
          Int32(fb[2], end_of(2), &e1) && Int32(fb[4], end_of(4), &s2) &&
          Int32(fb[5], end_of(5), &e2)) {
        f->start = std::min(s1, s2);
        f->end = std::max(e1, e2);
        ok = l0 > 0;
      }
    } else if (nf >= 3 && Int32(fb[1], end_of(1), &f->start) && Int32(fb[2], end_of(2), &f->end)) {
      ok = end_of(0) > fb[0];
    }
    if (!ok || f->start < 0 || f->end <= f->start) {
      ++stats_->malformed;
      if (stats_->examples.size() < 5)
        stats_->examples.push_back(std::string(b, size_t(std::min<ptrdiff_t>(e - b, 80))));
      return 0;
    }
    *chrom = fb[0];
    *chrom_len = size_t(end_of(0) - fb[0]);
    f->weight = f->raw = 1;
    return 1;
  }
  int ParseFrag(const char* b, const char* e, const char** chrom, size_t* chrom_len,
                TextFragment* f) {
    line_.assign(b, size_t(e - b));
    macs3::internal::ParsedFragmentLine rec;
    const char* reason = nullptr;
    const auto status = macs3::internal::ParseFragmentLine(&line_[0], line_.size(), &rec, &reason,
                                                           options_.barcodes != nullptr);
    if (status == macs3::internal::LineStatus::kSkip) return 0;
    if (status == macs3::internal::LineStatus::kError)
      throw std::runtime_error(path_ + ": " + reason);
    if (!rec.count || rec.count > uint32_t(INT32_MAX))
      throw std::runtime_error(path_ + ": fragment count outside positive int32 range");
    const int32_t raw = int32_t(rec.count);
    ++stats_->rows;
    stats_->row_bases += int64_t(rec.end) - rec.start;
    // A row that is not selected is counted above, for MACS3's fragment length,
    // and goes no further.
    if (options_.barcodes != nullptr &&
        !options_.barcodes->Contains(rec.barcode, rec.barcode_len))
      return 0;
    int32_t w = raw;
    if (options_.frag_max_count > 0) w = std::min(w, options_.frag_max_count);
    if (options_.macs3_uint8_counts) w = uint8_t(w);
    if (!w) return 0;
    f->start = rec.start;
    f->end = rec.end;
    f->weight = w;
    f->raw = raw;
    *chrom = rec.chrom;
    *chrom_len = std::strlen(rec.chrom);
    return 1;
  }
  const TextFragmentOptions& options_;
  TextFragmentStats* stats_;
  std::string path_;
  std::string line_;
};

struct TextCut {
  int64_t offset;  // of a line start; plain: byte offset; BGZF: virtual offset
  std::string chrom;
  int32_t pos;
};

// A BGZF stream between two virtual offsets that are line starts.
class BgzfRangeSource : public LineSource {
 public:
  BgzfRangeSource(const std::string& path, int64_t begin, int64_t limit)
      : fp_(bgzf_open(path.c_str(), "r"), bgzf_close), limit_(limit) {
    if (!fp_ || (begin > 0 && bgzf_seek(fp_.get(), begin, SEEK_SET) < 0))
      throw std::runtime_error(path + ": cannot open or seek BGZF piece");
  }

 protected:
  int64_t Fill(char* dst, size_t room) override {
    size_t wanted = room;
    if (limit_ >= 0) {
      if (bgzf_tell(fp_.get()) >= limit_) return 0;
      if (bgzf_peek(fp_.get()) < 0) return fp_->errcode ? -1 : 0;
      const int64_t current = bgzf_tell(fp_.get());
      if (current >= limit_) return 0;
      wanted = std::min<size_t>(room, size_t(fp_->block_length - fp_->block_offset));
      if ((current >> 16) == (limit_ >> 16)) wanted = std::min<size_t>(wanted, size_t(limit_ - current));
    }
    return bgzf_read(fp_.get(), dst, wanted);
  }

 private:
  std::unique_ptr<BGZF, decltype(&bgzf_close)> fp_;
  int64_t limit_;
};

// One text file: how it can be cut, and readers of its parts.
class TextFile {
 public:
  enum Kind { kPlain, kBgzf, kStream };
  explicit TextFile(const std::string& path) : path_(path) {
    struct stat st;
    if (path != "-" && stat(path.c_str(), &st) == 0 && S_ISREG(st.st_mode)) {
      size_ = st.st_size;
      std::unique_ptr<BGZF, decltype(&bgzf_close)> probe(bgzf_open(path.c_str(), "r"), bgzf_close);
      if (!probe) throw std::runtime_error("failed to open " + path);
      const int compression = bgzf_compression(probe.get());
      kind_ = compression == 0 ? kPlain : compression == 2 ? kBgzf : kStream;
      if (kind_ == kPlain) {
        fd_ = open(path.c_str(), O_RDONLY);
        if (fd_ < 0) throw std::runtime_error("failed to open " + path);
      }
    } else {
      kind_ = kStream;
    }
  }
  ~TextFile() {
    if (fd_ >= 0) close(fd_);
  }
  TextFile(const TextFile&) = delete;
  TextFile& operator=(const TextFile&) = delete;
  Kind kind() const { return kind_; }
  const std::string& path() const { return path_; }
  int64_t size() const { return size_; }
  // Bytes of the compressed or plain file before a cut; the whole file at -1.
  int64_t BytesAt(int64_t offset) const {
    if (offset < 0) return size_;
    return kind_ == kBgzf ? offset >> 16 : offset;
  }
  std::unique_ptr<LineSource> Lines(int64_t begin, int64_t end, int threads) const {
    if (kind_ == kPlain)
      return std::unique_ptr<LineSource>(new RangeSource(fd_, begin, end < 0 ? size_ : end));
    if (kind_ == kBgzf)
      return std::unique_ptr<LineSource>(new BgzfRangeSource(path_, begin, end));
    return std::unique_ptr<LineSource>(new BgzfSource(path_, threads));
  }
  // The first line at or after byte `probe` that parses as a fragment. For
  // BGZF, the first such line in a block whose compressed start is at or after
  // it, skipping the line in progress, which belongs to the piece before.
  bool CutAt(int64_t probe, TextFragmentParser& parser, TextCut* cut) const {
    if (kind_ == kPlain) return PlainCutAt(probe, parser, cut);
    std::unique_ptr<FILE, int (*)(FILE*)> raw(fopen(path_.c_str(), "rb"), fclose);
    std::unique_ptr<BGZF, decltype(&bgzf_close)> fp(bgzf_open(path_.c_str(), "r"), bgzf_close);
    if (!raw || !fp) return false;
    const int64_t block = probe <= 0 ? 0 : NextBgzfBlock(raw.get(), probe, size_);
    if (block < 0 || bgzf_seek(fp.get(), block << 16, SEEK_SET) < 0) return false;
    kstring_t line = {0, 0, nullptr};
    std::unique_ptr<kstring_t, void (*)(kstring_t*)> guard(&line, [](kstring_t* k) { free(k->s); });
    if (block > 0 && bgzf_getline(fp.get(), '\n', &line) < 0) return false;
    return WalkTo(fp.get(), &line, parser, cut, nullptr);
  }
  // Exact starts of every chromosome's lines, in file order.
  bool ChromosomeStarts(TextFragmentParser& parser, std::vector<TextCut>* starts) const {
    starts->clear();
    if (kind_ == kStream) return false;
    TextCut cut;
    if (!CutAt(0, parser, &cut)) return true;  // no fragments at all
    starts->push_back(cut);
    for (;;) {
      TextCut next;
      bool found = false;
      if (kind_ == kPlain) {
        int64_t lo = starts->back().offset, hi = size_;
        while (hi - lo > 1) {
          const int64_t mid = lo + (hi - lo) / 2;
          TextCut at;
          const bool ok = CutAt(mid, parser, &at);
          if (!ok || at.chrom != starts->back().chrom) {
            hi = mid;
            next = at;
            found = ok;
          } else {
            lo = mid;
          }
        }
      } else {
        // Bisect over block positions for the last probe still on this
        // chromosome, then walk line by line to its end.
        int64_t lo = starts->back().offset >> 16, hi = size_;
        TextCut last = starts->back();
        while (hi - lo > 1) {
          const int64_t mid = lo + (hi - lo) / 2;
          TextCut at;
          if (CutAt(mid, parser, &at) && at.chrom == starts->back().chrom) {
            lo = mid;
            last = at;
          } else {
            hi = mid;
          }
        }
        std::unique_ptr<BGZF, decltype(&bgzf_close)> fp(bgzf_open(path_.c_str(), "r"), bgzf_close);
        if (!fp || bgzf_seek(fp.get(), last.offset, SEEK_SET) < 0) return false;
        kstring_t line = {0, 0, nullptr};
        std::unique_ptr<kstring_t, void (*)(kstring_t*)> guard(&line, [](kstring_t* k) { free(k->s); });
        found = WalkTo(fp.get(), &line, parser, &next, &starts->back().chrom);
      }
      if (!found) break;
      if (next.offset <= starts->back().offset) return false;
      starts->push_back(next);
    }
    return true;
  }

 private:
  // The next line that parses as a fragment; with `other`, on another chromosome.
  bool WalkTo(BGZF* fp, kstring_t* line, TextFragmentParser& parser, TextCut* cut,
              const std::string* other) const {
    for (;;) {
      const int64_t at = bgzf_tell(fp);
      if (bgzf_getline(fp, '\n', line) < 0) return false;
      const char* chrom;
      size_t len;
      TextFragment f;
      if (parser.Parse(line->s, line->l, &chrom, &len, &f) != 1) continue;
      if (other && other->size() == len && !std::memcmp(other->data(), chrom, len)) continue;
      *cut = {at, std::string(chrom, len), f.start};
      return true;
    }
  }
  bool PlainCutAt(int64_t probe, TextFragmentParser& parser, TextCut* cut) const {
    int64_t at = probe;
    if (at > 0 && !LineStartAfter(probe - 1, &at)) return false;
    std::string text;
    while (at < size_) {
      int64_t next;
      if (!ReadPlainLine(at, &text, &next)) return false;
      const char* chrom;
      size_t len;
      TextFragment f;
      if (parser.Parse(text.data(), text.size(), &chrom, &len, &f) == 1) {
        *cut = {at, std::string(chrom, len), f.start};
        return true;
      }
      at = next;
    }
    return false;
  }
  bool LineStartAfter(int64_t from, int64_t* at) const {
    char buf[65536];
    for (int64_t p = from; p < size_;) {
      const ssize_t got = pread(fd_, buf, sizeof buf, p);
      if (got <= 0) return false;
      const void* nl = std::memchr(buf, '\n', size_t(got));
      if (nl) {
        *at = p + (static_cast<const char*>(nl) - buf) + 1;
        return true;
      }
      p += got;
    }
    return false;
  }
  bool ReadPlainLine(int64_t at, std::string* text, int64_t* next) const {
    char buf[4096];
    text->clear();
    for (int64_t p = at; p < size_;) {
      const ssize_t got = pread(fd_, buf, sizeof buf, p);
      if (got <= 0) return false;
      const void* nl = std::memchr(buf, '\n', size_t(got));
      if (nl) {
        const size_t k = size_t(static_cast<const char*>(nl) - buf);
        text->append(buf, k);
        *next = p + int64_t(k) + 1;
        return true;
      }
      text->append(buf, size_t(got));
      p += got;
    }
    *next = size_;
    return true;
  }
  std::string path_;
  Kind kind_ = kStream;
  int fd_ = -1;
  int64_t size_ = 0;
};

// The fragments of one line source.
class FragmentLines {
 public:
  FragmentLines(std::unique_ptr<LineSource> source, TextFragmentParser& parser)
      : source_(std::move(source)), parser_(parser) {}
  // False at the end.
  bool Next() {
    const char* line;
    size_t n;
    while (source_->Next(&line, &n)) {
      ++lines_;
      const char* chrom;
      size_t len;
      if (parser_.Parse(line, n, &chrom, &len, &fragment_) != 1) continue;
      // The line buffer moves on; keep the name of the current chromosome.
      if (chrom_.size() != len || std::memcmp(chrom_.data(), chrom, len)) chrom_.assign(chrom, len);
      return true;
    }
    return false;
  }
  const std::string& chrom() const { return chrom_; }
  const TextFragment& fragment() const { return fragment_; }
  int64_t lines() const { return lines_; }

 private:
  std::unique_ptr<LineSource> source_;
  TextFragmentParser& parser_;
  std::string chrom_;
  TextFragment fragment_{0, 0, 0, 0};
  int64_t lines_ = 0;
};

using TextJoints = std::map<std::string, std::vector<int32_t>>;

struct TextPiece {
  BamStreamTracks tracks;
  TextFragmentStats stats;
  struct Range {
    std::string chrom;
    int32_t first, last;
  };
  std::vector<Range> order;
  std::map<std::string, std::map<Pair, int64_t>> side;  // fragments near a joint
  std::vector<BamFragmentTotals> totals;                // one per file of the role
  int64_t lines = 0, parsed = 0, bases = 0, edges = 0;
  BamStreamResult result = BamStreamResult::ok;
  std::string error;
};

// One coordinate-sorted stream, or the streams of several files of one role
// for one chromosome merged by position, into this piece's rings. With joints,
// fragments near one go to the side table instead.
void AddFragments(std::vector<std::unique_ptr<FragmentLines>>& inputs,
                  const std::vector<size_t>& file_of, const TextFragmentOptions& options,
                  const TextReach& reach, const TextJoints* joints, TextPiece* piece) {
  std::unique_ptr<ChromosomeRing> ring;
  std::string chrom, error;
  bool have = false;
  int32_t previous = INT32_MIN;
  const std::vector<int32_t>* js = nullptr;
  std::set<std::string> seen;
  auto later = [&](size_t a, size_t b) {
    const int32_t sa = inputs[a]->fragment().start, sb = inputs[b]->fragment().start;
    return sa > sb || (sa == sb && a > b);
  };
  std::vector<size_t> heap;
  for (size_t i = 0; i < inputs.size(); ++i)
    if (inputs[i]->Next()) heap.push_back(i);
  std::make_heap(heap.begin(), heap.end(), later);
  while (!heap.empty()) {
    std::pop_heap(heap.begin(), heap.end(), later);
    const size_t i = heap.back();
    heap.pop_back();
    const TextFragment f = inputs[i]->fragment();
    if (!have || inputs[i]->chrom() != chrom) {
      if (ring && !ring->Finish(&error)) throw std::runtime_error(error);
      ring.reset();
      chrom = inputs[i]->chrom();
      have = true;
      if (!seen.insert(chrom).second) {
        piece->result = BamStreamResult::unsorted;
        return;
      }
      piece->order.push_back({chrom, f.start, f.start});
      js = nullptr;
      if (joints) {
        auto it = joints->find(chrom);
        if (it != joints->end()) js = &it->second;
      }
    } else if (f.start < previous) {
      piece->result = BamStreamResult::unsorted;
      return;
    }
    previous = f.start;
    piece->order.back().last = f.start;
    const int64_t length = int64_t(f.end) - f.start;
    piece->parsed += f.raw;
    piece->bases += length * f.raw;
    auto& total = piece->totals[file_of[i]];
    total.count += f.raw;
    total.bases += length * f.raw;
    bool edge = false;
    if (js) {
      auto bound = std::lower_bound(js->begin(), js->end(), int64_t(f.start) - reach.guard,
                                    [](int32_t a, int64_t b) { return int64_t(a) < b; });
      edge = bound != js->end() && int64_t(*bound) <= int64_t(f.end) + reach.guard;
    }
    if (edge) {
      piece->side[chrom][{f.start, f.end}] += f.weight;
      ++piece->edges;
    } else {
      if (!ring)
        ring.reset(new ChromosomeRing(&piece->tracks, &piece->tracks.chroms[chrom], options.cap,
                                      options.windows, false));
      Fragment g;
      g.start = f.start;
      g.end = f.end;
      g.count = f.weight;
      if (!ring->Add(f.start, g, &error, f.weight)) throw std::runtime_error(chrom + ": " + error);
    }
    if (inputs[i]->Next()) {
      heap.push_back(i);
      std::push_heap(heap.begin(), heap.end(), later);
    }
  }
  if (ring && !ring->Finish(&error)) throw std::runtime_error(error);
  for (const auto& input : inputs) piece->lines += input->lines();
}

// Adds every piece's side table with the cap across all pieces and builds the
// correction curves. The pieces hold no fragment near a joint, so nothing is
// clamped.
void AddTextCorrections(const std::map<std::string, std::map<Pair, int64_t>>& edges,
                        const TextFragmentOptions& options, BamStreamTracks* out) {
  for (const auto& e : edges) {
    auto& chrom = out->chroms[e.first];
    std::map<int32_t, std::pair<int64_t, int64_t>> endpoints;
    for (const auto& pair : e.second) {
      const int64_t n = options.cap > 0 ? std::min<int64_t>(pair.second, options.cap) : pair.second;
      out->stats.fragments_retained += n;
      out->retained_bp += int64_t(pair.first.second - pair.first.first) * n;
      endpoints[pair.first.first].first += n;
      endpoints[pair.first.second].second += n;
    }
    std::unique_ptr<BamChromRuns> correction(new BamChromRuns());
    LiveConsumers consumers(options.windows, correction.get(), true, false);
    for (const auto& row : endpoints) {
      if (row.second.first > INT32_MAX || row.second.second > INT32_MAX)
        throw std::runtime_error("text fragment endpoint count exceeds signed 32 bits");
      consumers.Add({row.first, int32_t(row.second.first), int32_t(row.second.second)});
    }
    consumers.Finish(out);
    if (!chrom.fields) chrom.fields = correction->fields;
    chrom.pieces.emplace_back(std::move(correction));
  }
}

// Runs read(i) for every piece, largest first, on up to `threads` readers.
template <typename Read>
int RunTextPieces(int threads, const std::vector<int64_t>& weight, std::vector<TextPiece>* pieces,
                  Read read) {
  std::vector<size_t> order(pieces->size());
  std::iota(order.begin(), order.end(), size_t(0));
  std::stable_sort(order.begin(), order.end(),
                   [&](size_t a, size_t b) { return weight[a] > weight[b]; });
  const int readers =
      int(std::max<size_t>(1, std::min<size_t>(size_t(std::max(1, threads)), order.size())));
  std::atomic<size_t> next(0);
  std::vector<std::thread> pool;
  for (int r = 0; r < readers; ++r)
    pool.emplace_back([&] {
      for (size_t j; (j = next.fetch_add(1)) < order.size();) {
        auto& piece = (*pieces)[order[j]];
        try {
          read(order[j], &piece);
        } catch (const std::exception& e) {
          piece.result = BamStreamResult::error;
          piece.error = e.what();
        }
        if (piece.result != BamStreamResult::ok) next.store(order.size());
      }
    });
  for (auto& t : pool) t.join();
  return readers;
}

}  // namespace

BamStreamResult StreamTextFragments(const std::vector<std::string>& paths,
                                    const TextFragmentOptions& options, BamStreamTracks* out,
                                    std::vector<BamFragmentTotals>* totals,
                                    TextFragmentStats* text, std::string* error) {
  const BamInputRecorder record(paths, out);
  try {
    if (paths.empty() || options.threads < 1 || options.cap == 0 || options.cap < -1)
      throw std::runtime_error("invalid text fragment parameters");
    const TextReach reach(options.windows);
    std::vector<std::unique_ptr<TextFile>> files;
    for (const auto& path : paths) {
      files.emplace_back(new TextFile(path));
      if (paths.size() > 1 && files.back()->kind() == TextFile::kStream)
        throw std::runtime_error(path + ": several files of a role need uncompressed or "
                                        "bgzip-compressed text (not gzip or standard input)");
    }
    std::vector<TextPiece> pieces;
    // One parser per piece, so counts and examples need no lock.
    std::vector<std::vector<std::unique_ptr<TextFragmentParser>>> parsers;
    // Cuts of a probe do not count its malformed lines: the pieces do.
    TextFragmentStats ignored;
    int readers = 1;
    if (paths.size() == 1) {
      TextFile& file = *files[0];
      TextFragmentParser probe(options, &ignored, paths[0]);
      std::vector<TextCut> cuts(1, TextCut{0, std::string(), -1});
      if (options.threads > 1 && file.kind() != TextFile::kStream) {
        const int64_t want = 3 * int64_t(options.threads);
        for (int64_t k = 1; k < want; ++k) {
          TextCut cut;
          if (file.CutAt(file.size() / want * k, probe, &cut) && cut.offset > cuts.back().offset)
            cuts.push_back(cut);
        }
      }
      TextJoints joints;
      for (size_t i = 1; i < cuts.size(); ++i) joints[cuts[i].chrom].push_back(cuts[i].pos);
      for (const auto& j : joints)
        if (!std::is_sorted(j.second.begin(), j.second.end())) return BamStreamResult::unsorted;
      pieces.resize(cuts.size());
      parsers.resize(cuts.size());
      std::vector<int64_t> weight;
      for (size_t i = 0; i < cuts.size(); ++i)
        weight.push_back(file.BytesAt(i + 1 < cuts.size() ? cuts[i + 1].offset : -1) -
                         file.BytesAt(cuts[i].offset));
      readers = RunTextPieces(options.threads, weight, &pieces, [&](size_t i, TextPiece* piece) {
        piece->totals.resize(1);
        parsers[i].emplace_back(new TextFragmentParser(options, &piece->stats, paths[0]));
        std::vector<std::unique_ptr<FragmentLines>> inputs;
        inputs.emplace_back(new FragmentLines(
            file.Lines(cuts[i].offset, i + 1 < cuts.size() ? cuts[i + 1].offset : -1,
                       cuts.size() > 1 ? 1 : options.threads),
            *parsers[i].back()));
        AddFragments(inputs, {0}, options, reach, cuts.size() > 1 ? &joints : nullptr, piece);
      });
    } else {
      // One task per chromosome of the pooled files, merged by position. Each
      // file's chromosomes are located by bisection, so nothing is read twice.
      struct Segment {
        size_t file;
        int64_t begin, end;
      };
      std::map<std::string, std::vector<Segment>> segments;
      for (size_t i = 0; i < files.size(); ++i) {
        std::vector<TextCut> starts;
        TextFragmentParser probe(options, &ignored, paths[i]);
        if (!files[i]->ChromosomeStarts(probe, &starts))
          throw std::runtime_error(paths[i] + ": chromosomes could not be located");
        for (size_t k = 0; k < starts.size(); ++k) {
          auto& list = segments[starts[k].chrom];
          if (!list.empty() && list.back().file == i) {
            *error = paths[i] + ": lines of " + starts[k].chrom + " are not contiguous";
            return BamStreamResult::unsorted;
          }
          list.push_back({i, k ? starts[k].offset : 0,
                          k + 1 < starts.size() ? starts[k + 1].offset : -1});
        }
      }
      std::vector<std::string> names;
      std::vector<int64_t> weight;
      for (const auto& s : segments) {
        names.push_back(s.first);
        int64_t bytes = 0;
        for (const auto& seg : s.second)
          bytes += files[seg.file]->BytesAt(seg.end) - files[seg.file]->BytesAt(seg.begin);
        weight.push_back(bytes);
      }
      pieces.resize(names.size());
      parsers.resize(names.size());
      readers = RunTextPieces(options.threads, weight, &pieces, [&](size_t t, TextPiece* piece) {
        piece->totals.resize(paths.size());
        std::vector<std::unique_ptr<FragmentLines>> inputs;
        std::vector<size_t> file_of;
        for (const auto& seg : segments.at(names[t])) {
          parsers[t].emplace_back(new TextFragmentParser(options, &piece->stats, paths[seg.file]));
          inputs.emplace_back(new FragmentLines(files[seg.file]->Lines(seg.begin, seg.end, 1),
                                                *parsers[t].back()));
          file_of.push_back(seg.file);
        }
        AddFragments(inputs, file_of, options, reach, nullptr, piece);
      });
    }
    for (const auto& piece : pieces)
      if (piece.result == BamStreamResult::error) {
        *error = piece.error;
        return piece.result;
      }
    std::set<std::string> seen;
    std::string active;
    int64_t previous = INT64_MIN;
    for (const auto& piece : pieces) {
      if (piece.result == BamStreamResult::unsorted) return piece.result;
      for (const auto& r : piece.order) {
        if (seen.empty() || r.chrom != active) {
          if (!seen.insert(r.chrom).second) return BamStreamResult::unsorted;
          active = r.chrom;
          previous = INT64_MIN;
        }
        if (r.first < previous) return BamStreamResult::unsorted;
        previous = r.last;
      }
    }
    *out = BamStreamTracks();
    *text = TextFragmentStats();
    totals->assign(paths.size(), BamFragmentTotals());
    text->readers = readers;
    text->pieces = pieces.size();
    std::map<std::string, std::map<Pair, int64_t>> edges;
    for (auto& piece : pieces) {
      text->malformed += piece.stats.malformed;
      for (const auto& x : piece.stats.examples)
        if (text->examples.size() < 5) text->examples.push_back(x);
      out->stats.records_read += piece.lines;
      out->stats.fragments_parsed += piece.parsed;
      out->stats.fragment_bp_parsed += piece.bases;
      out->stats.rows_parsed += piece.stats.rows;
      out->stats.row_bp_parsed += piece.stats.row_bases;
      for (size_t f = 0; f < piece.totals.size(); ++f) {
        (*totals)[f].count += piece.totals[f].count;
        (*totals)[f].bases += piece.totals[f].bases;
      }
      out->stats.fragments_retained += piece.tracks.stats.fragments_retained;
      out->retained_bp += piece.tracks.retained_bp;
      out->late_pairs += piece.tracks.late_pairs;
      out->long_pairs += piece.tracks.long_pairs;
      out->joint_pairs += piece.edges;
      for (const auto& c : piece.side)
        for (const auto& e : c.second) edges[c.first][e.first] += e.second;
      for (auto& c : piece.tracks.chroms) {
        auto it = out->chroms.find(c.first);
        if (it == out->chroms.end())
          out->chroms.emplace(c.first, std::move(c.second));
        else
          it->second.pieces.emplace_back(new BamChromRuns(std::move(c.second)));
      }
      piece = TextPiece();
    }
    AddTextCorrections(edges, options, out);
    out->stats.records_skipped = text->malformed;
    // FRAG counts are capped by the count options, not removed as duplicates.
    out->stats.duplicates_removed =
        options.frag ? 0 : out->stats.fragments_parsed - out->stats.fragments_retained;
    error->clear();
    return BamStreamResult::ok;
  } catch (const std::exception& e) {
    *error = e.what();
    return BamStreamResult::error;
  }
}
}  // namespace peaks
}  // namespace chromap
