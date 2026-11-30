#include "rapidmacs/bampe_stream.h"
#include "pooled_bam_input.h"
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
  const uint64_t magnitude_minus_one = change < 0 ? uint64_t(-(change + 1)) : uint64_t(change - 1);
  const uint8_t tag = uint8_t((std::min<uint64_t>(gap, 15) << 4) |
                              (std::min<uint64_t>(magnitude_minus_one, 7) << 1) |
                              unsigned(change < 0));
  bytes.Put(tag);
  if (gap >= 15) bytes.Varint(gap - 15);
  if (magnitude_minus_one >= 7) bytes.Varint(magnitude_minus_one - 7);
  encoded_pos = pos;
  ++changes;
}
BamDepthCurve::Cursor::Cursor(const BamDepthCurve& c)
    : reader_(c.bytes), left_(c.changes), pos_(c.first) {}

namespace {
using Pair = std::pair<int32_t, int32_t>;
constexpr int kWait = 4096, kSlots = 2 * kWait, kMask = kSlots - 1;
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
  LiveConsumers(const BamWindowParams& pr, BamChromRuns* chrom, bool side, bool threaded)
      : threaded_(threaded) {
    auto* curves = side ? chrom->corrections : chrom->curves;
    const int32_t hi = chrom->reference_length > 0 ? chrom->reference_length : INT32_MAX;
    auto window = [&](int w, int right, int32_t low, int32_t high) {
      workers_[n_].Init(&curves[n_], w / 2, right, low, high);
      ++n_;
    };
    if (pr.control) {
      if (pr.d) {
        window(pr.d, pr.d / 2, 0, hi);
        if (pr.slocal) window(pr.slocal, pr.slocal / 2, 0, hi);
        if (pr.llocal > pr.slocal) window(pr.llocal, pr.llocal / 2, 0, hi);
      }
    } else {
      workers_[0].Init(&curves[0], -1, 0, 0, hi);
      ++n_;
      if (pr.treatment_local) {
        window(pr.llocal, pr.llocal - pr.llocal / 2, INT32_MIN, INT32_MAX);
        if (pr.summit_parity && pr.llocal % 2) window(pr.llocal, pr.llocal / 2, 0, INT32_MAX);
      }
    }
    chrom->fields = n_;
    if (!pr.control && pr.bin_width) {
      workers_[n_++].Binned(&curves[3], pr.bin_width, pr.extension);
    }
    for (size_t i = 0; i < n_; ++i) workers_[i].Limit(pr.piece_lo, pr.piece_hi);
    if (threaded_) worker_ = std::thread([this] { Consume(); });
  }
  ~LiveConsumers() {
    if (worker_.joinable()) {
      {
        std::lock_guard<std::mutex> lock(mutex_);
        stop_ = true;
      }
      ready_.notify_one();
      worker_.join();
    }
  }
  void Add(EndpointCounts row) {
    if (!n_) return;
    if (threaded_ && !used_) {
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
    if (threaded_) {
      std::unique_lock<std::mutex> lock(mutex_);
      space_.wait(lock, [&] { return failure_ || consumed_ == published_; });
      if (failure_) std::rethrow_exception(failure_);
    }
    for (size_t i = 0; i < n_; ++i) workers_[i].Finish();
    stats->released_coordinates += rows_;
    if (threaded_) stats->queued_bytes += rows_ * sizeof(EndpointCounts);
    stats->producer_wait_ns += blocked_;
    stats->consumer_idle_ns += idle_;
  }

 private:
  static constexpr size_t kBlock = 1024;
  struct Block {
    EndpointCounts rows[kBlock];
    size_t n;
  };
  void Apply(const Block& b) {
    for (size_t j = 0; j < n_; ++j)
      for (size_t i = 0; i < b.n; ++i) workers_[j].Add(b.rows[i]);
  }
  void Publish() {
    auto& b = blocks_[published_ % blocks_.size()];
    b.n = used_;
    rows_ += used_;
    used_ = 0;
    if (!threaded_) {
      Apply(b);
      ++published_;
      return;
    }
    {
      std::lock_guard<std::mutex> lock(mutex_);
      ++published_;
    }
    ready_.notify_one();
  }
  void Consume() {
    std::unique_lock<std::mutex> lock(mutex_);
    for (;;) {
      if (consumed_ == published_ && !stop_) {
        const auto start = std::chrono::steady_clock::now();
        ready_.wait(lock, [&] { return consumed_ < published_ || stop_; });
        idle_ += Elapsed(start);
      }
      if (stop_) return;
      const auto& b = blocks_[consumed_ % blocks_.size()];
      lock.unlock();
      try {
        Apply(b);
      } catch (...) {
        lock.lock();
        failure_ = std::current_exception();
        space_.notify_one();
        return;
      }
      lock.lock();
      ++consumed_;
      space_.notify_one();
    }
  }
  static uint64_t Elapsed(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() -
                                                                start)
        .count();
  }
  uint64_t rows_ = 0, blocked_ = 0;
  std::atomic<uint64_t> idle_{0};
  const bool threaded_;
  LiveCurve workers_[4];
  size_t n_ = 0, used_ = 0, published_ = 0, consumed_ = 0;
  std::array<Block, 4> blocks_;
  bool stop_ = false;
  std::exception_ptr failure_;
  std::mutex mutex_;
  std::condition_variable ready_, space_;
  std::thread worker_;
};

class ChromosomeRing {
 public:
  ChromosomeRing(BamStreamTracks* output, BamChromRuns* chrom, int cap,
                 const BamWindowParams& params, bool threaded)
      : output_(output),
        chrom_(chrom),
        cap_(cap),
        params_(params),
        consumers_(params, chrom, false, threaded) {}
  void AddEdgeCopy(const Fragment& f, int32_t weight = 1) {
    side_[f.start].first += weight;
    side_[f.end].second += weight;
  }
  bool Add(int32_t pos, const Fragment& f, std::string* error, int32_t weight = 1) {
    Drain(std::max(0, pos - kWait));
    const bool long_pair = f.end - f.start >= kWait;
    const bool outside = f.start < frontier_ || int64_t(f.end) - frontier_ >= kSlots;
    if (long_pair)
      ++output_->long_pairs;
    else if (outside)
      ++output_->late_pairs;
    if (cap_ > 0) {
      int32_t* count;
      if (long_pair)
        count = &long_caps_[{f.start, f.end}];
      else {
        const int index = f.start & kMask;
        auto& identity = identities_[index];
        // Retain the most recent exact pair identities at each ring index
        // even after its endpoint counters have been released.
        if (identity.start > f.start) {
          *error = "cannot apply duplicate cap " + std::to_string(cap_) + " exactly: read POS " +
                   std::to_string(int64_t(pos) + 1) + ", fragment [" + std::to_string(f.start) +
                   "," + std::to_string(f.end) + ") is behind retained pair history";
          return false;
        }
        if (identity.start != f.start) {
          if (identity.multiple) overflow_.erase(index);
          identity.start = f.start;
          identity.end = f.end;
          identity.count = 0;
          identity.multiple = false;
        }
        if (identity.end == f.end)
          count = &identity.count;
        else {
          identity.multiple = true;
          count = &overflow_[index][f.end];
        }
      }
      if (*count == cap_) return true;
      ++*count;
    }
    if (long_pair || outside) {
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
  struct Identity {
    int32_t start = -1, end = 0, count = 0;
    bool multiple = false;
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
  std::array<Identity, kSlots> identities_;
  std::array<uint64_t, kSlots / 64> occupied_{};
  std::unordered_map<int32_t, std::map<int32_t, int32_t>> overflow_;
  int64_t frontier_ = 0;
  std::map<Pair, int32_t> long_caps_;
  std::map<int32_t, std::pair<int64_t, int64_t>> side_;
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

void MergeBamPiece(PooledInputs& sources, const PooledReferences& refs,
                   const std::vector<BamIndex>& indexes, int task, int cap,
                   const BamWindowParams& params, bool threaded, PooledWorker& worker) {
  auto later = [&](size_t i, size_t j) {
    const auto &a = *sources[i], &b = *sources[j];
    return std::tie(a.rank, a.position, i) > std::tie(b.rank, b.position, j);
  };
  std::priority_queue<size_t, std::vector<size_t>, decltype(later)> pending(later);
  auto& out = worker.tracks;
  for (size_t i = 0; i < sources.size(); ++i) {
    if (!indexes.empty() && !sources[i]->Select(indexes[i].get(), task < 0 ? nullptr : &refs.names[task]))
      continue;
    if (sources[i]->Advance(out.stats)) pending.push(i);
  }
  std::unique_ptr<ChromosomeRing> ring;
  int active = -1;
  std::string error;
  while (!pending.empty()) {
    const size_t i = pending.top();
    pending.pop();
    auto& input = *sources[i];
    if (active != input.rank) {
      if (ring && !ring->Finish(&error)) throw std::runtime_error(error);
      active = input.rank;
      auto& chrom = out.chroms[refs.names[active]];
      chrom.reference_length = refs.lengths[active];
      ring.reset(new ChromosomeRing(&out, &chrom, cap, params, threaded));
    }
    ++worker.totals[i].count;
    worker.totals[i].bases += input.fragment.end - input.fragment.start;
    if (!ring->Add(input.position, input.fragment, &error))
      throw std::runtime_error(input.path + " (" + refs.names[active] + "): " + error);
    if (input.Advance(out.stats)) pending.push(i);
  }
  if (ring && !ring->Finish(&error)) throw std::runtime_error(error);
}

}  // namespace

bool StreamPooledBamTracks(const std::vector<std::string>& paths, int threads, int cap,
                           const BamWindowParams& params, BamStreamTracks* output,
                           std::vector<BamFragmentTotals>* totals, std::string* error) {
  try {
    if (paths.empty() || threads < 1 || cap == 0 || cap < -1)
      throw std::runtime_error("invalid pooled BAM reader parameters");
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
    std::vector<int> tasks(refs.names.size());
    std::iota(tasks.begin(), tasks.end(), 0);
    // Schedule the longest chromosomes early. Only reference metadata is ordered.
    std::stable_sort(tasks.begin(), tasks.end(),
                     [&](int a, int b) { return refs.lengths[a] > refs.lengths[b]; });
    tasks.push_back(-1);  // Count unplaced records in indexed files as skipped.
    const int n = indexed ? std::min<size_t>(threads, tasks.size()) : 1;
    std::vector<PooledWorker> workers(n);
    std::atomic<size_t> next(0);
    BamReaderPool local_pool;
    htsThreadPool inflate = {};
    if (!indexed && threads >= 3) {
      auto& pool = params.pool ? *params.pool : local_pool;
      inflate.pool = pool.Workers(threads - 2);
      inflate.qsize = std::max(2, threads - 2);
    }
#pragma omp parallel num_threads(n)
    {
      // All exceptions must leave the OpenMP region through the caller.
      auto& worker = workers[omp_get_thread_num()];
      try {
        auto sources = omp_get_thread_num() == 0 ? std::move(initial) : OpenPool(paths, params.reader_command);
        refs.SetRanks(sources);
        worker.totals.resize(paths.size());
        if (indexed) {
          for (size_t j; (j = next.fetch_add(1)) < tasks.size();)
            MergeBamPiece(sources, refs, indexes, tasks[j], cap, params, false, worker);
        } else {
          for (auto& input : sources) input->UseStream(inflate.pool ? &inflate : nullptr);
          MergeBamPiece(sources, refs, indexes, -1, cap, params, threads >= 2, worker);
        }
        for (auto& input : sources) input->Finish();
      } catch (const std::exception& e) {
        worker.error = e.what();
        next.store(tasks.size());
      }
    }
    BamStreamTracks out;
    std::vector<BamFragmentTotals> file_totals(paths.size());
    for (auto& worker : workers) {
      if (!worker.error.empty()) throw std::runtime_error(worker.error);
      if (worker.totals.empty()) continue;  // Runtime may limit the OpenMP team.
      for (size_t i = 0; i < paths.size(); ++i) {
        file_totals[i].count += worker.totals[i].count;
        file_totals[i].bases += worker.totals[i].bases;
      }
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
            paths.size(), params.control ? "control" : "treatment",
            indexed ? "indexed chromosome" : "coordinate stream",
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
  BamWindowParams windows;
  windows.treatment_local = !params.no_lambda;
  windows.summit_parity = params.byte_parity_summits;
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
  windows.summit_parity = params.byte_parity_summits;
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
        const auto status = macs3::internal::ParseFragmentLine(line.s.s, line.s.l, &rec, &reason);
        if (status == macs3::internal::LineStatus::kSkip) continue;
        if (status == macs3::internal::LineStatus::kError) throw std::runtime_error(reason);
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
  if (!ReadFragmentPieces(path, threads, params, cuts, &table, &tracks, error)) return false;
  *out = std::move(tracks);
  return true;
}

bool CountUnsortedBam(const std::string& path, int threads, int cap, const BamWindowParams& params,
                      BamStreamTracks* out, std::string* error) {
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
}  // namespace peaks
}  // namespace chromap
