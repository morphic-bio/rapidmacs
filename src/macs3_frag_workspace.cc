#include "rapidmacs/macs3_frag_workspace.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <queue>
#include <tuple>
#include <type_traits>
#include "bam_depth_runs.h"
#include "macs3_control_scales.h"

#include <htslib/khash.h>
#include <omp.h>

#include "chrom_order.h"
#include "rapidmacs/bampe_stream.h"
#include "rapidmacs/macs3_pos_array.h"
#include "rapidmacs/peak_io.h"

namespace chromap {
namespace peaks {

namespace {

float Quantize5Float(double x) {
  // Fast path: pileup depths are exact integers; "%.5f" then strtof returns
  // the correctly rounded float of that integer, i.e. the plain cast.
  if (!std::signbit(x) && x < 1.6e7 &&
      x == static_cast<double>(static_cast<int32_t>(x))) {
    return static_cast<float>(x);
  }
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.5f", x);
  return std::strtof(buf, nullptr);
}

double Round5Score(double x) {
  return std::round(x * 1e5) / 1e5;
}

int32_t EffectiveFragWeight(int32_t raw_count, int32_t max_count,
                            bool macs3_uint8_counts) {
  int64_t w = raw_count;
  if (max_count > 0) {
    w = std::min<int64_t>(w, max_count);
  }
  if (w <= 0) {
    return 0;
  }
  if (!macs3_uint8_counts) {
    if (w > std::numeric_limits<int32_t>::max()) {
      return std::numeric_limits<int32_t>::max();
    }
    return static_cast<int32_t>(w);
  }
  const auto u = static_cast<uint8_t>(static_cast<unsigned int>(w));
  return static_cast<int32_t>(u);
}

int32_t RowCountForMacsTotals(int32_t raw_count, int32_t max_count,
                              bool macs3_uint8_counts) {
  int64_t t = raw_count;
  if (max_count > 0) {
    t = std::min<int64_t>(t, max_count);
  }
  if (t <= 0) {
    return 0;
  }
  if (macs3_uint8_counts) {
    return static_cast<int32_t>(static_cast<uint8_t>(static_cast<unsigned int>(t)));
  }
  if (t > std::numeric_limits<int32_t>::max()) {
    return std::numeric_limits<int32_t>::max();
  }
  return static_cast<int32_t>(t);
}

void ReleaseEvents(std::vector<Macs3FragEvent>* ev) {
  std::vector<Macs3FragEvent>().swap(*ev);
}

int NormalizeThreads(int requested, size_t n_tasks) {
  if (requested < 1 || n_tasks <= 1) {
    return 1;
  }
  const size_t rt = static_cast<size_t>(requested);
  return static_cast<int>(std::min(rt, n_tasks));
}

bool CoalesceEventPositions(std::vector<Macs3FragEvent>* ev) {
  if (ev->empty()) {
    return true;
  }
  std::sort(ev->begin(), ev->end(),
            [](const Macs3FragEvent& a, const Macs3FragEvent& b) {
              if (a.pos != b.pos) {
                return a.pos < b.pos;
              }
              return a.delta < b.delta;
            });
  size_t wri = 0;
  for (size_t i = 0; i < ev->size(); ++i) {
    if (wri > 0 && ev->at(i).pos == ev->at(wri - 1).pos) {
      const int64_t delta = static_cast<int64_t>(ev->at(wri - 1).delta) +
                            static_cast<int64_t>(ev->at(i).delta);
      if (delta < std::numeric_limits<int32_t>::min() ||
          delta > std::numeric_limits<int32_t>::max()) {
        return false;
      }
      ev->at(wri - 1).delta = static_cast<int32_t>(delta);
    } else {
      ev->at(wri++) = ev->at(i);
    }
  }
  ev->resize(wri);
  return true;
}

void TrackFromEvents(const std::vector<Macs3FragEvent>& ev, Macs3BdgTrack* out) {
  out->p.clear();
  out->v.clear();
  if (ev.empty()) {
    return;
  }
  double z = 0.0;
  double pre_z = -1.0e4;
  int32_t s = 0;
  out->p.reserve(ev.size());
  out->v.reserve(ev.size());
  for (const auto& e : ev) {
    const int32_t pos = e.pos;
    const double v = static_cast<double>(e.delta);
    if (pos != s) {
      if (z == pre_z && !out->p.empty()) {
        out->p.back() = pos;
      } else {
        out->p.push_back(pos);
        out->v.push_back(Quantize5Float(z));
        pre_z = z;
      }
    }
    z += v;
    s = pos;
  }
}

struct LocalBdgRun {
  LocalBdgRun() = default;
  LocalBdgRun(int32_t e, float v) : end(e), value(v) {}

  int32_t end;
  float value;
};

static_assert(sizeof(LocalBdgRun) == 8,
              "controlled-lambda run must remain one 64-bit word");

struct LocalBdgTrack {
  std::vector<LocalBdgRun> runs;
};

bool EnvValueIsOne(const char* name) {
  const char* value = std::getenv(name);
  return value != nullptr && std::strcmp(value, "1") == 0;
}

// Sorted ends of start-sorted fragments without a comparison sort. Walking the
// fragments in start order, an end is held in a position-indexed ring until the
// start pointer passes it (every later end is larger than the current start,
// so nothing can still arrive behind it), then released in ascending order.
// Ends of fragments longer than the ring's reach go to a side list that is
// sorted and merged at the end. Same positions and total weights as
// std::sort of the ends, one entry per fragment (the track builders need the
// starts and ends arrays to have equal length). Fragments with the same end
// share a ring slot, which keeps their count and total weight; the entries
// written for that slot are weight 1 each except the last, which carries the
// rest, and consumers only ever sum the weights at one position.
class EndRing {
 public:
  static constexpr int32_t kReach = 4096;
  static constexpr int32_t kRing = 8192;
  static constexpr int32_t kMask = kRing - 1;

  EndRing() : cnt_(kRing, 0), num_(kRing, 0) { std::memset(bits_, 0, sizeof(bits_)); }

  // Appends to *ends every ring end <= start, ascending, then holds `end`.
  void Add(int32_t start, int32_t end, int32_t weight,
           std::vector<WeightedEndpoint>* ends) {
    Release(static_cast<int64_t>(start) + 1, ends);
    if (static_cast<int64_t>(end) - start > kReach) {
      side_.push_back(WeightedEndpoint(end, weight));
      return;
    }
    const int32_t b = end & kMask;
    cnt_[b] += weight;
    ++num_[b];
    bits_[b >> 6] |= 1ULL << (b & 63);
    ++pending_;
  }

  // True if a slot's weight did not fit the entries (caller must sort).
  bool overflow() const { return overflow_; }

  // Releases everything and merges the side list in.
  void Finish(std::vector<WeightedEndpoint>* ends) {
    if (pending_ > 0) Release(frontier_ + kRing, ends);
    if (!side_.empty()) {
      std::sort(side_.begin(), side_.end(),
                [](const WeightedEndpoint& a, const WeightedEndpoint& b) {
                  return a.pos < b.pos;
                });
      std::vector<WeightedEndpoint> merged(ends->size() + side_.size());
      std::merge(ends->begin(), ends->end(), side_.begin(), side_.end(),
                 merged.begin(),
                 [](const WeightedEndpoint& a, const WeightedEndpoint& b) {
                   return a.pos < b.pos;
                 });
      ends->swap(merged);
    }
  }

 private:
  void Release(int64_t target, std::vector<WeightedEndpoint>* ends) {
    if (!started_) {
      frontier_ = target - 1;
      started_ = true;
    }
    if (target <= frontier_) return;
    if (pending_ > 0) {
      const int64_t hi = std::min<int64_t>(target, frontier_ + kRing);
      for (int64_t x = frontier_; x < hi;) {
        const int32_t b = static_cast<int32_t>(x & kMask);
        const uint64_t v = bits_[b >> 6] >> (b & 63);
        if (v == 0) {
          x += 64 - (b & 63);
          continue;
        }
        x += __builtin_ctzll(v);
        if (x >= hi) break;
        const int32_t c = static_cast<int32_t>(x & kMask);
        bits_[c >> 6] &= ~(1ULL << (c & 63));
        const int64_t w = cnt_[c];
        const uint32_t m = num_[c];
        cnt_[c] = 0;
        num_[c] = 0;
        --pending_;
        const int64_t rest = w - (static_cast<int64_t>(m) - 1);
        if (rest > std::numeric_limits<int32_t>::max()) overflow_ = true;
        for (uint32_t k = 1; k < m; ++k) {
          ends->push_back(WeightedEndpoint(static_cast<int32_t>(x), 1));
        }
        ends->push_back(WeightedEndpoint(static_cast<int32_t>(x),
                                         static_cast<int32_t>(rest)));
        ++x;
      }
    }
    frontier_ = target;
  }

  std::vector<int64_t> cnt_;
  std::vector<uint32_t> num_;
  uint64_t bits_[kRing / 64];
  std::vector<WeightedEndpoint> side_;
  int64_t frontier_ = 0;
  size_t pending_ = 0;
  bool overflow_ = false;
  bool started_ = false;
};

void BuildSortedControlEndpoints(const ChromFragments& ch, int32_t max_count,
                                 bool macs3_uint8_counts,
                                 std::vector<WeightedEndpoint>* starts,
                                 std::vector<WeightedEndpoint>* ends,
                                 bool sort_ends = true,
                                 double* end_sort_seconds = nullptr) {
  starts->clear();
  ends->clear();
  starts->reserve(ch.frags.size());
  ends->reserve(ch.frags.size());
  for (const Fragment& f : ch.frags) {
    const int32_t w =
        EffectiveFragWeight(f.count, max_count, macs3_uint8_counts);
    if (w <= 0) continue;
    starts->push_back(WeightedEndpoint{f.start, w});
    ends->push_back(WeightedEndpoint{f.end, w});
  }
  const auto by_pos = [](const WeightedEndpoint& a,
                         const WeightedEndpoint& b) {
    return a.pos < b.pos;
  };
  // Fragment inputs are contractually sorted by (start, end). Retain a
  // defensive fallback for programmatic callers that construct the vectors
  // themselves, while avoiding an unnecessary N log N start-coordinate sort
  // for the BAMPE/BEDPE readers.
  const bool starts_were_sorted =
      std::is_sorted(starts->begin(), starts->end(), by_pos);
  if (!starts_were_sorted) {
    if (sort_ends) {
      std::sort(starts->begin(), starts->end(), by_pos);
    } else {
      // The lazy sweep needs each start to remain paired with its fragment's
      // unsorted end. This branch is only a defensive fallback: file-backed
      // inputs are contractually start-sorted.
      std::vector<std::pair<WeightedEndpoint, WeightedEndpoint>> paired;
      paired.reserve(starts->size());
      for (size_t i = 0; i < starts->size(); ++i) {
        paired.push_back(std::make_pair(starts->at(i), ends->at(i)));
      }
      std::sort(
          paired.begin(), paired.end(),
          [&](const std::pair<WeightedEndpoint, WeightedEndpoint>& a,
              const std::pair<WeightedEndpoint, WeightedEndpoint>& b) {
            return by_pos(a.first, b.first);
          });
      for (size_t i = 0; i < paired.size(); ++i) {
        starts->at(i) = paired[i].first;
        ends->at(i) = paired[i].second;
      }
    }
  }
  if (sort_ends && starts_were_sorted && !EnvValueIsOne("RAPIDMACS_SORT_ENDS")) {
    const auto t0 = std::chrono::steady_clock::now();
    // `ends` currently holds the ends in start order, with the same weights.
    std::vector<WeightedEndpoint> in;
    in.swap(*ends);
    ends->reserve(in.size());
    EndRing ring;
    for (size_t i = 0; i < in.size(); ++i) {
      ring.Add((*starts)[i].pos, in[i].pos, in[i].weight, ends);
    }
    ring.Finish(ends);
    if (ring.overflow()) {
      ends->swap(in);  // `in` still holds the ends in start order
      std::sort(ends->begin(), ends->end(), by_pos);
    }
    if (end_sort_seconds != nullptr) {
      *end_sort_seconds = std::chrono::duration<double>(
                              std::chrono::steady_clock::now() - t0).count();
    }
  } else if (sort_ends) {
    if (end_sort_seconds == nullptr) {
      std::sort(ends->begin(), ends->end(), by_pos);
    } else {
      const auto t0 = std::chrono::steady_clock::now();
      std::sort(ends->begin(), ends->end(), by_pos);
      const auto t1 = std::chrono::steady_clock::now();
      *end_sort_seconds = std::chrono::duration<double>(t1 - t0).count();
    }
  } else if (end_sort_seconds != nullptr) {
    *end_sort_seconds = 0.0;
  }
}

void TrackFromSortedSpanEndpoints(
    const std::vector<WeightedEndpoint>& starts,
    const std::vector<WeightedEndpoint>& ends, Macs3BdgTrack* out) {
  out->p.clear();
  out->v.clear();
  if (starts.empty() || starts.size() != ends.size()) return;

  size_t is = 0;
  size_t ie = 0;
  const size_t n = starts.size();
  out->p.reserve(n * 2);
  double z = 0.0;
  double pre_z = -1.0e4;
  int32_t previous_pos = 0;
  while (is < n || ie < n) {
    int32_t pos = std::numeric_limits<int32_t>::max();
    if (is < n) pos = std::min(pos, starts[is].pos);
    if (ie < n) pos = std::min(pos, ends[ie].pos);
    if (pos != previous_pos) {
      if (z == pre_z && !out->p.empty()) {
        out->p.back() = pos;
      } else {
        out->p.push_back(pos);
        out->v.push_back(Quantize5Float(z));
        pre_z = z;
      }
    }
    int64_t delta = 0;
    while (is < n && starts[is].pos == pos) delta += starts[is++].weight;
    while (ie < n && ends[ie].pos == pos) delta -= ends[ie++].weight;
    z += static_cast<double>(delta);
    previous_pos = pos;
  }
}

// Treatment-only MACS3 local lambda: merge the four monotone endpoint-event
// streams directly.  The streaming heap path used the same unclamped event
// coordinates, so keeping negative left-window coordinates here preserves
// its exact track alignment semantics.
void TrackFromSortedEndpointWindowsUnclamped(
    const std::vector<WeightedEndpoint>& starts,
    const std::vector<WeightedEndpoint>& ends, int32_t window_bp,
    bool fragment_windows, Macs3BdgTrack* out) {
  out->p.clear();
  out->v.clear();
  if (window_bp < 1 || starts.empty() || starts.size() != ends.size()) return;

  const int32_t half = window_bp / 2;
  const int32_t right_shift = fragment_windows ? window_bp - half : half;
  size_t ss = 0, se = 0, es = 0, ee = 0;
  const size_t n = starts.size();
  auto source_pos = [&](int source, size_t index) {
    const std::vector<WeightedEndpoint>& src = source < 2 ? starts : ends;
    const int32_t shift = (source == 0 || source == 2) ? -half : right_shift;
    return static_cast<int32_t>(static_cast<int64_t>(src[index].pos) + shift);
  };
  out->p.reserve(n * 4);
  double z = 0.0;
  double pre_z = -1.0e4;
  int32_t previous_pos = 0;
  while (ss < n || se < n || es < n || ee < n) {
    int32_t pos = std::numeric_limits<int32_t>::max();
    if (ss < n) pos = std::min(pos, source_pos(0, ss));
    if (se < n) pos = std::min(pos, source_pos(1, se));
    if (es < n) pos = std::min(pos, source_pos(2, es));
    if (ee < n) pos = std::min(pos, source_pos(3, ee));
    if (pos != previous_pos) {
      if (z == pre_z && !out->p.empty()) {
        out->p.back() = pos;
      } else {
        out->p.push_back(pos);
        out->v.push_back(Quantize5Float(z));
        pre_z = z;
      }
    }
    int64_t delta = 0;
    while (ss < n && source_pos(0, ss) == pos) delta += starts[ss++].weight;
    while (se < n && source_pos(1, se) == pos) delta -= starts[se++].weight;
    while (es < n && source_pos(2, es) == pos) delta += ends[es++].weight;
    while (ee < n && source_pos(3, ee) == pos) delta -= ends[ee++].weight;
    z += static_cast<double>(delta);
    previous_pos = pos;
  }
}

bool TrackFromSortedEndpointWindows(
    const std::vector<WeightedEndpoint>& starts,
    const std::vector<WeightedEndpoint>& ends, int32_t reference_length,
    int32_t window_bp, float scale, float baseline, LocalBdgTrack* out) {
  out->runs.clear();
  if (window_bp < 1 || starts.empty() || starts.size() != ends.size()) {
    return false;
  }
  const int32_t half = window_bp / 2;
  auto clamp = [&](int64_t p) {
    if (p < 0) return static_cast<int32_t>(0);
    if (reference_length > 0 && p > reference_length) {
      return reference_length;
    }
    if (p > std::numeric_limits<int32_t>::max()) {
      return std::numeric_limits<int32_t>::max();
    }
    return static_cast<int32_t>(p);
  };

  // Each source is already sorted, and adding a constant plus clamping is
  // monotone. Merge the four event streams directly instead of materializing
  // and comparison-sorting 4*N (position, delta) records for every window.
  size_t ss = 0, se = 0, es = 0, ee = 0;
  const size_t n = starts.size();
  auto source_pos = [&](int source, size_t index) {
    const std::vector<WeightedEndpoint>& src =
        source < 2 ? starts : ends;
    const int64_t shift = (source == 0 || source == 2) ? -half : half;
    return clamp(static_cast<int64_t>(src[index].pos) + shift);
  };
  out->runs.reserve(n * 4);
  double z = 0.0;
  double pre_z = -1.0e4;
  int32_t previous_pos = 0;
  while (ss < n || se < n || es < n || ee < n) {
    int32_t pos = std::numeric_limits<int32_t>::max();
    if (ss < n) pos = std::min(pos, source_pos(0, ss));
    if (se < n) pos = std::min(pos, source_pos(1, se));
    if (es < n) pos = std::min(pos, source_pos(2, es));
    if (ee < n) pos = std::min(pos, source_pos(3, ee));

    if (pos != previous_pos) {
      if (z == pre_z && !out->runs.empty()) {
        out->runs.back().end = pos;
      } else {
        out->runs.push_back(LocalBdgRun(pos, Quantize5Float(z)));
        pre_z = z;
      }
    }

    int64_t delta = 0;
    while (ss < n && source_pos(0, ss) == pos) {
      delta += starts[ss++].weight;
    }
    while (se < n && source_pos(1, se) == pos) {
      delta -= starts[se++].weight;
    }
    while (es < n && source_pos(2, es) == pos) {
      delta += ends[es++].weight;
    }
    while (ee < n && source_pos(3, ee) == pos) {
      delta -= ends[ee++].weight;
    }
    if (delta < std::numeric_limits<int32_t>::min() ||
        delta > std::numeric_limits<int32_t>::max()) {
      return false;
    }
    z += static_cast<double>(delta);
    previous_pos = pos;
  }

  for (LocalBdgRun& run : out->runs) {
    const float scaled = static_cast<float>(run.value * scale);
    run.value = std::max(scaled, baseline);
  }
  return true;
}

struct LazyWindowEnd {
  LazyWindowEnd() : open(0), close(0), weight(0) {}
  LazyWindowEnd(int32_t o, int32_t c, int32_t w)
      : open(o), close(c), weight(w) {}

  int32_t open;
  int32_t close;
  int32_t weight;
};

struct LazyWindowEndGreater {
  bool operator()(const LazyWindowEnd& a, const LazyWindowEnd& b) const {
    if (a.open != b.open) return a.open > b.open;
    return a.close > b.close;
  }
};

// One controlled local-window sweep. Fragment starts arrive monotonically;
// only their not-yet-opened end windows require a heap. Start-window closes
// are monotone in input order, and end-window closes become monotone as their
// opens leave the heap, so flat cursor queues suffice for those two streams.
class LazyControlWindowSweep {
 public:
  LazyControlWindowSweep()
      : reference_length_(0),
        half_(0),
        scale_(0.f),
        baseline_(0.f),
        out_(nullptr),
        z_(0.0),
        pre_z_(-1.0e4),
        previous_pos_(0),
        have_pending_start_open_(false),
        pending_start_open_pos_(0),
        pending_start_open_delta_(0),
        max_heap_depth_(0),
        ok_(true) {}

  bool Init(int32_t reference_length, int32_t window_bp, float scale,
            float baseline, size_t n, LocalBdgTrack* out) {
    if (window_bp < 1 || out == nullptr) return false;
    reference_length_ = reference_length;
    half_ = window_bp / 2;
    scale_ = scale;
    baseline_ = baseline;
    out_ = out;
    out_->runs.clear();
    out_->runs.reserve(n * 4);
    start_closes_.clear();
    end_closes_.clear();
    z_ = 0.0;
    pre_z_ = -1.0e4;
    previous_pos_ = 0;
    have_pending_start_open_ = false;
    pending_start_open_pos_ = 0;
    pending_start_open_delta_ = 0;
    max_heap_depth_ = 0;
    ok_ = true;
    EndHeap empty;
    end_heap_.swap(empty);
    return true;
  }

  void AddFragment(const WeightedEndpoint& start,
                   const WeightedEndpoint& end) {
    if (!ok_) return;
    const int32_t open = Clamp(static_cast<int64_t>(start.pos) - half_);
    if (!have_pending_start_open_ || open != pending_start_open_pos_) {
      FlushPendingStartOpen();
      DrainBefore(open);
      have_pending_start_open_ = true;
      pending_start_open_pos_ = open;
      pending_start_open_delta_ = 0;
    }
    pending_start_open_delta_ += start.weight;

    const int32_t start_close =
        Clamp(static_cast<int64_t>(start.pos) + half_);
    start_closes_.push_back(WeightedEndpoint(start_close, start.weight));

    const int32_t end_open = Clamp(static_cast<int64_t>(end.pos) - half_);
    const int32_t end_close = Clamp(static_cast<int64_t>(end.pos) + half_);
    end_heap_.push(LazyWindowEnd(end_open, end_close, end.weight));
    max_heap_depth_ = std::max(max_heap_depth_, end_heap_.size());
  }

  bool Finish() {
    FlushPendingStartOpen();
    while (ok_ && HasPending()) {
      const int32_t pos = NextPendingPosition();
      ProcessPosition(pos, 0);
    }
    if (!ok_) return false;
    for (LocalBdgRun& run : out_->runs) {
      const float scaled = static_cast<float>(run.value * scale_);
      run.value = std::max(scaled, baseline_);
    }
    return true;
  }

  size_t max_heap_depth() const { return max_heap_depth_; }

 private:
  using EndHeap = std::priority_queue<LazyWindowEnd,
                                      std::vector<LazyWindowEnd>,
                                      LazyWindowEndGreater>;

  int32_t Clamp(int64_t p) const {
    if (p < 0) return 0;
    if (reference_length_ > 0 && p > reference_length_) {
      return reference_length_;
    }
    if (p > std::numeric_limits<int32_t>::max()) {
      return std::numeric_limits<int32_t>::max();
    }
    return static_cast<int32_t>(p);
  }

  int32_t NextPendingPosition() const {
    int32_t pos = std::numeric_limits<int32_t>::max();
    if (!start_closes_.empty()) pos = std::min(pos, start_closes_.front().pos);
    if (!end_heap_.empty()) pos = std::min(pos, end_heap_.top().open);
    if (!end_closes_.empty()) pos = std::min(pos, end_closes_.front().pos);
    return pos;
  }

  bool HasPending() const {
    return !start_closes_.empty() || !end_heap_.empty() ||
           !end_closes_.empty();
  }

  void EmitClose(int32_t pos) {
    if (z_ == pre_z_ && !out_->runs.empty()) {
      out_->runs.back().end = pos;
    } else {
      out_->runs.push_back(LocalBdgRun(pos, Quantize5Float(z_)));
      pre_z_ = z_;
    }
  }

  void ProcessPosition(int32_t pos, int64_t direct_delta) {
    if (!ok_) return;
    if (pos != previous_pos_) EmitClose(pos);

    int64_t delta = direct_delta;
    while (!start_closes_.empty() && start_closes_.front().pos == pos) {
      delta -= start_closes_.front().weight;
      start_closes_.pop_front();
    }
    while (!end_heap_.empty() && end_heap_.top().open == pos) {
      const LazyWindowEnd e = end_heap_.top();
      end_heap_.pop();
      delta += e.weight;
      end_closes_.push_back(WeightedEndpoint(e.close, e.weight));
    }
    while (!end_closes_.empty() && end_closes_.front().pos == pos) {
      delta -= end_closes_.front().weight;
      end_closes_.pop_front();
    }
    if (delta < std::numeric_limits<int32_t>::min() ||
        delta > std::numeric_limits<int32_t>::max()) {
      ok_ = false;
      return;
    }
    z_ += static_cast<double>(delta);
    previous_pos_ = pos;
  }

  void FlushPendingStartOpen() {
    if (!have_pending_start_open_ || !ok_) return;
    ProcessPosition(pending_start_open_pos_, pending_start_open_delta_);
    have_pending_start_open_ = false;
    pending_start_open_delta_ = 0;
  }

  void DrainBefore(int32_t target) {
    while (ok_ && HasPending()) {
      const int32_t pos = NextPendingPosition();
      if (pos >= target) break;
      ProcessPosition(pos, 0);
    }
  }

  int32_t reference_length_;
  int32_t half_;
  float scale_;
  float baseline_;
  LocalBdgTrack* out_;
  std::deque<WeightedEndpoint> start_closes_;
  std::deque<WeightedEndpoint> end_closes_;
  EndHeap end_heap_;
  double z_;
  double pre_z_;
  int32_t previous_pos_;
  bool have_pending_start_open_;
  int32_t pending_start_open_pos_;
  int64_t pending_start_open_delta_;
  size_t max_heap_depth_;
  bool ok_;
};

// Advance up to three controlled windows during one pass over the aligned
// start/end arrays. Each window retains its own pending-end heap.
bool TrackFromLazyEndpointWindowsShared(
    const std::vector<WeightedEndpoint>& starts,
    const std::vector<WeightedEndpoint>& ends, int32_t reference_length,
    const int32_t* window_bp, const float* scale, float baseline,
    LocalBdgTrack* const* outputs, size_t window_count,
    size_t* max_heap_depths) {
  if (starts.empty() || starts.size() != ends.size() || window_count < 1 ||
      window_count > 3) {
    return false;
  }
  std::array<LazyControlWindowSweep, 3> sweeps;
  for (size_t w = 0; w < window_count; ++w) {
    if (!sweeps[w].Init(reference_length, window_bp[w], scale[w], baseline,
                        starts.size(), outputs[w])) {
      return false;
    }
  }
  for (size_t i = 0; i < starts.size(); ++i) {
    for (size_t w = 0; w < window_count; ++w) {
      sweeps[w].AddFragment(starts[i], ends[i]);
    }
  }
  bool ok = true;
  for (size_t w = 0; w < window_count; ++w) {
    ok = sweeps[w].Finish() && ok;
    if (max_heap_depths != nullptr) {
      max_heap_depths[w] = sweeps[w].max_heap_depth();
    }
  }
  return ok;
}

// MACS3.Signal.Pileup.over_two_pv_array(..., func="max"). It deliberately
// stops when either track ends and retains every input breakpoint; the latter
// is required for byte-identical tied-summit splitting.
void MaxOverTwoPvArrays(const LocalBdgTrack& a, const LocalBdgTrack& b,
                        LocalBdgTrack* out) {
  out->runs.clear();
  size_t ia = 0;
  size_t ib = 0;
  out->runs.reserve(a.runs.size() + b.runs.size());
  while (ia < a.runs.size() && ib < b.runs.size()) {
    const float value = std::max(a.runs[ia].value, b.runs[ib].value);
    if (a.runs[ia].end < b.runs[ib].end) {
      out->runs.push_back(LocalBdgRun(a.runs[ia++].end, value));
    } else if (a.runs[ia].end > b.runs[ib].end) {
      out->runs.push_back(LocalBdgRun(b.runs[ib++].end, value));
    } else {
      out->runs.push_back(LocalBdgRun(a.runs[ia].end, value));
      ++ia;
      ++ib;
    }
  }
}

void MaxOverThreePvArrays(const LocalBdgTrack& a, const LocalBdgTrack& b,
                          const LocalBdgTrack& c, LocalBdgTrack* out) {
  out->runs.clear();
  size_t ia = 0, ib = 0, ic = 0;
  out->runs.reserve(a.runs.size() + b.runs.size() + c.runs.size());
  while (ia < a.runs.size() && ib < b.runs.size() && ic < c.runs.size()) {
    const float value = std::max(
        a.runs[ia].value,
        std::max(b.runs[ib].value, c.runs[ic].value));
    const int32_t next = std::min(
        a.runs[ia].end, std::min(b.runs[ib].end, c.runs[ic].end));
    out->runs.push_back(LocalBdgRun(next, value));
    if (a.runs[ia].end == next) ++ia;
    if (b.runs[ib].end == next) ++ib;
    if (c.runs[ic].end == next) ++ic;
  }
}

// The window tracks of controlled calling are all built from one sorted list
// of weighted control endpoints (every fragment start and every fragment end;
// "u" below). A window of `window_bp` turns each endpoint at p into +w at
// clamp(p - half) and -w at clamp(p + half), half = window_bp / 2, so the
// event stream of a window is u shifted down merged with u shifted up. Both
// shifted copies are already sorted (shifting and clamping are monotone).
void MergeSortedEndpoints(const std::vector<WeightedEndpoint>& starts,
                          const std::vector<WeightedEndpoint>& ends,
                          std::vector<WeightedEndpoint>* u) {
  u->resize(starts.size() + ends.size());
  std::merge(starts.begin(), starts.end(), ends.begin(), ends.end(), u->begin(),
             [](const WeightedEndpoint& a, const WeightedEndpoint& b) {
               return a.pos < b.pos;
             });
}

// Produces, one at a time, exactly the runs that TrackFromSortedEndpointWindows
// would store for the same window (same coalescing of equal depths, same
// clamping, same Quantize5Float, then the same `scale`/`baseline`), without
// materializing the track. A run is released once the following depth differs.
class WindowRunStream {
 public:
  WindowRunStream(const std::vector<WeightedEndpoint>& u, int32_t window_bp,
                  int32_t reference_length, float scale, float baseline, bool exact = false)
      : WindowRunStream(u.data(), u.size(), window_bp, reference_length, scale, baseline, exact) {}
  WindowRunStream(const WeightedEndpoint* u, size_t n, int32_t window_bp,
                  int32_t reference_length, float scale, float baseline, bool exact = false)
      : u_(u),
        n_(n),
        left_(window_bp / 2),
        right_(exact ? window_bp - window_bp / 2 : window_bp / 2),
        ref_(reference_length),
        scale_(scale),
        baseline_(baseline),
        join_equal_(exact) {
    a_pos_ = n_ > 0 ? Clamp(static_cast<int64_t>(u_[0].pos) - left_) : kEnd;
    b_pos_ = n_ > 0 ? Clamp(static_cast<int64_t>(u_[0].pos) + right_) : kEnd;
  }

  bool failed() const { return failed_; }

  // Appends up to `cap` runs (and one more when the track ends) to out[] and
  // returns how many it wrote; 0 means the track is exhausted (or failed).
  // Produces exactly the sequence that repeated Next() calls would, but takes
  // one endpoint at a time with selects instead of branches, because which of
  // the two shifted copies supplies the next event is close to random.
  size_t NextBlock(LocalBdgRun* out, size_t cap) {
    if (done_ || failed_) return 0;
    size_t k = 0;
    const size_t n = n_;
    const size_t last = n - 1;
    while (k < cap && (a_pos_ != kEnd || b_pos_ != kEnd)) {
      const bool take_a = a_pos_ <= b_pos_;
      const int32_t pos = take_a ? a_pos_ : b_pos_;
      const size_t ic = take_a ? ia_ : ib_;
      const int32_t w = u_[ic].weight;
      const int64_t ev = take_a ? w : -static_cast<int64_t>(w);
      const size_t nx = ic + 1;
      const int64_t cand_raw = static_cast<int64_t>(u_[nx < n ? nx : last].pos) +
                               (take_a ? -left_ : right_);
      const int32_t cand = nx < n ? Clamp(cand_raw) : kEnd;
      ia_ += take_a ? 1 : 0;
      ib_ += take_a ? 0 : 1;
      a_pos_ = take_a ? cand : a_pos_;
      b_pos_ = take_a ? b_pos_ : cand;
      if (pos != previous_pos_) {
        // Close the previous position group, then open this one.
        if (gd_ < std::numeric_limits<int32_t>::min() ||
            gd_ > std::numeric_limits<int32_t>::max()) {
          failed_ = true;
          return 0;
        }
        z_ += static_cast<double>(gd_);
        gd_ = 0;
        if (have_cur_ && SameRun()) {
          cur_.end = pos;
        } else {
          if (have_cur_) out[k++] = Scale(cur_);
          cur_ = LocalBdgRun(pos, Quantize5Float(z_));
          have_cur_ = true;
          pre_z_ = z_;
        }
        previous_pos_ = pos;
      }
      gd_ += ev;
    }
    if (a_pos_ == kEnd && b_pos_ == kEnd) {
      if (gd_ < std::numeric_limits<int32_t>::min() ||
          gd_ > std::numeric_limits<int32_t>::max()) {
        failed_ = true;
        return 0;
      }
      if (have_cur_) {
        out[k++] = Scale(cur_);
        have_cur_ = false;
      }
      done_ = true;
    }
    return k;
  }

  // Stores the next run in *out; false when the track is exhausted (or failed).
  bool Next(LocalBdgRun* out) {
    bool released = false;
    LocalBdgRun finished;
    while ((ia_ < n_ || ib_ < n_) && !released) {
      const int32_t pos = a_pos_ < b_pos_ ? a_pos_ : b_pos_;
      if (pos != previous_pos_) {
        if (have_cur_ && SameRun()) {
          cur_.end = pos;
        } else {
          if (have_cur_) {
            finished = cur_;
            released = true;
          }
          cur_ = LocalBdgRun(pos, Quantize5Float(z_));
          have_cur_ = true;
          pre_z_ = z_;
        }
      }
      int64_t delta = 0;
      while (a_pos_ == pos && ia_ < n_) {
        delta += u_[ia_].weight;
        ++ia_;
        a_pos_ = ia_ < n_ ? Clamp(static_cast<int64_t>(u_[ia_].pos) - left_) : kEnd;
      }
      while (b_pos_ == pos && ib_ < n_) {
        delta -= u_[ib_].weight;
        ++ib_;
        b_pos_ = ib_ < n_ ? Clamp(static_cast<int64_t>(u_[ib_].pos) + right_) : kEnd;
      }
      if (delta < std::numeric_limits<int32_t>::min() ||
          delta > std::numeric_limits<int32_t>::max()) {
        failed_ = true;
        return false;
      }
      z_ += static_cast<double>(delta);
      previous_pos_ = pos;
    }
    if (released) {
      *out = Scale(finished);
      return true;
    }
    if (have_cur_) {
      have_cur_ = false;
      *out = Scale(cur_);
      return true;
    }
    return false;
  }

 private:
  static constexpr int32_t kEnd = std::numeric_limits<int32_t>::max();

  int32_t Clamp(int64_t p) const {
    const int64_t hi = ref_ > 0 ? static_cast<int64_t>(ref_)
                                : static_cast<int64_t>(
                                      std::numeric_limits<int32_t>::max());
    p = p < 0 ? 0 : p;
    p = p > hi ? hi : p;
    return static_cast<int32_t>(p);
  }
  LocalBdgRun Scale(const LocalBdgRun& r) const {
    const float scaled = static_cast<float>(r.value * scale_);
    return LocalBdgRun(r.end, std::max(scaled, baseline_));
  }
  // MACS3's PETrackI windows join points of equal depth. Its FRAG windows
  // (3.1.0 _pileup_sorted_weighted_as_list) join points whose scaled value,
  // raised to the genome background, is equal.
  bool SameRun() const {
    return z_ == pre_z_ ||
           (join_equal_ && Scale(LocalBdgRun(0, Quantize5Float(z_))).value ==
                               Scale(LocalBdgRun(0, Quantize5Float(pre_z_))).value);
  }

  const WeightedEndpoint* u_;
  size_t n_;
  int32_t left_, right_;
  int32_t ref_;
  float scale_;
  float baseline_;
  bool join_equal_;
  size_t ia_ = 0, ib_ = 0;
  int32_t a_pos_ = kEnd, b_pos_ = kEnd;
  double z_ = 0.0;
  double pre_z_ = -1.0e4;
  int32_t previous_pos_ = 0;
  bool have_cur_ = false;
  LocalBdgRun cur_;
  bool failed_ = false;
  bool done_ = false;
  int64_t gd_ = 0;
};

// Streaming MaxOverTwoPvArrays/MaxOverThreePvArrays over 1-3 window streams:
// emits every breakpoint of every input with the maximum current value and
// stops as soon as any input is exhausted. (With one stream it passes the
// track through.)
class MaxRunSource {
 public:
  MaxRunSource(WindowRunStream* const* streams, int k, size_t size_hint)
      : k_(k), size_hint_(size_hint) {
    for (int j = 0; j < k_; ++j) {
      streams_[j] = streams[j];
      if (!streams_[j]->Next(&run_[j])) valid_ = false;
    }
    if (valid_) Compute();
  }
  bool Valid() const { return valid_; }
  const LocalBdgRun& Cur() const { return cur_; }
  void Advance() {
    const int32_t next = cur_.end;
    for (int j = 0; j < k_; ++j) {
      if (run_[j].end == next && !streams_[j]->Next(&run_[j])) valid_ = false;
    }
    if (valid_) Compute();
  }
  size_t SizeHint() const { return size_hint_; }

 private:
  void Compute() {
    float value = run_[0].value;
    int32_t end = run_[0].end;
    if (k_ == 2) {
      value = std::max(run_[0].value, run_[1].value);
      end = std::min(run_[0].end, run_[1].end);
    } else if (k_ == 3) {
      value = std::max(run_[0].value, std::max(run_[1].value, run_[2].value));
      end = std::min(run_[0].end, std::min(run_[1].end, run_[2].end));
    }
    cur_ = LocalBdgRun(end, value);
  }

  int k_;
  size_t size_hint_;
  bool valid_ = true;
  WindowRunStream* streams_[3];
  LocalBdgRun run_[3];
  LocalBdgRun cur_;
};

// Durations for one chromosome. The maximum timer excludes nested window
// refills. Measurements are taken per block, never per endpoint or run.
struct ControlBlockProfile {
  using Clock = std::chrono::steady_clock;
  static double SecondsSince(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
  }
  double WindowSeconds() const {
    return window_sec[0] + window_sec[1] + window_sec[2];
  }
  double window_sec[3] = {};
  size_t window_runs[3] = {};
  double max_sec = 0.0;
  size_t max_runs = 0;
};

// One scratch area per worker for the duration of the chromosome loop.
struct alignas(64) ControlWindowScratch {
  static constexpr size_t kBlock = 256;
  static constexpr size_t kChunk = 4 * kBlock;

  // NextBlock can emit one additional run when it closes the final interval.
  std::array<LocalBdgRun, kBlock + 1> windows[3];
  std::array<LocalBdgRun, kBlock> maximum;
  std::array<int32_t, kChunk + 1> ends;
  std::array<float, kChunk + 1> values;
};

// Every read is bounded by the number of entries emitted into that buffer.
static_assert(std::is_trivially_default_constructible<ControlWindowScratch>::value,
              "worker scratch should need no initialization");
static_assert(sizeof(ControlWindowScratch) == 64 * ControlWindowScratch::kBlock + 64,
              "worker scratch size includes cache-line padding");

// The same sequence as MaxRunSource, produced a block at a time. Each stream
// is drained into a small buffer, and the maximum/minimum over the K current
// runs is taken with selects and index arithmetic, because which stream
// advances next is close to random and a branch there mispredicts about once
// per run.
template <int K, typename Stream = WindowRunStream>
class BlockMaxSource {
 public:
  BlockMaxSource(Stream* const* streams, size_t size_hint, ControlBlockProfile* profile,
                 ControlWindowScratch& scratch)
      : size_hint_(size_hint), profile_(profile), scratch_(scratch) {
    for (int j = 0; j < K; ++j) {
      streams_[j] = streams[j];
      if (!Refill(j)) {
        ended_ = true;
      }
    }
    if (!ended_) Generate();
  }
  bool Valid() const { return i_ < m_; }
  const LocalBdgRun& Cur() const { return scratch_.maximum[i_]; }
  void Advance() {
    if (++i_ >= m_ && !ended_) Generate();
  }
  // Advance(), taking 0 or 1 steps without a branch on the amount.
  void AdvanceBy(size_t a) {
    i_ += a;
    if (i_ >= m_ && !ended_) Generate();
  }
  size_t SizeHint() const { return size_hint_; }

 private:
  static constexpr size_t kBlock = ControlWindowScratch::kBlock;

  bool Refill(int j) {
    ControlBlockProfile::Clock::time_point start;
    if (profile_) start = ControlBlockProfile::Clock::now();
    size_[j] = streams_[j]->NextBlock(scratch_.windows[j].data(), kBlock);
    if (profile_) {
      profile_->window_sec[j] += ControlBlockProfile::SecondsSince(start);
      profile_->window_runs[j] += size_[j];
    }
    idx_[j] = 0;
    return size_[j] > 0;
  }

  void Generate() {
    if (!profile_) return GenerateBlock();
    const auto start = ControlBlockProfile::Clock::now();
    const double previous_window_sec = profile_->WindowSeconds();
    GenerateBlock();
    profile_->max_sec += ControlBlockProfile::SecondsSince(start) -
                         (profile_->WindowSeconds() - previous_window_sec);
    profile_->max_runs += m_;
  }

  void GenerateBlock() {
    m_ = 0;
    i_ = 0;
    while (m_ < kBlock) {
      size_t steps = kBlock - m_;
      for (int j = 0; j < K; ++j) {
        const size_t rem = size_[j] - idx_[j];
        steps = rem < steps ? rem : steps;
      }
      const LocalBdgRun* r[K];
      for (int j = 0; j < K; ++j) r[j] = scratch_.windows[j].data();
      size_t idx[K];
      for (int j = 0; j < K; ++j) idx[j] = idx_[j];
      for (size_t s = 0; s < steps; ++s) {
        int32_t end = r[0][idx[0]].end;
        float value = r[0][idx[0]].value;
        for (int j = 1; j < K; ++j) {
          const int32_t e = r[j][idx[j]].end;
          const float v = r[j][idx[j]].value;
          end = e < end ? e : end;
          value = v > value ? v : value;
        }
        scratch_.maximum[m_++] = LocalBdgRun(end, value);
        for (int j = 0; j < K; ++j) idx[j] += (r[j][idx[j]].end == end) ? 1 : 0;
      }
      for (int j = 0; j < K; ++j) idx_[j] = idx[j];
      for (int j = 0; j < K; ++j) {
        if (idx_[j] == size_[j] && !Refill(j)) ended_ = true;
      }
      if (ended_) break;
    }
  }

  size_t size_hint_;
  ControlBlockProfile* profile_;
  ControlWindowScratch& scratch_;
  bool ended_ = false;
  Stream* streams_[K];
  size_t size_[K] = {};
  size_t idx_[K] = {};
  size_t m_ = 0, i_ = 0;
};

// Sequential view over a materialized control track (see RunSource below).
class VectorRunSource {
 public:
  explicit VectorRunSource(const LocalBdgTrack& t) : runs_(t.runs), i_(0) {}
  bool Valid() const { return i_ < runs_.size(); }
  const LocalBdgRun& Cur() const { return runs_[i_]; }
  void Advance() { ++i_; }
  size_t SizeHint() const { return runs_.size(); }

 private:
  const std::vector<LocalBdgRun>& runs_;
  size_t i_;
};

// Controlled calling keeps the large, short-lived control tracks as a single
// array of 8-byte runs. Convert only the final max-control track to the public
// split-vector lambda representation, while building the summit breakpoint
// union in the same coordinate walk. `ctrl` is any RunSource: Valid(), Cur()
// (the current run), Advance(), SizeHint().
template <typename RunSource, typename Positions>
void BuildLambdaTrackFromTreatAndControlRuns(
    const std::vector<int32_t>& t_p, RunSource* ctrl_source,
    Macs3BdgTrack* out, Positions* merged_positions) {
  RunSource& ctrl = *ctrl_source;
  out->p.clear();
  out->v.clear();
  if (merged_positions != nullptr) {
    merged_positions->clear();
    merged_positions->reserve(t_p.size() + ctrl.SizeHint());
  }
  if (t_p.empty() || !ctrl.Valid()) {
    return;
  }

  size_t it = 0;
  bool have_prev = false;
  int32_t prev_p = 0;
  float prev_v = 0.f;
  out->p.reserve(t_p.size() + ctrl.SizeHint());
  out->v.reserve(t_p.size() + ctrl.SizeHint());
  while (it < t_p.size() && ctrl.Valid()) {
    int32_t cur_p = 0;
    const float cur_v = ctrl.Cur().value;
    if (t_p[it] < ctrl.Cur().end) {
      cur_p = t_p[it++];
    } else if (t_p[it] > ctrl.Cur().end) {
      cur_p = ctrl.Cur().end;
      ctrl.Advance();
    } else {
      cur_p = t_p[it++];
      ctrl.Advance();
    }
    if (merged_positions != nullptr &&
        (merged_positions->empty() || merged_positions->back() != cur_p)) {
      merged_positions->push_back(cur_p);
    }
    if (!have_prev) {
      prev_v = cur_v;
      prev_p = cur_p;
      have_prev = true;
      continue;
    }
    if (prev_v != cur_v) {
      out->p.push_back(prev_p);
      out->v.push_back(prev_v);
      prev_v = cur_v;
    }
    prev_p = cur_p;
  }
  if (have_prev) {
    out->p.push_back(prev_p);
    out->v.push_back(prev_v);
  }
  if (merged_positions != nullptr) {
    while (it < t_p.size()) {
      const int32_t p = t_p[it++];
      if (merged_positions->empty() || merged_positions->back() != p) {
        merged_positions->push_back(p);
      }
    }
    while (ctrl.Valid()) {
      const int32_t p = ctrl.Cur().end;
      ctrl.Advance();
      if (merged_positions->empty() || merged_positions->back() != p) {
        merged_positions->push_back(p);
      }
    }
  }
}

// BuildLambdaTrackFromTreatAndControlRuns for a BlockMaxSource: the same
// coordinate walk and the same output, with the three-way comparison, the
// control advance and the "value changed" test done with selects so that the
// walk does not mispredict on every step. Output is staged in small chunks
// and appended in bulk.
template <int K, typename Positions, typename Stream>
void BuildLambdaTrackFromTreatAndBlockControl(const std::vector<int32_t>& t_p,
                                              Stream* const* streams, size_t control_size_hint,
                                              ControlBlockProfile* profile,
                                              ControlWindowScratch& scratch, Macs3BdgTrack* out,
                                              Positions* merged_positions) {
  BlockMaxSource<K, Stream> ctrl(streams, control_size_hint, profile, scratch);
  out->p.clear();
  out->v.clear();
  if (merged_positions != nullptr) {
    merged_positions->clear();
    merged_positions->reserve(t_p.size() + ctrl.SizeHint());
  }
  if (t_p.empty() || !ctrl.Valid()) {
    return;
  }
  out->p.reserve(t_p.size() + ctrl.SizeHint());
  out->v.reserve(t_p.size() + ctrl.SizeHint());

  constexpr size_t kChunk = ControlWindowScratch::kChunk;
  auto& pbuf = scratch.ends;
  auto& vbuf = scratch.values;
  size_t nb = 0;
  size_t it = 0;
  const size_t nt = t_p.size();
  const int32_t* tp = t_p.data();
  bool have_prev = false;
  int32_t prev_p = 0;
  float prev_v = 0.f;
  while (it < nt && ctrl.Valid()) {
    const int32_t tpos = tp[it];
    const int32_t cend = ctrl.Cur().end;
    const float cur_v = ctrl.Cur().value;
    const bool take_t = tpos <= cend;
    const bool take_c = cend <= tpos;
    const int32_t cur_p = take_t ? tpos : cend;
    it += take_t ? 1 : 0;
    ctrl.AdvanceBy(take_c ? 1 : 0);
    if (merged_positions != nullptr &&
        (merged_positions->empty() || merged_positions->back() != cur_p)) {
      merged_positions->push_back(cur_p);
    }
    if (!have_prev) {
      prev_v = cur_v;
      prev_p = cur_p;
      have_prev = true;
      continue;
    }
    pbuf[nb] = prev_p;
    vbuf[nb] = prev_v;
    nb += (prev_v != cur_v) ? 1 : 0;
    prev_v = cur_v;
    prev_p = cur_p;
    if (nb >= kChunk) {
      out->p.insert(out->p.end(), pbuf.begin(), pbuf.begin() + nb);
      out->v.insert(out->v.end(), vbuf.begin(), vbuf.begin() + nb);
      nb = 0;
    }
  }
  if (nb > 0) {
    out->p.insert(out->p.end(), pbuf.begin(), pbuf.begin() + nb);
    out->v.insert(out->v.end(), vbuf.begin(), vbuf.begin() + nb);
  }
  if (have_prev) {
    out->p.push_back(prev_p);
    out->v.push_back(prev_v);
  }
  if (merged_positions != nullptr) {
    while (it < nt) {
      const int32_t p = tp[it++];
      if (merged_positions->empty() || merged_positions->back() != p) {
        merged_positions->push_back(p);
      }
    }
    while (ctrl.Valid()) {
      const int32_t p = ctrl.Cur().end;
      ctrl.Advance();
      if (merged_positions->empty() || merged_positions->back() != p) {
        merged_positions->push_back(p);
      }
    }
  }
}

void BuildLambdaTrackFromTreatAndLocalControl(
    const std::vector<int32_t>& t_p, const LocalBdgTrack& ctrl,
    Macs3BdgTrack* out, std::vector<int32_t>* merged_positions) {
  VectorRunSource source(ctrl);
  BuildLambdaTrackFromTreatAndControlRuns(t_p, &source, out, merged_positions);
}

inline __attribute__((always_inline)) void ScoreRunPush(Macs3BdgTrack* out, int32_t seg_lo, int32_t seg_hi,
                  double val, bool quantize_values, bool* has, int32_t* lo,
                  int32_t* hi, double* last) {
  if (seg_hi <= seg_lo) {
    return;
  }
  if (!*has) {
    *has = true;
    *lo = seg_lo;
    *hi = seg_hi;
    *last = val;
    return;
  }
  const bool same_value = quantize_values
                              ? std::fabs(val - *last) <= 1e-5
                              : static_cast<float>(val) == static_cast<float>(*last);
  if (same_value && seg_lo == *hi) {
    *hi = seg_hi;
    return;
  }
  out->p.push_back(*hi);
  out->v.push_back(quantize_values ? Quantize5Float(*last)
                                   : static_cast<float>(*last));
  *lo = seg_lo;
  *hi = seg_hi;
  *last = val;
}

void ScoreRunFlush(Macs3BdgTrack* out, bool* has, int32_t* lo, int32_t* hi,
                   double* last, bool quantize_values) {
  (void)lo;
  if (!*has) {
    return;
  }
  out->p.push_back(*hi);
  out->v.push_back(quantize_values ? Quantize5Float(*last)
                                   : static_cast<float>(*last));
  *has = false;
}

uint32_t FloatBits(float v) {
  uint32_t out = 0;
  std::memcpy(&out, &v, sizeof(out));
  return out;
}

KHASH_MAP_INIT_INT64(ppois_score_lut, double)

class KhashPpoisScoreLut {
 public:
  explicit KhashPpoisScoreLut(size_t expected_buckets)
      : table_(kh_init(ppois_score_lut)) {
    if (table_ != nullptr && expected_buckets > 0) {
      const size_t capped = std::min<size_t>(
          expected_buckets, std::numeric_limits<khint_t>::max());
      (void)kh_resize(ppois_score_lut, table_, static_cast<khint_t>(capped));
    }
  }

  ~KhashPpoisScoreLut() {
    if (table_ != nullptr) kh_destroy(ppois_score_lut, table_);
  }

  bool Find(uint64_t key, double* value) const {
    if (table_ == nullptr) return false;
    const khint_t it = kh_get(ppois_score_lut, table_, key);
    if (it == kh_end(table_)) return false;
    *value = kh_value(table_, it);
    return true;
  }

  void Insert(uint64_t key, double value) {
    if (table_ == nullptr) return;
    int inserted = 0;
    const khint_t it = kh_put(ppois_score_lut, table_, key, &inserted);
    if (inserted >= 0 && it != kh_end(table_)) kh_value(table_, it) = value;
  }

 private:
  khash_t(ppois_score_lut)* table_ = nullptr;
};

}  // namespace

// Fixed-capacity open-addressing table shared by all threads. A slot holds
// (key + 1) and the score bits XOR kValueMask, both zero while empty, so the
// zero-filled allocation is the empty table. A reader that finds a claimed key
// whose value has not been published yet treats it as a miss and recomputes;
// since the value is a pure function of the key, racing writers store
// identical bits and relaxed atomics suffice.
struct Macs3PpoisScoreCache::Impl {
  struct Slot {
    std::atomic<uint64_t> key;
    std::atomic<uint64_t> val;
  };
  static_assert(sizeof(std::atomic<uint64_t>) == sizeof(uint64_t),
                "slots are zero-filled raw memory");
  static const uint64_t kValueMask = 0x7FF8DEADBEEF1234ull;  // a NaN payload
  static const int kMaxProbe = 32;

  Impl(double pseudocount_in, bool quantize_in, size_t expected)
      : pseudocount(pseudocount_in), quantize(quantize_in) {
    size_t want = std::max<size_t>(expected, 1) * 2;
    bits = 12;
    while (bits < 23 && (static_cast<size_t>(1) << bits) < want) ++bits;
    const size_t n = static_cast<size_t>(1) << bits;
    // calloc: zero pages are mapped lazily, so a small input pays only for
    // the slots it touches.
    slots = static_cast<Slot*>(std::calloc(n, sizeof(Slot)));
    max_used = n / 4 * 3;
  }
  ~Impl() { std::free(slots); }

  size_t Home(uint64_t key) const {
    return static_cast<size_t>((key * 0x9E3779B97F4A7C15ull) >> (64 - bits));
  }
  bool Find(uint64_t key, double* value) const {
    if (slots == nullptr || key == ~0ull) return false;
    const size_t mask = (static_cast<size_t>(1) << bits) - 1;
    size_t i = Home(key);
    for (int probe = 0; probe < kMaxProbe; ++probe, i = (i + 1) & mask) {
      const uint64_t k = slots[i].key.load(std::memory_order_relaxed);
      if (k == 0) return false;
      if (k == key + 1) {
        const uint64_t v = slots[i].val.load(std::memory_order_relaxed);
        if (v == 0) return false;  // claimed, value not yet published
        const uint64_t b = v ^ kValueMask;
        std::memcpy(value, &b, sizeof(b));
        return true;
      }
    }
    return false;
  }
  void Insert(uint64_t key, double value) {
    if (slots == nullptr || key == ~0ull) return;
    uint64_t b;
    std::memcpy(&b, &value, sizeof(b));
    const uint64_t stored = b ^ kValueMask;
    if (stored == 0) return;
    if (used.load(std::memory_order_relaxed) >= max_used) return;
    const size_t mask = (static_cast<size_t>(1) << bits) - 1;
    size_t i = Home(key);
    for (int probe = 0; probe < kMaxProbe; ++probe, i = (i + 1) & mask) {
      uint64_t expected = 0;
      if (slots[i].key.compare_exchange_strong(expected, key + 1,
                                               std::memory_order_relaxed)) {
        used.fetch_add(1, std::memory_order_relaxed);
        slots[i].val.store(stored, std::memory_order_relaxed);
        return;
      }
      if (expected == key + 1) {
        slots[i].val.store(stored, std::memory_order_relaxed);
        return;
      }
    }
  }

  double pseudocount;
  bool quantize;
  unsigned bits = 12;
  Slot* slots = nullptr;
  size_t max_used = 0;
  std::atomic<size_t> used{0};
};

Macs3PpoisScoreCache::Macs3PpoisScoreCache(double pseudocount,
                                           bool quantize_values,
                                           size_t expected_entries)
    : impl_(new Impl(pseudocount, quantize_values, expected_entries)) {}
Macs3PpoisScoreCache::~Macs3PpoisScoreCache() {}
bool Macs3PpoisScoreCache::Find(uint64_t key, double* score) const {
  return impl_->Find(key, score);
}
void Macs3PpoisScoreCache::Insert(uint64_t key, double score) { impl_->Insert(key, score); }
bool Macs3PpoisScoreCache::Full() const {
  return impl_->used.load(std::memory_order_relaxed) >= impl_->max_used;
}

namespace {

// Adapts the shared table to the Find/Insert interface used by the scorer.
class SharedPpoisScoreLut {
 public:
  explicit SharedPpoisScoreLut(Macs3PpoisScoreCache::Impl* impl)
      : impl_(impl) {}
  bool Find(uint64_t key, double* value) const {
    return impl_->Find(key, value);
  }
  void Insert(uint64_t key, double value) { impl_->Insert(key, value); }

 private:
  Macs3PpoisScoreCache::Impl* impl_;
};

// Small direct-mapped L1/L2-resident front cache in front of the khash table.
struct PpoisFrontCache {
  static const size_t kBits = 14;
  uint64_t key[1u << kBits];
  double val[1u << kBits];
  PpoisFrontCache() { Reset(); }
  void Reset() { for (auto& k : key) k = ~0ull; }
  static size_t Slot(uint64_t k) {
    return static_cast<size_t>((k * 0x9E3779B97F4A7C15ull) >> (64 - kBits));
  }
};

struct PpoisCacheStats {
  size_t segments = 0;
  size_t hits = 0;
  size_t misses = 0;
};

template <bool kCollectStats, typename ScoreCache, typename InputTrack>
bool BuildMacs3FragPpoisTrackCached(
    const InputTrack& treat, const InputTrack& lambda,
    double pseudocount, Macs3BdgTrack* out, bool quantize_values,
    ScoreCache* score_cache, PpoisCacheStats* stats,
    PpoisFrontCache* front) {
  if (out == nullptr || score_cache == nullptr ||
      treat.p.size() != treat.v.size() || lambda.p.size() != lambda.v.size()) {
    return false;
  }
  out->p.clear();
  out->v.clear();
  if (treat.p.empty() || lambda.p.empty()) return true;
  const float pseudocount_f = static_cast<float>(pseudocount);
  size_t i1 = 0;
  size_t i2 = 0;
  int32_t prev = 0;
  bool has = false;
  int32_t lo = 0;
  int32_t hi = 0;
  double last = 0.0;
  uint64_t last_key = 0;
  double last_sp = 0.0;
  bool have_last_key = false;
  while (i1 < treat.p.size() && i2 < lambda.p.size()) {
    const int32_t p1 = treat.p[i1];
    const int32_t p2 = lambda.p[i2];
    const int32_t nx = std::min(p1, p2);
    if (nx > prev) {
      const int32_t seg_lo = std::max(prev, static_cast<int32_t>(0));
      const int32_t seg_hi = std::max(nx, static_cast<int32_t>(0));
      if (seg_hi > seg_lo) {
        const uint64_t key =
            (static_cast<uint64_t>(FloatBits(treat.v[i1])) << 32) |
            static_cast<uint64_t>(FloatBits(lambda.v[i2]));
        double sp = 0.0;
        if (have_last_key && key == last_key) {
          sp = last_sp;
          if (kCollectStats) ++stats->hits;
        } else if (front->key[PpoisFrontCache::Slot(key)] == key &&
                   ((sp = front->val[PpoisFrontCache::Slot(key)]), true)) {
          if (kCollectStats) ++stats->hits;
        } else if (!score_cache->Find(key, &sp)) {
          const double raw = Macs3BdgcmpPpoisNegLog10P(
              treat.v[i1], lambda.v[i2], static_cast<double>(pseudocount_f));
          sp = quantize_values ? Round5Score(raw)
                               : static_cast<double>(static_cast<float>(raw));
          score_cache->Insert(key, sp);
          if (kCollectStats) ++stats->misses;
        } else if (kCollectStats) {
          ++stats->hits;
        }
        front->key[PpoisFrontCache::Slot(key)] = key;
        front->val[PpoisFrontCache::Slot(key)] = sp;
        last_key = key;
        last_sp = sp;
        have_last_key = true;
        if (kCollectStats) ++stats->segments;
        ScoreRunPush(out, seg_lo, seg_hi, sp, quantize_values, &has, &lo, &hi,
                     &last);
      }
    }
    if (p1 <= p2) ++i1;
    if (p2 <= p1) ++i2;
    prev = nx;
  }
  ScoreRunFlush(out, &has, &lo, &hi, &last, quantize_values);
  return true;
}

}  // namespace

void BuildLambdaTrackFromTreatAndControl(const std::vector<int32_t>& t_p,
                                         const Macs3BdgTrack& ctrl,
                                         Macs3BdgTrack* out,
                                         bool quantize_values,
                                         std::vector<int32_t>* merged_positions) {
  out->p.clear();
  out->v.clear();
  if (merged_positions != nullptr) {
    merged_positions->clear();
    merged_positions->reserve(t_p.size() + ctrl.p.size());
  }
  if (t_p.empty() || ctrl.p.empty() || ctrl.p.size() != ctrl.v.size()) {
    return;
  }
  size_t it = 0;
  size_t ic = 0;
  bool have_prev = false;
  int32_t prev_p = 0;
  float pre_v = 0.f;
  out->p.reserve(t_p.size() + ctrl.p.size());
  out->v.reserve(t_p.size() + ctrl.p.size());
  while (it < t_p.size() && ic < ctrl.p.size()) {
    int32_t cur_p = 0;
    const float cur_v = ctrl.v[ic];
    if (t_p[it] < ctrl.p[ic]) {
      cur_p = t_p[it];
      ++it;
    } else if (t_p[it] > ctrl.p[ic]) {
      cur_p = ctrl.p[ic];
      ++ic;
    } else {
      cur_p = t_p[it];
      ++it;
      ++ic;
    }
    if (merged_positions != nullptr &&
        (merged_positions->empty() || merged_positions->back() != cur_p)) {
      merged_positions->push_back(cur_p);
    }
    if (!have_prev) {
      pre_v = cur_v;
      prev_p = cur_p;
      have_prev = true;
      continue;
    }
    const bool value_changed = quantize_values
                                   ? std::fabs(static_cast<double>(pre_v) -
                                               static_cast<double>(cur_v)) > 1e-5
                                   : pre_v != cur_v;
    if (value_changed) {
      out->p.push_back(prev_p);
      out->v.push_back(quantize_values ? Quantize5Float(pre_v) : pre_v);
      pre_v = cur_v;
    }
    prev_p = cur_p;
  }
  if (have_prev) {
    out->p.push_back(prev_p);
    out->v.push_back(quantize_values ? Quantize5Float(pre_v) : pre_v);
  }
  if (merged_positions != nullptr) {
    while (it < t_p.size()) {
      const int32_t p = t_p[it++];
      if (merged_positions->empty() || merged_positions->back() != p) {
        merged_positions->push_back(p);
      }
    }
    while (ic < ctrl.p.size()) {
      const int32_t p = ctrl.p[ic++];
      if (merged_positions->empty() || merged_positions->back() != p) {
        merged_positions->push_back(p);
      }
    }
  }
}

namespace {
bool AddFragmentToChromEvents(const Macs3FragWorkspaceParams& params,
                              Macs3FragEventBuffer* evp,
                              std::vector<int32_t>* capture_starts,
                              std::vector<int32_t>* capture_ends,
                              int32_t start, int32_t end, int32_t count,
                              int64_t* total_count, int64_t* total_bp);
}  // namespace

bool BuildMacs3FragWorkspaceFromFragments(
    const std::vector<ChromFragments>& by_chrom,
    const Macs3FragWorkspaceParams& params,
    Macs3FragPeakWorkspace* workspace, int num_threads) {
  if (workspace == nullptr || params.frag_pileup_max_count < 0 ||
      params.effective_genome_size < 1 || params.llocal_bp < 1) {
    return false;
  }
  std::vector<std::string> chrom_names;
  chrom_names.reserve(by_chrom.size());
  for (const ChromFragments& ch : by_chrom) {
    chrom_names.push_back(ch.name);
  }
  if (!InitMacs3FragWorkspace(chrom_names, params, workspace)) {
    return false;
  }
  const size_t n = by_chrom.size();
  std::vector<int64_t> counts(n, 0), bps(n, 0);
  std::vector<char> ok(n, 1);
  const int threads = NormalizeThreads(num_threads, n);
  const std::vector<size_t> order = LargestFirstOrder(
      n, [&](size_t c) { return by_chrom[c].frags.size(); });
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if(threads > 1)
  for (int64_t ii = 0; ii < static_cast<int64_t>(n); ++ii) {
    const size_t i = order[static_cast<size_t>(ii)];
    const ChromFragments& ch = by_chrom[i];
    Macs3FragEventBuffer& ev = workspace->events_by_chrom[i];
    ev.treat_span_events.reserve(ch.frags.size() * 2);
    if (params.build_treatment_local_lambda_events) {
      ev.lambda_end_window_events.reserve(ch.frags.size() * 4);
    }
    std::vector<int32_t>* fs = nullptr;
    std::vector<int32_t>* fe = nullptr;
    if (params.byte_parity_summits && params.capture_raw_pos_array_endpoints) {
      fs = &workspace->pos_array_starts_capture[i];
      fe = &workspace->pos_array_ends_capture[i];
      fs->reserve(ch.frags.size());
      fe->reserve(ch.frags.size());
    }
    for (const Fragment& f : ch.frags) {
      if (f.end <= f.start || f.count <= 0 ||
          !AddFragmentToChromEvents(params, &ev, fs, fe, f.start, f.end,
                                    f.count, &counts[i], &bps[i])) {
        ok[i] = 0;
        break;
      }
    }
  }
  for (size_t i = 0; i < n; ++i) {
    if (!ok[i]) return false;
    workspace->total_fragment_count += counts[i];
    workspace->total_fragment_bp += bps[i];
  }
  // Keep captured endpoints until no-control pos-array finalization. The
  // controlled path disables capture and reuses finalized track breakpoints.
  return true;
}

bool InitMacs3FragWorkspace(const std::vector<std::string>& chrom_names,
                            const Macs3FragWorkspaceParams& params,
                            Macs3FragPeakWorkspace* workspace) {
  if (workspace == nullptr || params.frag_pileup_max_count < 0 ||
      params.effective_genome_size < 1 || params.llocal_bp < 1) {
    return false;
  }
  workspace->params = params;
  workspace->chrom_names = chrom_names;
  workspace->events_by_chrom.clear();
  workspace->treat_tracks.clear();
  workspace->lambda_tracks.clear();
  workspace->ppois_tracks.clear();
  workspace->pos_array_positions.clear();
  workspace->pos_array_starts_capture.clear();
  workspace->pos_array_ends_capture.clear();
  workspace->total_fragment_bp = 0;
  workspace->total_fragment_count = 0;
  workspace->events_by_chrom.resize(chrom_names.size());
  if (params.byte_parity_summits &&
      params.capture_raw_pos_array_endpoints) {
    workspace->pos_array_starts_capture.resize(chrom_names.size());
    workspace->pos_array_ends_capture.resize(chrom_names.size());
  }
  return true;
}

bool EnsureMacs3FragWorkspaceChromCapacity(Macs3FragPeakWorkspace* workspace,
                                           uint32_t chrom_id) {
  if (workspace == nullptr) return false;
  if (chrom_id < workspace->events_by_chrom.size()) return true;
  workspace->events_by_chrom.resize(chrom_id + 1);
  if (workspace->params.byte_parity_summits &&
      workspace->params.capture_raw_pos_array_endpoints) {
    workspace->pos_array_starts_capture.resize(chrom_id + 1);
    workspace->pos_array_ends_capture.resize(chrom_id + 1);
  }
  return true;
}

namespace {

// Appends one fragment's events to one chromosome's buffers. Touches only the
// buffers it is given and the two totals, so distinct chromosomes can be
// filled concurrently with their own totals.
bool AddFragmentToChromEvents(const Macs3FragWorkspaceParams& params,
                              Macs3FragEventBuffer* evp,
                              std::vector<int32_t>* capture_starts,
                              std::vector<int32_t>* capture_ends,
                              int32_t start, int32_t end, int32_t count,
                              int64_t* total_count, int64_t* total_bp) {
  const int32_t w = EffectiveFragWeight(count, params.frag_pileup_max_count,
                                        params.macs3_uint8_counts);
  if (w == 0) {
    return true;
  }
  Macs3FragEventBuffer& ev = *evp;
  ev.treat_span_events.push_back(Macs3FragEvent{start, w});
  ev.treat_span_events.push_back(Macs3FragEvent{end, -w});

  if (params.build_treatment_local_lambda_events) {
    const int32_t half = params.llocal_bp / 2;
    const int32_t width = params.fragment_windows ? params.llocal_bp : 2 * half;
    const int32_t ll = start - half;
    const int32_t rl = ll + width;
    const int32_t lr = end - half;
    const int32_t rr = lr + width;
    ev.lambda_end_window_events.push_back(Macs3FragEvent{ll, w});
    ev.lambda_end_window_events.push_back(Macs3FragEvent{rl, -w});
    ev.lambda_end_window_events.push_back(Macs3FragEvent{lr, w});
    ev.lambda_end_window_events.push_back(Macs3FragEvent{rr, -w});
  }

  // MACS3 caps the count while parsing. Summit endpoints must use the
  // same effective multiplicity as the pileup and background totals.
  if (capture_starts != nullptr) {
    for (int32_t k = 0; k < w; ++k) {
      capture_starts->push_back(start);
      capture_ends->push_back(end);
    }
  }

  const int32_t c = RowCountForMacsTotals(count, params.frag_pileup_max_count,
                                          params.macs3_uint8_counts);
  if (c > 0) {
    *total_count += c;
    *total_bp += static_cast<int64_t>(end - start) * c;
  }
  return true;
}

}  // namespace

bool AddMacs3FragWorkspaceFragment(Macs3FragPeakWorkspace* workspace,
                                   uint32_t chrom_id, int32_t start,
                                   int32_t end, int32_t count) {
  if (workspace == nullptr || chrom_id >= workspace->events_by_chrom.size() ||
      end <= start || count <= 0) {
    return false;
  }
  const Macs3FragWorkspaceParams& params = workspace->params;
  std::vector<int32_t>* fs = nullptr;
  std::vector<int32_t>* fe = nullptr;
  if (params.byte_parity_summits && params.capture_raw_pos_array_endpoints) {
    if (chrom_id >= workspace->pos_array_starts_capture.size()) {
      workspace->pos_array_starts_capture.resize(chrom_id + 1);
      workspace->pos_array_ends_capture.resize(chrom_id + 1);
    }
    fs = &workspace->pos_array_starts_capture[chrom_id];
    fe = &workspace->pos_array_ends_capture[chrom_id];
  }
  return AddFragmentToChromEvents(
      params, &workspace->events_by_chrom[chrom_id], fs, fe, start, end, count,
      &workspace->total_fragment_count, &workspace->total_fragment_bp);
}

bool BuildMacs3FragTracksFromSortedFragments(
    std::vector<ChromFragments>* by_chrom,
    const Macs3FragWorkspaceParams& params,
    Macs3FragPeakWorkspace* workspace, int num_threads,
    bool release_fragments) {
  if (by_chrom == nullptr || workspace == nullptr || by_chrom->empty() ||
      params.frag_pileup_max_count < 0 || params.effective_genome_size < 1 ||
      params.llocal_bp < 1) {
    return false;
  }
  std::vector<std::string> chrom_names;
  chrom_names.reserve(by_chrom->size());
  for (const ChromFragments& ch : *by_chrom) chrom_names.push_back(ch.name);
  if (!InitMacs3FragWorkspace(chrom_names, params, workspace)) return false;

  const size_t n = by_chrom->size();
  workspace->treat_tracks.resize(n);
  workspace->lambda_tracks.resize(n);
  std::vector<Macs3BdgTrack> ctrl_raw_tracks;
  if (params.build_treatment_local_lambda_events) {
    ctrl_raw_tracks.resize(n);
  }
  std::vector<int64_t> fragment_counts(n, 0);
  std::vector<int64_t> fragment_bp(n, 0);
  std::vector<char> ok(n, 1);
  const int threads = NormalizeThreads(num_threads, n);
  const std::vector<size_t> order = LargestFirstOrder(
      n, [&](size_t c) { return by_chrom->at(c).frags.size(); });
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if(threads > 1)
  for (int64_t ii = 0; ii < static_cast<int64_t>(n); ++ii) {
    const size_t i = order[static_cast<size_t>(ii)];
    ChromFragments& ch = by_chrom->at(i);
    int32_t previous_start = -1;
    size_t endpoint_count = 0;
    for (const Fragment& f : ch.frags) {
      if (f.start < previous_start || f.end <= f.start || f.count <= 0) {
        ok[i] = 0;
        break;
      }
      previous_start = f.start;
      const int32_t w = EffectiveFragWeight(
          f.count, params.frag_pileup_max_count, params.macs3_uint8_counts);
      if (w == 0) continue;
      if (params.byte_parity_summits &&
          params.capture_raw_pos_array_endpoints) {
        const size_t c = static_cast<size_t>(w);
        if (endpoint_count > std::numeric_limits<size_t>::max() - c) {
          ok[i] = 0;
          break;
        }
        endpoint_count += c;
      }
      const int32_t row_count = RowCountForMacsTotals(
          f.count, params.frag_pileup_max_count, params.macs3_uint8_counts);
      if (row_count > 0) {
        fragment_counts[i] += row_count;
        fragment_bp[i] += static_cast<int64_t>(f.end - f.start) * row_count;
      }
    }
    if (!ok[i]) continue;

    std::vector<WeightedEndpoint> starts;
    std::vector<WeightedEndpoint> ends;
    BuildSortedControlEndpoints(ch, params.frag_pileup_max_count,
                                params.macs3_uint8_counts, &starts, &ends);
    if (!starts.empty()) {
      TrackFromSortedSpanEndpoints(starts, ends, &workspace->treat_tracks[i]);
      if (params.build_treatment_local_lambda_events) {
        TrackFromSortedEndpointWindowsUnclamped(
            starts, ends, params.llocal_bp, params.fragment_windows, &ctrl_raw_tracks[i]);
      }
    }

    if (params.byte_parity_summits &&
        params.capture_raw_pos_array_endpoints) {
      std::vector<int32_t>& fs = workspace->pos_array_starts_capture[i];
      std::vector<int32_t>& fe = workspace->pos_array_ends_capture[i];
      fs.reserve(endpoint_count);
      fe.reserve(endpoint_count);
      // Capture the count-expanded endpoints already sorted: `starts` and
      // `ends` hold exactly the same weighted fragments, sorted by position,
      // so BuildMacs3PosArrayPositions need not sort them a second time.
      for (const WeightedEndpoint& e : starts) {
        if (e.weight == 1) fs.push_back(e.pos);
        else fs.insert(fs.end(), static_cast<size_t>(e.weight), e.pos);
      }
      for (const WeightedEndpoint& e : ends) {
        if (e.weight == 1) fe.push_back(e.pos);
        else fe.insert(fe.end(), static_cast<size_t>(e.weight), e.pos);
      }
    }
    std::vector<WeightedEndpoint>().swap(starts);
    std::vector<WeightedEndpoint>().swap(ends);
    if (release_fragments) std::vector<Fragment>().swap(ch.frags);
  }
  if (std::find(ok.begin(), ok.end(), 0) != ok.end()) return false;

  for (size_t i = 0; i < n; ++i) {
    workspace->total_fragment_count += fragment_counts[i];
    workspace->total_fragment_bp += fragment_bp[i];
  }
  if (workspace->total_fragment_count <= 0 || workspace->total_fragment_bp <= 0) {
    return false;
  }
  // --nolambda callers finalize a single genome-wide background after the
  // treatment tracks are available. Avoid both endpoint-window construction
  // above and its scaling/merge pass below.
  if (!params.build_treatment_local_lambda_events) {
    return true;
  }
  // PeakDetect.__call_peaks_wo_control assigns both lambda_bg and the local
  // scale factor to C floats before se_all_in_one_pileup multiplies them by
  // the integer endpoint depth.  Casting only after a double multiplication
  // changes the last printed decimal on some runs and, in turn, their p/q
  // score lookup keys.
  const float lambda_bg = static_cast<float>(
      static_cast<double>(workspace->total_fragment_bp) /
      static_cast<double>(params.effective_genome_size));
  const float scale = static_cast<float>(
      static_cast<double>(workspace->total_fragment_bp) /
      (static_cast<double>(params.llocal_bp) *
       static_cast<double>(workspace->total_fragment_count) * 2.0));
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if(threads > 1)
  for (int64_t ii = 0; ii < static_cast<int64_t>(n); ++ii) {
    const size_t i = static_cast<size_t>(ii);
    Macs3BdgTrack& ctrl = ctrl_raw_tracks[i];
    for (float& v : ctrl.v) {
      float z = v * scale;
      if (z < lambda_bg) z = lambda_bg;
      v = z;
    }
    BuildLambdaTrackFromTreatAndControl(
        workspace->treat_tracks[i].p, ctrl, &workspace->lambda_tracks[i],
        false, nullptr);
    std::vector<int32_t>().swap(ctrl.p);
    std::vector<float>().swap(ctrl.v);
  }
  return true;
}

bool FinalizeMacs3FragTreatTracks(Macs3FragPeakWorkspace* workspace,
                                   int num_threads) {
  if (workspace == nullptr) {
    return false;
  }
  // Skip if tracks were pre-populated by a different builder (e.g. the
  // sweep-line workspace) AND no events are buffered. Detect by: any chrom
  // has an empty event buffer AND the corresponding treat_track is
  // non-empty. Conservative: only short-circuit when treat_tracks already
  // matches events_by_chrom in size and at least one track is non-empty.
  bool any_event = false;
  for (const auto& ev : workspace->events_by_chrom) {
    if (!ev.treat_span_events.empty()) { any_event = true; break; }
  }
  bool any_track = false;
  for (const auto& tr : workspace->treat_tracks) {
    if (!tr.p.empty()) { any_track = true; break; }
  }
  if (!any_event && any_track &&
      workspace->treat_tracks.size() == workspace->events_by_chrom.size()) {
    return true;  // already pre-finalized; nothing to do
  }
  workspace->treat_tracks.clear();
  workspace->treat_tracks.resize(workspace->events_by_chrom.size());
  const size_t n = workspace->events_by_chrom.size();
  std::vector<char> ok(n, 1);
  const int threads = NormalizeThreads(num_threads, n);
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if(threads > 1)
  for (int64_t ii = 0; ii < static_cast<int64_t>(n); ++ii) {
    const size_t i = static_cast<size_t>(ii);
    std::vector<Macs3FragEvent>& ev = workspace->events_by_chrom[i].treat_span_events;
    if (!CoalesceEventPositions(&ev)) {
      ok[i] = 0;
      continue;
    }
    TrackFromEvents(ev, &workspace->treat_tracks[i]);
    ReleaseEvents(&ev);
  }
  return std::find(ok.begin(), ok.end(), 0) == ok.end();
}

bool FinalizeMacs3FragLambdaTracks(Macs3FragPeakWorkspace* workspace,
                                    int num_threads) {
  if (workspace == nullptr || workspace->total_fragment_count <= 0 ||
      workspace->total_fragment_bp <= 0 ||
      workspace->treat_tracks.size() != workspace->events_by_chrom.size()) {
    return false;
  }
  // Skip if lambda_tracks were pre-populated and no lambda-window events are
  // buffered (sweep-line workspace path).
  bool any_lambda_event = false;
  for (const auto& ev : workspace->events_by_chrom) {
    if (!ev.lambda_end_window_events.empty()) { any_lambda_event = true; break; }
  }
  bool any_lambda_track = false;
  for (const auto& tr : workspace->lambda_tracks) {
    if (!tr.p.empty()) { any_lambda_track = true; break; }
  }
  if (!any_lambda_event && any_lambda_track &&
      workspace->lambda_tracks.size() == workspace->events_by_chrom.size()) {
    return true;  // pre-finalized
  }
  const float lambda_bg = static_cast<float>(
      static_cast<double>(workspace->total_fragment_bp) /
      static_cast<double>(workspace->params.effective_genome_size));
  const float scale = static_cast<float>(
      static_cast<double>(workspace->total_fragment_bp) /
      (static_cast<double>(workspace->params.llocal_bp) *
       static_cast<double>(workspace->total_fragment_count) * 2.0));

  workspace->lambda_tracks.clear();
  workspace->lambda_tracks.resize(workspace->events_by_chrom.size());
  const size_t n = workspace->events_by_chrom.size();
  std::vector<char> ok(n, 1);
  const int threads = NormalizeThreads(num_threads, n);
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if(threads > 1)
  for (int64_t ii = 0; ii < static_cast<int64_t>(n); ++ii) {
    const size_t i = static_cast<size_t>(ii);
    std::vector<Macs3FragEvent>& ev = workspace->events_by_chrom[i].lambda_end_window_events;
    if (!CoalesceEventPositions(&ev)) {
      ok[i] = 0;
      continue;
    }
    Macs3BdgTrack ctrl;
    TrackFromEvents(ev, &ctrl);
    ReleaseEvents(&ev);
    for (float& v : ctrl.v) {
      float z = v * scale;
      if (z < lambda_bg) {
        z = lambda_bg;
      }
      v = z;
    }
    BuildLambdaTrackFromTreatAndControl(workspace->treat_tracks[i].p, ctrl,
                                        &workspace->lambda_tracks[i], false,
                                        nullptr);
  }
  return std::find(ok.begin(), ok.end(), 0) == ok.end();
}

bool FinalizeMacs3FragGlobalLambdaTracks(Macs3FragPeakWorkspace* workspace,
                                         int num_threads) {
  if (workspace == nullptr || workspace->total_fragment_count <= 0 ||
      workspace->total_fragment_bp <= 0 ||
      workspace->treat_tracks.size() != workspace->chrom_names.size()) {
    return false;
  }
  const float lambda_bg = static_cast<float>(
      static_cast<double>(workspace->total_fragment_bp) /
      static_cast<double>(workspace->params.effective_genome_size));
  const size_t n = workspace->treat_tracks.size();
  workspace->lambda_tracks.assign(n, Macs3BdgTrack());
  if (workspace->params.byte_parity_summits) {
    workspace->pos_array_positions.assign(n, std::vector<int32_t>());
  } else {
    workspace->pos_array_positions.clear();
  }
  const int threads = NormalizeThreads(num_threads, n);
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if(threads > 1)
  for (int64_t ii = 0; ii < static_cast<int64_t>(n); ++ii) {
    const size_t i = static_cast<size_t>(ii);
    const Macs3BdgTrack& treat = workspace->treat_tracks[i];
    if (treat.p.empty()) continue;
    workspace->lambda_tracks[i].p.push_back(treat.p.back());
    workspace->lambda_tracks[i].v.push_back(lambda_bg);
    // CallerFromAlignments constructs ctrl_pv at only treat_pv's final
    // endpoint, so the merged position array is exactly treat_pv's positions.
    if (workspace->params.byte_parity_summits) {
      workspace->pos_array_positions[i] = treat.p;
    }
  }
  for (Macs3FragEventBuffer& ev : workspace->events_by_chrom) {
    ReleaseEvents(&ev.lambda_end_window_events);
  }
  std::vector<std::vector<int32_t>>().swap(
      workspace->pos_array_starts_capture);
  std::vector<std::vector<int32_t>>().swap(
      workspace->pos_array_ends_capture);
  return true;
}

bool GetControlScales(const Macs3FragPeakWorkspace& workspace, int64_t control_total,
                      const Macs3FragControlParams& control_params, ControlScales* scales) {
  const float retained_mean = static_cast<float>(
      static_cast<double>(workspace.total_fragment_bp) /
      static_cast<double>(workspace.total_fragment_count));
  const float parser_mean = static_cast<float>(
      control_params.treatment_fragment_length_bp > 0.0
          ? control_params.treatment_fragment_length_bp
          : static_cast<double>(retained_mean));
  const int32_t d_window = static_cast<int32_t>(parser_mean);
  if (d_window < 1 || d_window > workspace.params.llocal_bp ||
      (control_params.slocal_bp > 0 &&
       (d_window > control_params.slocal_bp ||
        control_params.slocal_bp > workspace.params.llocal_bp))) {
    return false;
  }

  // These casts intentionally mirror PeakDetect.py's PE control arithmetic:
  // PETrackI.finalize computes the parser mean by dividing float32 length by
  // float32 total. filter_dup(-1) returns before recomputing it, while a
  // numeric cap recomputes the retained mean. PeakDetect reads that float
  // attribute as a Python float and assigns the product to a C long.
  const float control_sum_mean = control_params.keep_duplicates_all
      ? static_cast<float>(
            static_cast<float>(workspace.total_fragment_bp) /
            static_cast<float>(workspace.total_fragment_count))
      : retained_mean;
  const int64_t doubled_control_total = control_total * 2;
  const int64_t control_sum = static_cast<int64_t>(
      static_cast<double>(doubled_control_total) * static_cast<double>(control_sum_mean));
  if (control_sum <= 0) return false;
  const double ratio = static_cast<double>(workspace.total_fragment_bp) /
                       static_cast<double>(control_sum);

  bool scale_treatment_to_control = false;
  if (control_params.scale_to_large) {
    scale_treatment_to_control =
        workspace.total_fragment_count <= doubled_control_total;
  } else {
    scale_treatment_to_control =
        workspace.total_fragment_count > doubled_control_total;
  }
  const float treat_scale = scale_treatment_to_control
                                ? static_cast<float>(1.0 / ratio)
                                : 1.0f;
  const double ctrl_depth_scale = scale_treatment_to_control ? 1.0 : ratio;
  const float lambda_bg = static_cast<float>(
      static_cast<double>(scale_treatment_to_control
                              ? control_sum
                              : workspace.total_fragment_bp) /
      static_cast<double>(workspace.params.effective_genome_size));

  *scales = {parser_mean, treat_scale, ctrl_depth_scale, lambda_bg};
  return true;
}

static bool FinalizeLambdaTracksWithControlImpl(
    Macs3FragPeakWorkspace* workspace,
    const std::vector<ChromFragments>& control_by_chrom,
    const Macs3FragControlParams& control_params, int num_threads,
    std::vector<ChromFragments>* release_control) {
  if (workspace == nullptr || workspace->total_fragment_count <= 0 ||
      workspace->total_fragment_bp <= 0 ||
      workspace->treat_tracks.size() != workspace->chrom_names.size() ||
      control_by_chrom.empty() || control_params.slocal_bp < 0) {
    return false;
  }

  int64_t control_total = 0;
  for (const ChromFragments& ch : control_by_chrom) {
    for (const Fragment& f : ch.frags) {
      control_total += RowCountForMacsTotals(
          f.count, workspace->params.frag_pileup_max_count,
          workspace->params.macs3_uint8_counts);
    }
  }
  if (control_total <= 0) return false;

  ControlScales scales;
  if (!GetControlScales(*workspace, control_total, control_params, &scales)) return false;
  const float parser_mean = scales.mean, treat_scale = scales.treatment;
  const double ctrl_depth_scale = scales.control;
  const float lambda_bg = scales.floor;
  const int32_t d_window = static_cast<int32_t>(parser_mean);

  for (Macs3BdgTrack& tr : workspace->treat_tracks) {
    for (float& v : tr.v) v = static_cast<float>(v * treat_scale);
  }

  std::map<std::string, const ChromFragments*> control_index;
  for (const ChromFragments& ch : control_by_chrom) {
    control_index[ch.name] = &ch;
  }
  workspace->lambda_tracks.assign(workspace->chrom_names.size(),
                                  Macs3BdgTrack());
  if (workspace->params.byte_parity_summits) {
    workspace->pos_array_positions.assign(workspace->chrom_names.size(),
                                          std::vector<int32_t>());
    workspace->pos_array_packed.assign(workspace->chrom_names.size(),
                                       Macs3PackedPositions());
  } else {
    workspace->pos_array_positions.clear();
    workspace->pos_array_packed.clear();
  }
  const size_t n = workspace->chrom_names.size();
  std::vector<char> ok(n, 1);
  std::vector<char> common(n, 0);
  if (control_params.no_lambda) {
    const int threads = NormalizeThreads(num_threads, n);
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if(threads > 1)
    for (int64_t ii = 0; ii < static_cast<int64_t>(n); ++ii) {
      const size_t i = static_cast<size_t>(ii);
      const auto found = control_index.find(workspace->chrom_names[i]);
      if (found == control_index.end() || found->second->frags.empty() ||
          workspace->treat_tracks[i].p.empty()) {
        // MACS3 calls only chromosomes shared by treatment and control.
        workspace->treat_tracks[i] = Macs3BdgTrack();
        continue;
      }
      workspace->lambda_tracks[i].p.push_back(
          workspace->treat_tracks[i].p.back());
      workspace->lambda_tracks[i].v.push_back(lambda_bg);
      if (workspace->params.byte_parity_summits) {
        workspace->pos_array_positions[i] = workspace->treat_tracks[i].p;
      }
    }
    return true;
  }
  // The two diagnostic structures know only the half-width rule.
  const bool exact = control_params.exact_windows;
  const bool lazy_control_windows =
      !exact && EnvValueIsOne("RAPIDMACS_LAZY_CONTROL_WINDOWS");
  // Diagnostic: build the window, maximum and union tracks one after another
  // (the original structure) instead of the fused single pass.
  const bool unfused_control_windows =
      !exact && EnvValueIsOne("RAPIDMACS_UNFUSED_CONTROL_WINDOWS");
  const bool profile_control_windows =
      EnvValueIsOne("RAPIDMACS_CONTROL_WINDOWS_PROFILE");
  std::vector<double> end_sort_seconds;
  std::vector<double> window_track_seconds;
  std::vector<std::array<size_t, 3>> max_heap_depths;
  if (profile_control_windows) {
    end_sort_seconds.assign(n, 0.0);
    window_track_seconds.assign(n, 0.0);
    max_heap_depths.resize(n);
    for (size_t i = 0; i < n; ++i) max_heap_depths[i].fill(0);
  }
  const int threads = NormalizeThreads(num_threads, n);
  const std::vector<size_t> order = LargestFirstOrder(n, [&](size_t c) {
    const auto f = control_index.find(workspace->chrom_names[c]);
    return f == control_index.end() ? static_cast<size_t>(0)
                                    : f->second->frags.size();
  });
  ControlWindowScratch scratch;
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if(threads > 1) private(scratch)
  for (int64_t ii = 0; ii < static_cast<int64_t>(n); ++ii) {
    const size_t i = order[static_cast<size_t>(ii)];
    const auto found = control_index.find(workspace->chrom_names[i]);
    if (found == control_index.end() || found->second->frags.empty() ||
        workspace->treat_tracks[i].p.empty()) {
      continue;
    }
    common[i] = 1;
    const ChromFragments& control_ch = *found->second;
    std::vector<WeightedEndpoint> control_starts;
    std::vector<WeightedEndpoint> control_ends;
    ControlBlockProfile::Clock::time_point prep_start;
    if (profile_control_windows) prep_start = ControlBlockProfile::Clock::now();
    BuildSortedControlEndpoints(
        control_ch, workspace->params.frag_pileup_max_count,
        workspace->params.macs3_uint8_counts, &control_starts, &control_ends,
        !lazy_control_windows,
        profile_control_windows ? &end_sort_seconds[i] : nullptr);
    const bool have_slocal = control_params.slocal_bp > 0;
    const bool have_llocal =
        workspace->params.llocal_bp > control_params.slocal_bp;
    const float slocal_scale = have_slocal
        ? static_cast<float>(static_cast<double>(parser_mean) /
                             static_cast<double>(control_params.slocal_bp) *
                             ctrl_depth_scale)
        : 0.f;
    const float llocal_scale = have_llocal
        ? static_cast<float>(static_cast<double>(parser_mean) /
                             static_cast<double>(workspace->params.llocal_bp) *
                             ctrl_depth_scale)
        : 0.f;
    if (!lazy_control_windows && !unfused_control_windows) {
      // One pass: merge the endpoints once, stream each window's runs, take
      // their maximum and union it with the treatment breakpoints, without
      // materializing the window, maximum or union tracks.
      const auto fused_t0 = std::chrono::steady_clock::now();
      const size_t control_fragments = control_ch.frags.size();
      std::vector<WeightedEndpoint> endpoints;
      MergeSortedEndpoints(control_starts, control_ends, &endpoints);
      std::vector<WeightedEndpoint>().swap(control_starts);
      std::vector<WeightedEndpoint>().swap(control_ends);
      if (endpoints.empty()) {
        ok[i] = 0;
        continue;
      }
      ControlBlockProfile stats;
      ControlBlockProfile* profile = profile_control_windows ? &stats : nullptr;
      ControlBlockProfile::Clock::time_point sweep_start;
      if (profile) sweep_start = ControlBlockProfile::Clock::now();
      WindowRunStream d_stream(endpoints, d_window, control_ch.reference_length,
                               ctrl_depth_scale, lambda_bg, exact);
      WindowRunStream s_stream(
          endpoints, have_slocal ? control_params.slocal_bp : 1,
          control_ch.reference_length, slocal_scale, lambda_bg, exact);
      WindowRunStream l_stream(endpoints, workspace->params.llocal_bp,
                               control_ch.reference_length, llocal_scale,
                               lambda_bg, exact);
      WindowRunStream* streams[3];
      int k = 0;
      streams[k++] = &d_stream;
      if (have_slocal) streams[k++] = &s_stream;
      if (have_llocal) streams[k++] = &l_stream;
      Macs3PackedPositions* packed =
          workspace->params.byte_parity_summits
              ? &workspace->pos_array_packed[i]
              : static_cast<Macs3PackedPositions*>(nullptr);
      if (k == 3) {
        BuildLambdaTrackFromTreatAndBlockControl<3>(
            workspace->treat_tracks[i].p, streams, endpoints.size(), profile,
            scratch, &workspace->lambda_tracks[i], packed);
      } else if (k == 2) {
        BuildLambdaTrackFromTreatAndBlockControl<2>(
            workspace->treat_tracks[i].p, streams, endpoints.size(), profile,
            scratch, &workspace->lambda_tracks[i], packed);
      } else {
        BuildLambdaTrackFromTreatAndBlockControl<1>(
            workspace->treat_tracks[i].p, streams, endpoints.size(), profile,
            scratch, &workspace->lambda_tracks[i], packed);
      }
      if (d_stream.failed() || s_stream.failed() || l_stream.failed()) {
        ok[i] = 0;
      }
      const double sweep_sec = profile ? ControlBlockProfile::SecondsSince(sweep_start) : 0.0;
      if (release_control != nullptr) {
        // This chromosome's control fragments are not read again.
        std::vector<Fragment>().swap(
            const_cast<ChromFragments*>(&control_ch)->frags);
      }
      if (profile_control_windows) {
        window_track_seconds[i] = std::chrono::duration<double>(
                                      std::chrono::steady_clock::now() -
                                      fused_t0).count();
        const double prep_sec = std::chrono::duration<double>(fused_t0 - prep_start).count();
        const double merge_sec = std::chrono::duration<double>(sweep_start - fused_t0).count();
        const double output_sec = sweep_sec - stats.max_sec - stats.WindowSeconds();
        const int long_slot = have_slocal ? 2 : 1;
        std::fprintf(stderr, "[RapidMACS] control-block-profile chrom=%s d_bp=%d "
                     "control_fragments=%zu endpoints=%zu treatment_runs=%zu "
                     "prepare_sec=%.9f merge_sec=%.9f "
                     "d_sec=%.9f slocal_sec=%.9f llocal_sec=%.9f max_sec=%.9f output_sec=%.9f "
                     "d_runs=%zu slocal_runs=%zu llocal_runs=%zu max_runs=%zu lambda_runs=%zu "
                     "summit_positions=%zu\n",
                     workspace->chrom_names[i].c_str(), d_window, control_fragments,
                     endpoints.size(), workspace->treat_tracks[i].p.size(), prep_sec, merge_sec,
                     stats.window_sec[0], have_slocal ? stats.window_sec[1] : 0.0,
                     have_llocal ? stats.window_sec[long_slot] : 0.0, stats.max_sec, output_sec,
                     stats.window_runs[0], have_slocal ? stats.window_runs[1] : size_t{0},
                     have_llocal ? stats.window_runs[long_slot] : size_t{0}, stats.max_runs,
                     workspace->lambda_tracks[i].p.size(), packed ? packed->size() : size_t{0});
      }
      continue;
    }
    LocalBdgTrack dlocal;
    LocalBdgTrack slocal;
    LocalBdgTrack llocal;
    std::chrono::steady_clock::time_point windows_t0;
    if (profile_control_windows) {
      windows_t0 = std::chrono::steady_clock::now();
    }
    bool tracks_ok = true;
    if (lazy_control_windows) {
      int32_t windows[3];
      float scales[3];
      LocalBdgTrack* outputs[3];
      size_t heap_depth[3] = {0, 0, 0};
      size_t nw = 0;
      windows[nw] = d_window;
      scales[nw] = ctrl_depth_scale;
      outputs[nw++] = &dlocal;
      if (have_slocal) {
        windows[nw] = control_params.slocal_bp;
        scales[nw] = slocal_scale;
        outputs[nw++] = &slocal;
      }
      if (have_llocal) {
        windows[nw] = workspace->params.llocal_bp;
        scales[nw] = llocal_scale;
        outputs[nw++] = &llocal;
      }
      tracks_ok = TrackFromLazyEndpointWindowsShared(
          control_starts, control_ends, control_ch.reference_length, windows,
          scales, lambda_bg, outputs, nw, heap_depth);
      if (profile_control_windows) {
        size_t hw = 0;
        max_heap_depths[i][0] = heap_depth[hw++];
        if (have_slocal) max_heap_depths[i][1] = heap_depth[hw++];
        if (have_llocal) max_heap_depths[i][2] = heap_depth[hw++];
      }
    } else {
      tracks_ok = TrackFromSortedEndpointWindows(
          control_starts, control_ends, control_ch.reference_length,
          d_window, ctrl_depth_scale, lambda_bg, &dlocal);
      if (tracks_ok && have_slocal) {
        tracks_ok = TrackFromSortedEndpointWindows(
            control_starts, control_ends, control_ch.reference_length,
            control_params.slocal_bp, slocal_scale, lambda_bg, &slocal);
      }
      if (tracks_ok && have_llocal) {
        tracks_ok = TrackFromSortedEndpointWindows(
            control_starts, control_ends, control_ch.reference_length,
            workspace->params.llocal_bp, llocal_scale, lambda_bg, &llocal);
      }
    }
    if (profile_control_windows) {
      const auto windows_t1 = std::chrono::steady_clock::now();
      window_track_seconds[i] =
          std::chrono::duration<double>(windows_t1 - windows_t0).count();
    }
    if (!tracks_ok) {
      ok[i] = 0;
      continue;
    }

    LocalBdgTrack ctrl_max;
    if (have_slocal && have_llocal) {
      MaxOverThreePvArrays(dlocal, slocal, llocal, &ctrl_max);
    } else if (have_slocal) {
      MaxOverTwoPvArrays(dlocal, slocal, &ctrl_max);
    } else if (have_llocal) {
      MaxOverTwoPvArrays(dlocal, llocal, &ctrl_max);
    } else {
      ctrl_max = std::move(dlocal);
    }
    std::vector<WeightedEndpoint>().swap(control_starts);
    std::vector<WeightedEndpoint>().swap(control_ends);
    std::vector<LocalBdgRun>().swap(dlocal.runs);
    std::vector<LocalBdgRun>().swap(slocal.runs);
    std::vector<LocalBdgRun>().swap(llocal.runs);

    // TrackFromSortedEndpointWindows and MaxOver* preserve the exact MACS3
    // control breakpoint union. Build the final lambda and optional summit
    // position union in the same coordinate walk.
    BuildLambdaTrackFromTreatAndLocalControl(
        workspace->treat_tracks[i].p, ctrl_max,
        &workspace->lambda_tracks[i],
        workspace->params.byte_parity_summits
            ? &workspace->pos_array_positions[i]
            : nullptr);
    if (workspace->params.byte_parity_summits) {
      workspace->pos_array_packed[i].AssignFrom(
          workspace->pos_array_positions[i]);
      std::vector<int32_t>().swap(workspace->pos_array_positions[i]);
    }
  }
  if (profile_control_windows) {
    double sort_total = 0.0;
    double tracks_total = 0.0;
    for (size_t i = 0; i < n; ++i) {
      if (!common[i]) continue;
      sort_total += end_sort_seconds[i];
      tracks_total += window_track_seconds[i];
      std::fprintf(
          stderr,
          "[RapidMACS] control-window-profile variant=%s chrom=%s "
          "end_sort_sec=%.9f window_tracks_sec=%.9f heap_max_d=%zu "
          "heap_max_slocal=%zu heap_max_llocal=%zu\n",
          lazy_control_windows ? "lazy" : "default",
          workspace->chrom_names[i].c_str(), end_sort_seconds[i],
          window_track_seconds[i], max_heap_depths[i][0],
          max_heap_depths[i][1], max_heap_depths[i][2]);
    }
    std::fprintf(stderr,
                 "[RapidMACS] control-window-profile variant=%s chrom=ALL "
                 "end_sort_sec=%.9f window_tracks_sec=%.9f\n",
                 lazy_control_windows ? "lazy" : "default", sort_total,
                 tracks_total);
  }
  if (std::find(ok.begin(), ok.end(), 0) != ok.end() ||
      std::find(common.begin(), common.end(), 1) == common.end()) {
    return false;
  }

  std::vector<std::vector<int32_t>>().swap(
      workspace->pos_array_starts_capture);
  std::vector<std::vector<int32_t>>().swap(
      workspace->pos_array_ends_capture);

  for (Macs3FragEventBuffer& ev : workspace->events_by_chrom) {
    ReleaseEvents(&ev.lambda_end_window_events);
  }
  workspace->ppois_tracks.clear();
  if (release_control != nullptr) {
    for (ChromFragments& ch : *release_control) {
      std::vector<Fragment>().swap(ch.frags);
    }
  }
  return true;
}

bool FinalizeMacs3FragLambdaTracksWithControl(
    Macs3FragPeakWorkspace* workspace,
    const std::vector<ChromFragments>& control_by_chrom,
    const Macs3FragControlParams& control_params, int num_threads) {
  return FinalizeLambdaTracksWithControlImpl(
      workspace, control_by_chrom, control_params, num_threads, nullptr);
}

bool FinalizeMacs3FragLambdaTracksWithControl(
    Macs3FragPeakWorkspace* workspace,
    std::vector<ChromFragments>* control_by_chrom,
    const Macs3FragControlParams& control_params, int num_threads) {
  if (control_by_chrom == nullptr) return false;
  return FinalizeLambdaTracksWithControlImpl(
      workspace, *control_by_chrom, control_params, num_threads,
      control_by_chrom);
}

size_t EstimateMacs3PpoisPairCount(const std::vector<Macs3BdgTrack>& treat,
                                   const std::vector<Macs3BdgTrack>& lambda) {
  size_t runs = 0;
  for (const Macs3BdgTrack& t : treat) runs += t.p.size();
  for (const Macs3BdgTrack& l : lambda) runs += l.p.size();
  return runs / 8;
}

bool FinalizeMacs3FragPpoisTracks(Macs3FragPeakWorkspace* workspace,
                                   int num_threads,
                                   bool quantize_values) {
  if (workspace == nullptr ||
      workspace->treat_tracks.size() != workspace->lambda_tracks.size()) {
    return false;
  }
  const size_t n = workspace->treat_tracks.size();
  workspace->ppois_tracks.clear();
  workspace->ppois_tracks.resize(n);
  std::vector<char> ok(n, 1);
  const int threads = NormalizeThreads(num_threads, n);
  Macs3PpoisScoreCache score_cache(
      workspace->params.score_pseudocount, quantize_values,
      EstimateMacs3PpoisPairCount(workspace->treat_tracks,
                                  workspace->lambda_tracks));
  const std::vector<size_t> order = LargestFirstOrder(n, [&](size_t c) {
    return workspace->treat_tracks[c].p.size() +
           workspace->lambda_tracks[c].p.size();
  });
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if(threads > 1)
  for (int64_t ii = 0; ii < static_cast<int64_t>(n); ++ii) {
    const size_t i = order[static_cast<size_t>(ii)];
    if (!BuildMacs3FragPpoisTrack(
            workspace->treat_tracks[i], workspace->lambda_tracks[i],
            workspace->params.score_pseudocount,
            &workspace->ppois_tracks[i], quantize_values, &score_cache)) {
      ok[i] = 0;
    }
  }
  return std::find(ok.begin(), ok.end(), 0) == ok.end();
}

bool FinalizeMacs3FragPosArrayPositions(Macs3FragPeakWorkspace* workspace,
                                        int num_threads) {
  if (workspace == nullptr) {
    return false;
  }
  if (!workspace->params.byte_parity_summits) {
    return true;
  }
  // No-op when there's nothing to consume: either the capture buffers
  // are empty (sweep workspace already populated pos_array_positions
  // directly during chrom transitions) or this function has already run.
  bool any_capture = false;
  for (const auto& v : workspace->pos_array_starts_capture) {
    if (!v.empty()) {
      any_capture = true;
      break;
    }
  }
  if (!any_capture) {
    // Drop the unused capture vector skeletons (if any) to keep memory
    // tight; leave pos_array_positions exactly as the upstream populated.
    std::vector<std::vector<int32_t>>().swap(workspace->pos_array_starts_capture);
    std::vector<std::vector<int32_t>>().swap(workspace->pos_array_ends_capture);
    return true;
  }
  const size_t n = std::max(workspace->events_by_chrom.size(),
                            workspace->pos_array_starts_capture.size());
  workspace->pos_array_positions.assign(n, std::vector<int32_t>());
  workspace->pos_array_starts_capture.resize(n);
  workspace->pos_array_ends_capture.resize(n);
  std::vector<char> ok(n, 1);
  const int threads = NormalizeThreads(num_threads, n);
  const std::vector<size_t> order = LargestFirstOrder(n, [&](size_t c) {
    return workspace->pos_array_starts_capture[c].size();
  });
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads) if(threads > 1)
  for (int64_t ii = 0; ii < static_cast<int64_t>(n); ++ii) {
    const size_t i = order[static_cast<size_t>(ii)];
    BuildMacs3PosArrayPositions(
        std::move(workspace->pos_array_starts_capture[i]),
        std::move(workspace->pos_array_ends_capture[i]),
        workspace->params.llocal_bp,
        &workspace->pos_array_positions[i], workspace->params.fragment_windows);
    std::vector<int32_t>().swap(workspace->pos_array_starts_capture[i]);
    std::vector<int32_t>().swap(workspace->pos_array_ends_capture[i]);
  }
  std::vector<std::vector<int32_t>>().swap(workspace->pos_array_starts_capture);
  std::vector<std::vector<int32_t>>().swap(workspace->pos_array_ends_capture);
  (void)ok;
  return true;
}

bool BuildMacs3FragPpoisTrack(const Macs3BdgTrack& treat,
                              const Macs3BdgTrack& lambda,
                              double pseudocount, Macs3BdgTrack* out,
                              bool quantize_values,
                              Macs3PpoisScoreCache* shared_cache) {
  PpoisCacheStats stats;
  const bool collect_stats =
      std::getenv("RAPIDMACS_PPOIS_CACHE_STATS") != nullptr ||
      std::getenv("LIBMACS3_PPOIS_CACHE_STATS") != nullptr;
  // The L1/L2-resident front cache is private to this call (and so to its
  // thread); only the optional shared table crosses chromosomes and threads.
  std::unique_ptr<PpoisFrontCache> front(new PpoisFrontCache());
  bool ok = false;
  const bool use_shared =
      shared_cache != nullptr && shared_cache->impl_ != nullptr &&
      shared_cache->impl_->slots != nullptr &&
      shared_cache->impl_->quantize == quantize_values &&
      shared_cache->impl_->pseudocount == pseudocount;
  if (use_shared) {
    SharedPpoisScoreLut lut(shared_cache->impl_.get());
    ok = collect_stats
             ? BuildMacs3FragPpoisTrackCached<true>(
                   treat, lambda, pseudocount, out, quantize_values, &lut,
                   &stats, front.get())
             : BuildMacs3FragPpoisTrackCached<false>(
                   treat, lambda, pseudocount, out, quantize_values, &lut,
                   nullptr, front.get());
  } else {
    // Full ATAC data averages about one distinct (treat, lambda) pair per
    // eight merged runs. Reserve that many flat khash buckets up front.
    // Inserts never allocate individual nodes; chromosomes with unusually
    // diverse values may geometrically grow the backing arrays. The table is
    // call-local and released as soon as this call returns.
    const size_t merged_run_upper_bound = treat.p.size() + lambda.p.size();
    const size_t expected_buckets =
        std::max<size_t>(16, merged_run_upper_bound / 8);
    KhashPpoisScoreLut lut(expected_buckets);
    ok = collect_stats
             ? BuildMacs3FragPpoisTrackCached<true>(
                   treat, lambda, pseudocount, out, quantize_values, &lut,
                   &stats, front.get())
             : BuildMacs3FragPpoisTrackCached<false>(
                   treat, lambda, pseudocount, out, quantize_values, &lut,
                   nullptr, front.get());
  }
  if (collect_stats) {
    std::fprintf(stderr,
                 "[RapidMACS] ppois-cache segments=%zu hits=%zu misses=%zu "
                 "output_runs=%zu\n",
                 stats.segments, stats.hits, stats.misses,
                 out == nullptr ? 0 : out->p.size());
  }
  return ok;
}

bool WriteMacs3BdgTracksBedGraph(const std::string& path,
                                 const std::vector<std::string>& chrom_names,
                                 const std::vector<Macs3BdgTrack>& tracks) {
  if (path.empty() || chrom_names.size() != tracks.size()) {
    return false;
  }
  FILE* fp = std::fopen(path.c_str(), "w");
  if (fp == nullptr) {
    return false;
  }
  for (size_t i = 0; i < tracks.size(); ++i) {
    const Macs3BdgTrack& tr = tracks[i];
    int32_t start = 0;
    size_t j = 0;
    while (j < tr.p.size() && j < tr.v.size()) {
      char value[64];
      std::snprintf(value, sizeof(value), "%.5f",
                    static_cast<double>(tr.v[j]));
      int32_t end = tr.p[j];
      size_t next = j + 1;
      while (next < tr.p.size() && next < tr.v.size()) {
        char next_value[64];
        std::snprintf(next_value, sizeof(next_value), "%.5f",
                      static_cast<double>(tr.v[next]));
        if (std::strcmp(value, next_value) != 0) break;
        end = tr.p[next];
        ++next;
      }
      if (std::fprintf(fp, "%s\t%d\t%d\t%s\n", chrom_names[i].c_str(), start,
                       end, value) < 0) {
        std::fclose(fp);
        return false;
      }
      start = end;
      j = next;
    }
  }
  if (std::fclose(fp) != 0) {
    return false;
  }
  return true;
}

namespace {
// Merge the sparse correction curve with live integer changes before applying
// the depth scale. A zero net change does not split an interval.
class ScaledBamRuns {
 public:
  ScaledBamRuns(const BamChromRuns& c, size_t i, float scale, float floor)
      : raw_(c, i), scale_(scale), floor_(floor) {}
  bool NextRaw(int32_t* pos, int64_t* value) { return raw_.NextRaw(pos, value); }
  size_t NextBlock(LocalBdgRun* output, size_t cap) {
    size_t n = 0;
    while (n < cap && Next(output + n)) ++n;
    return n;
  }
  bool Next(LocalBdgRun* out) {
    int32_t p;
    int64_t depth;
    if (!raw_.NextRaw(&p, &depth)) return false;
    *out = LocalBdgRun(p, std::max(Quantize5Float(depth) * scale_, floor_));
    return true;
  }

 private:
  BamDepthRuns raw_;
  float scale_, floor_;
};
void ExpandBamRuns(ScaledBamRuns* runs, Macs3BdgTrack* out) {
  LocalBdgRun r;
  while (runs->Next(&r)) {
    out->p.push_back(r.end);
    out->v.push_back(r.value);
  }
}
}  // namespace

bool WriteBamBinnedPileup(const BamStreamTracks& input, const std::string& path, int32_t bin) {
  std::unique_ptr<FILE, decltype(&fclose)> fp(fopen(path.c_str(), "w"), fclose);
  if (!fp) return false;
  for (const auto& it : input.chroms) {
    ScaledBamRuns runs(it.second, 3, 1.f, 0.f);
    int32_t p, lo = 0, hi = 0;
    int64_t depth, current = 0;
    auto flush = [&] {
      return !current || fprintf(fp.get(), "%s\t%lld\t%lld\t%lld\n", it.first.c_str(),
                                 (long long)lo * bin, (long long)hi * bin, (long long)current) >= 0;
    };
    while (runs.NextRaw(&p, &depth)) {
      depth = std::min<int64_t>(depth, 65535);
      if (depth != current) {
        if (!flush()) return false;
        lo = hi;
        current = depth;
      }
      hi = p;
    }
    if (!flush()) return false;
  }
  return fclose(fp.release()) == 0;
}

bool WriteBamFoldEnrichment(const BamStreamTracks& input, const std::string& path,
                            int64_t genome_size, int32_t width, double pseudocount) {
  std::unique_ptr<FILE, decltype(&fclose)> fp(fopen(path.c_str(), "w"), fclose);
  if (!fp || input.stats.fragments_retained <= 0 || genome_size < 1 || width < 1) return false;
  const double base = double(input.retained_bp) / genome_size;
  const double scale =
      double(input.retained_bp) / (double(width) * input.stats.fragments_retained * 2.);
  for (const auto& it : input.chroms) {
    Macs3BdgTrack t, raw, bg;
    ScaledBamRuns span(it.second, 0, 1.f, 0.f), local(it.second, 1, 1.f, 0.f);
    ExpandBamRuns(&span, &t);
    int32_t p;
    int64_t depth;
    while (local.NextRaw(&p, &depth)) {
      raw.p.push_back(p);
      raw.v.push_back(float(std::max(base, depth * scale)));
    }
    BuildLambdaTrackFromTreatAndControl(t.p, raw, &bg, true, nullptr);
    if (!WriteBamFoldEnrichmentChrom(fp.get(), it.first, t.p, t.v, bg.p, bg.v, pseudocount))
      return false;
  }
  return fclose(fp.release()) == 0;
}

bool BuildBamStreamTracks(const BamStreamTracks& treatment, const BamStreamTracks* control,
                          const Macs3FragPeakPipelineParams& pr, Macs3FragPeakWorkspace* ws) {
  ws->params.byte_parity_summits = pr.byte_parity_summits;
  ws->params.effective_genome_size = pr.effective_genome_size;
  ws->params.llocal_bp = pr.llocal_bp;
  ws->params.score_pseudocount = pr.score_pseudocount;
  ws->total_fragment_count = treatment.stats.fragments_retained;
  ws->total_fragment_bp = treatment.retained_bp;
  if (ws->total_fragment_count <= 0 || pr.llocal_bp < 1 || pr.effective_genome_size < 1) return false;
  ControlScales scales{};
  scales.treatment = 1.f;
  scales.floor = static_cast<float>(double(treatment.retained_bp) / pr.effective_genome_size);
  if (control) {
    Macs3FragControlParams cp;
    cp.treatment_fragment_length_bp = pr.treatment_fragment_length_bp;
    cp.slocal_bp = pr.slocal_bp;
    cp.keep_duplicates_all = pr.keep_duplicates_all;
    cp.scale_to_large = pr.scale_to_large;
    if (!GetControlScales(*ws, control->stats.fragments_retained, cp, &scales)) return false;
  }
  std::vector<const BamChromRuns*> tranges, cranges;
  for (const auto& entry : treatment.chroms) {
    const BamChromRuns* cr = nullptr;
    if (control) {
      auto it = control->chroms.find(entry.first);
      if (it != control->chroms.end()) cr = &it->second;
    }
    ws->chrom_names.push_back(entry.first);
    tranges.push_back(&entry.second);
    cranges.push_back(cr);
  }
  const size_t n = tranges.size();
  if (!n || (control && !pr.no_lambda &&
             std::none_of(cranges.begin(), cranges.end(),
                          [](const BamChromRuns* cr) { return cr != nullptr; })))
    return false;
  ws->treat_tracks.resize(n);
  ws->lambda_tracks.resize(n);
  ws->pos_array_packed.resize(n);
  ws->pos_array_positions.resize(n);
  const auto order = LargestFirstOrder(n, [&](size_t i) {
    return TotalDepthChanges(*tranges[i]) + (cranges[i] ? TotalDepthChanges(*cranges[i]) : 0);
  });
  const int threads = NormalizeThreads(pr.peak_caller_threads, n);
  ControlWindowScratch scratch;
#pragma omp parallel for schedule(dynamic,1) num_threads(threads) if(threads > 1) private(scratch)
  for (size_t j = 0; j < n; ++j) {
    const size_t i = order[j];
    const auto& tr = *tranges[i];
    auto& treat = ws->treat_tracks[i];
    auto& lambda = ws->lambda_tracks[i];
    auto* packed = pr.byte_parity_summits ? &ws->pos_array_packed[i] : nullptr;
    ScaledBamRuns pileup(tr, 0, scales.treatment, 0.f);
    ExpandBamRuns(&pileup, &treat);
    if (control && !cranges[i]) {
      if (pr.no_lambda) treat = Macs3BdgTrack();
      continue;
    }
    if (pr.no_lambda) {
      if (!treat.p.empty()) { lambda.p.push_back(treat.p.back()); lambda.v.push_back(scales.floor); }
      if (packed) packed->AssignFrom(treat.p);
    } else if (!control) {
      const float scale = double(treatment.retained_bp) /
                          (double(pr.llocal_bp) * treatment.stats.fragments_retained * 2.);
      ScaledBamRuns local(tr, 1, scale, scales.floor);
      Macs3BdgTrack raw;
      ExpandBamRuns(&local, &raw);
      BuildLambdaTrackFromTreatAndControl(treat.p, raw, &lambda, false, nullptr);
      if (packed) {
        ScaledBamRuns summit(tr, 1, 1.f, 0.f);
        size_t k = 0;
        LocalBdgRun r;
        auto add = [&](int32_t p) {
          if (p > 0 && (packed->empty() || packed->back() < p)) packed->push_back(p);
        };
        while (summit.Next(&r)) {
          while (k < treat.p.size() && treat.p[k] <= r.end) add(treat.p[k++]);
          add(r.end);
        }
        while (k < treat.p.size()) add(treat.p[k++]);
      }
    } else {
      const auto& cr = *cranges[i];
      const float ss = pr.slocal_bp ? float(double(scales.mean) / pr.slocal_bp * scales.control) : 0;
      const float ls = float(double(scales.mean) / pr.llocal_bp * scales.control);
      ScaledBamRuns d(cr, 0, scales.control, scales.floor);
      ScaledBamRuns s(cr, 1, ss, scales.floor);
      ScaledBamRuns l(cr, pr.slocal_bp ? 2 : 1, ls, scales.floor);
      ScaledBamRuns* streams[3] = {&d};
      int k = 1;
      if (pr.slocal_bp) streams[k++] = &s;
      if (pr.llocal_bp > pr.slocal_bp) streams[k++] = &l;
      const size_t hint = cr.curves[0].changes;
      if (k == 3)
        BuildLambdaTrackFromTreatAndBlockControl<3>(treat.p, streams, hint, nullptr, scratch,
                                                    &lambda, packed);
      if (k == 2)
        BuildLambdaTrackFromTreatAndBlockControl<2>(treat.p, streams, hint, nullptr, scratch,
                                                    &lambda, packed);
      if (k == 1)
        BuildLambdaTrackFromTreatAndBlockControl<1>(treat.p, streams, hint, nullptr, scratch,
                                                    &lambda, packed);
    }
  }
  return true;
}

}  // namespace peaks
}  // namespace chromap
